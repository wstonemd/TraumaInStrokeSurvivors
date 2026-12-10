# functions_expl.R (TraumaInStroke)
# Estimand definitions shared by ExploratoryAnalyses.R (point estimates) and
# ClusterBootstrapExt.R (bootstrap variants E1-E4), so that both build the
# same formulas, indicators and spline basis from ONE piece of code.
# Moved here verbatim from ExploratoryAnalyses.R (EDIT-TOKEN
# TIS-BOOTEXT-GENERALIZE-20261103-M2); only the inputs that the inline code
# read from globals are now arguments. Defines only.
#
# Globals read at call time (both callers define them): cov.list (CovFixc,
# CovFixn, PSFormula, AdjRhs). Packages: splines (ns), dplyr (case_when).

###############################################################################
# Formula pieces (pillar covariate set from cov.list)
###############################################################################
Rhs<-function(...){paste(c(...),collapse=" + ")}

CovFixc<-function(N.df){cov.list[[N.df]]$cov_fixc}
CovFixn<-function(N.df){cov.list[[N.df]]$cov_fixn}
PSFormula<-
  function(N.df){
    paste0("I(CM_Stroke==\"Yes\") ~ ",
           Rhs(CovFixc(N.df),CovFixn(N.df),cov.list[[N.df]]$cov_mix))}
AdjRhs<-function(N.df){Rhs("CM_Stroke",CovFixc(N.df),CovFixn(N.df))}

# sIPW exactly as Analysis.R:394-397 (the means are taken over the data passed).
sIPWof<-
  function(PS,CM_Stroke){
    IPW<-(CM_Stroke=="Yes")*(1/PS)+(CM_Stroke=="No")*(1/(1-PS))
    mean(CM_Stroke=="Yes")*(CM_Stroke=="Yes")*IPW+
      mean(CM_Stroke=="No")*(CM_Stroke=="No")*IPW}

###############################################################################
# E1  Sex strata
###############################################################################
# All adjusted pillar estimands of Tables 2-4 plus the AIS cOR.
E1BuildOutcomes<-
  function(VarsMechanism.df,VarsSeverity.df,VarsOutcome.df){
    rbind(
      do.call(rbind,lapply(VarsMechanism.df$Characteristics[VarsMechanism.df$JTDB2004_2019],
        function(v){data.frame(pillar="mechanism",var=v,
          response=paste0("as.numeric(",v,"==\"Yes\")"),scale=c("RD","RR"))})),
      data.frame(pillar="severity",var=VarsSeverity.df$Characteristics[VarsSeverity.df$JTDB2004_2019],
                 response=VarsSeverity.df$Characteristics[VarsSeverity.df$JTDB2004_2019],
                 scale="MD"),
      do.call(rbind,lapply(which(VarsOutcome.df$JTDB2004_2019),function(i){
        .v<-VarsOutcome.df$Characteristics[i]
        if(VarsOutcome.df$RRsupported[i]){
          data.frame(pillar="outcome",var=.v,
                     response=paste0("as.numeric(",VarsOutcome.df$Response[i],")"),
                     scale=c("RD","RR"))
        }else{
          data.frame(pillar="outcome",var=.v,response=.v,scale="MD")}})),
      data.frame(pillar="ais",var=paste0("MaxAIS",1:9),response="AISoutcome",scale="cOR"))}

# Stratum data: rows of one sex, unused factor levels dropped, the
# within-stratum constant covariates identified (they cannot enter a model
# and are dropped from that stratum's PS and outcome models).
E1StratumData<-
  function(d,sex,covs.fixn){
    .d<-droplevels(d[d$Gender==sex,])
    .covs<-setdiff(covs.fixn,"Gender")
    .const<-.covs[vapply(.covs,function(v){length(unique(.d[[v]]))<2},logical(1))]
    list(d=.d,covs=setdiff(.covs,.const),const=.const)}
# Stratum PS formula (pillar formula minus Gender and the stratum constants).
E1PSFormula<-
  function(N.df,covs){
    paste0("I(CM_Stroke==\"Yes\") ~ ",Rhs(CovFixc(N.df),covs,"(1|InstituteID)"))}
E1AdjRhs<-function(N.df,covs){Rhs("CM_Stroke",CovFixc(N.df),covs)}

###############################################################################
# E2  Continuous-age MSM
###############################################################################
# One ns basis everywhere: knots fixed from the pooled-era observed Age
# (naive Age > 15 of both eras), ns(df = 3) placement (interior knots at the
# 1/3 and 2/3 quantiles, boundary knots at the range). The basis columns are
# materialised as AgeB1..AgeB3.
E2BuildBasis<-
  function(age){
    .b<-ns(age,df=3)
    list(knots=as.numeric(attr(.b,"knots")),
         Boundary.knots=as.numeric(attr(.b,"Boundary.knots")))}
E2Basis<-
  function(age,basis){
    .b<-ns(age,knots=basis$knots,Boundary.knots=basis$Boundary.knots)
    .b<-unclass(.b)[,1:3,drop=FALSE]
    colnames(.b)<-paste0("AgeB",1:3)
    as.data.frame(.b)}
E2.grid<-seq(40,95,by=5)
# restrict.hascode: the outcome is read from the AIS code rows. Under
# E4.population "hascode" its fit is restricted to HasCode patients (the
# 20261022 behaviour); under "all" NoCode patients count as 0.
E2.outcomes<-
  data.frame(
    outcome=c("SI_Fall","HeadAIS3","LowerExtAIS3","femur_any",
              "OP_AnyCranialSurgery","HospitalMortality"),
    label=c("Ground-level fall","Head AIS >= 3","Lower-extremity AIS >= 3",
            "Femur fracture, any site","Cranial surgery","In-hospital mortality"),
    response=c("as.numeric(SI_Fall==\"Yes\")","as.numeric(MaxAIS1>=3)",
               "as.numeric(MaxAIS8>=3)","as.numeric(femur_any)",
               "as.numeric(OP_AnyCranialSurgery==\"Yes\")",
               "as.numeric(HospitalMortality==\"Died\")"),
    primary.scale=c("RD","RR","RR","RD","RR","RR"),
    restrict.hascode=c(FALSE,FALSE,FALSE,TRUE,FALSE,FALSE),
    stringsAsFactors=FALSE)
E2.rhs<-"CM_Stroke * (AgeB1 + AgeB2 + AgeB3)"

# Grid of RD / log RR from the MSM coefficients b (vcov V) at ages `grid`.
# Delta method: d p/d b = p(1-p) x ; d log p/d b = (1-p) x.
E2Grid<-
  function(b,V,stroke.levels,basis,grid=E2.grid){
    .X<-function(a){
      .nd<-data.frame(CM_Stroke=factor(a,levels=stroke.levels),E2Basis(grid,basis))
      stats::model.matrix(stats::as.formula(paste("~",E2.rhs)),.nd)}
    .X1<-.X("Yes"); .X0<-.X("No")
    stopifnot(identical(colnames(.X1),names(b)))
    .p1<-stats::plogis(drop(.X1%*%b)); .p0<-stats::plogis(drop(.X0%*%b))
    .gRD<-.X1*(.p1*(1-.p1))-.X0*(.p0*(1-.p0))
    .gRR<-.X1*(1-.p1)-.X0*(1-.p0)
    data.frame(age=grid,p1=.p1,p0=.p0,
      RD=.p1-.p0,RD.se=sqrt(rowSums((.gRD%*%V)*.gRD)),
      logRR=log(.p1)-log(.p0),logRR.se=sqrt(rowSums((.gRR%*%V)*.gRR)))}

###############################################################################
# E3  Cutpoint-specific binary outcomes, MaxAISk >= c
###############################################################################
# A cell is fitted only if the stroke group of that era's NAIVE (observed,
# Age > 15) data has >= min.events events.
E3BuildCells<-
  function(naive.list,min.events){
    .cells<-
      do.call(rbind,lapply(1:2,function(N.df){
        do.call(rbind,lapply(1:9,function(k){
          do.call(rbind,lapply(1:5,function(c){
            .d<-naive.list[[N.df]]
            .y<-.d[[paste0("MaxAIS",k)]]>=c
            data.frame(era=N.df,region=k,cut=c,
                       events.stroke.naive=sum(.y&.d$CM_Stroke=="Yes",na.rm=TRUE),
                       events.control.naive=sum(.y&.d$CM_Stroke=="No",na.rm=TRUE))}))}))}))
    .cells$fit<-.cells$events.stroke.naive>=min.events
    .cells}
E3Response<-function(region,cut){sprintf("as.numeric(MaxAIS%d>=%d)",region,cut)}

###############################################################################
# E4  Lower-extremity injury-site indicators from the raw AIS codes
###############################################################################
# Codes are matched on the FULL 6-digit predot code (floor of the AIS code).
# Era1 lookup AIS1998code.2021 is keyed by sid; Era2 AIS2008code.2025 by
# uniqueId = JTDB2025$UniqueID (never the Era2 sid). The raw files give the
# key of each canonical row; row identity with ListTIS.0 is asserted on Age
# and InstituteID before any key is used.
# NOTE: 853000 is symphysis pubis in AIS98 (Era1, pelvis_acet) but femur NFS
# in AIS 2005 Update 2008 (Era2, femur_NFS).
InRange<-function(x,lo,hi){x>=lo&x<=hi}
LECategory<-
  list(
    # Era1, AIS98
    function(p){
      dplyr::case_when(
        p %in% c(851808,851810,851812)              ~"proximal_femur",
        p %in% c(851814,851818,851822,851804)       ~"other_femur",
        p %in% c(851800,851801)                     ~"femur_NFS",
        InRange(p,852600,852610)|p %in% c(852800,853000) ~"pelvis_acet",
        InRange(p,853404,853422)|InRange(p,851605,851614)|p==852002 ~"lower_leg",
        p%/%100000==8                               ~"other",
        TRUE~NA_character_)},
    # Era2, AIS 2005 Update 2008
    function(p){
      dplyr::case_when(
        p %in% c(853111,853112,853151,853152,853161,853162,853171,853172) ~"proximal_femur",
        InRange(p,853221,853272)|InRange(p,853331,853372) ~"other_femur",
        p %in% c(853000,853001)                     ~"femur_NFS",
        InRange(p,856100,856174)|InRange(p,856200,856272) ~"pelvis_acet",
        InRange(p,854000,854372)|InRange(p,854441,854472)|p==852002 ~"lower_leg",
        p%/%100000==8                               ~"other",
        TRUE~NA_character_)})
E4.cats<-c("proximal_femur","other_femur","femur_NFS","pelvis_acet",
           "lower_leg","other","femur_any")
# "unknown" = NoCode (no AIS code rows at all). Fitted only under
# E4.population "all" (it is identically 0 within HasCode).
E4.unknown<-"unknown"
E4FitCats<-
  function(population){
    stopifnot(population %in% c("all","hascode"))
    if(population=="all"){c(E4.cats,E4.unknown)}else{E4.cats}}

# Indicator table per era, one row per canonical row of ListTIS.0[[era]]:
# CanonRow, HasCode, the E4.cats, femur_any.no851818 (audit only) and unknown.
# loader(file, envir) loads one RData file (the caller's Dropbox guard).
E4BuildIndicators<-
  function(ListTIS.0,loader=function(f,envir){load(f,envir=envir)}){
    .raw<-new.env()
    loader(paste0(datasource2004.loc(),"JTDB2021_SuppFix20260719.RData"),.raw)
    loader(paste0(datasource2004.loc(),"JTDB2021_AIS1998rawFix20220225.RData"),.raw)
    loader(paste0(datasource2025.loc(),"JTDB2025_ReconcileFix20260922.RData"),.raw)
    loader(paste0(datasource2025.loc(),"JTDB2025_AIS2008raw.RData"),.raw)
    stopifnot(
      identical(attr(.raw$JTDB2025,"build"),"JTDB2025_ReconcileFix20260922"),
      identical(dim(.raw$JTDB2025),c(230528L,444L)),
      nrow(.raw$JTDB2021)==338744L)
    .keys<-list(as.character(.raw$JTDB2021$sid),as.character(.raw$JTDB2025$UniqueID))
    .rawAge<-list(.raw$JTDB2021$Age,.raw$JTDB2025$Age)
    .rawInst<-list(.raw$JTDB2021$InstituteID,.raw$JTDB2025$InstituteID)
    .codes<-list(
      data.frame(key=as.character(.raw$AIS1998code.2021$sid),
                 pre=floor(.raw$AIS1998code.2021$AIS_code)),
      data.frame(key=as.character(.raw$AIS2008code.2025$uniqueId),
                 pre=floor(.raw$AIS2008code.2025$AIS2008)))
    rm(.raw); invisible(gc())
    E4.ind<-list(); E4.codemap<-list()
    for(N.df in 1:2){
      stopifnot(
        anyDuplicated(.keys[[N.df]])==0,
        length(.keys[[N.df]])==nrow(ListTIS.0[[N.df]]),
        isTRUE(all.equal(as.numeric(.rawAge[[N.df]]),as.numeric(ListTIS.0[[N.df]]$Age))),
        identical(as.character(.rawInst[[N.df]]),as.character(ListTIS.0[[N.df]]$InstituteID)),
        all(.codes[[N.df]]$key %in% .keys[[N.df]]))
      .c<-.codes[[N.df]]
      .c$cat<-LECategory[[N.df]](.c$pre)
      # Observed code -> category map with code-row counts, for the audit record.
      E4.codemap[[N.df]]<-
        .c %>% dplyr::filter(!is.na(cat)) %>% dplyr::count(cat,pre,name="code.rows") %>%
        dplyr::arrange(cat,pre)
      .canon<-match(.c$key,.keys[[N.df]])
      .ind<-data.frame(CanonRow=seq_len(nrow(ListTIS.0[[N.df]])))
      .ind$HasCode<-.ind$CanonRow %in% .canon
      for(.k in setdiff(E4.cats,"femur_any")){
        .ind[[.k]]<-.ind$CanonRow %in% .canon[.c$cat %in% .k]}
      .ind$femur_any<-.ind$proximal_femur|.ind$other_femur|.ind$femur_NFS
      # Audit only: femur_any without 851818 (the prior audit's Era1 code set).
      .ind$femur_any.no851818<-
        .ind$CanonRow %in% .canon[.c$cat %in% c("proximal_femur","other_femur","femur_NFS")&
                                    .c$pre!=851818]
      .ind[[E4.unknown]]<-!.ind$HasCode
      E4.ind[[N.df]]<-.ind}
    list(ind=E4.ind,codemap=E4.codemap)}
