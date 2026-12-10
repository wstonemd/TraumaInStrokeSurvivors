# MakeTableMortalityRule.R (TraumaInStroke)
# EDIT-TOKEN: TIS-MS-DRAFT1-20261202-A
#
# Supplemental Table: crude comparison of in-hospital and emergency department
# (ED) mortality under the data-handling rule of PrepareDataset.R and under
# alternative rules, plus the number of patients reclassified to in-hospital
# death by that rule.
#
# Data: TraumaInStroke_DatasetPrep20260924_m2i2.RData (data.loc()),
#   ListTIS.0  raw, AIS-classified, BEFORE the data-handling rules
#   ListTIS.1  AFTER the rules, before imputation (same rows, same order:
#              PrepareDataset.R builds ListTIS.1 from ListTIS.0 with mutate()
#              and select() only).
# The m2i2 checkpoint is used because ListTIS.0/ListTIS.1 are the same in
# every checkpoint of the 20260924 build (they precede imputation).
#
# Population: observed age > 15 (ListTIS.1$Age, after the age outlier rule)
# and observed exposure. Missing outcomes are removed from denominators. No
# weights, no imputation; crude RR with log-Wald 95% CI.
#
# Rules compared (PrepareDataset.R:555-563, :617-625):
#   In-hospital death, current rule   ListTIS.1$HospitalMortality: recorded
#       survival overridden to death after an ED death or a maximal injury
#       (AIS 6 in any region).
#   In-hospital death, recorded       ListTIS.0$HospitalMortality as
#       discharge status                  registered (no reclassification).
#   ED death, current rule            ListTIS.1$ERMortality (as recorded).
#   ED death, alternative             ED death set to missing if survival to
#       discharge was recorded or the stay was 3 or more calendar days
#       (raw stay in bed-days + 1, negatives treated as missing).
#
# Output: data.loc() MortalityRuleTable<YYYYMMDD>.RData with
#   MortalityRuleTable   one row per dataset x rule
#   MortalityRuleReclass reclassified counts by dataset x exposure
#   MortalityRuleMeta    provenance
# The file name is registered in ResultsConfig.R (key "mortrule");
# MakeMortalityRuleHux() below formats the table for Supplement.qmd.
#
# Run: Rscript MakeTableMortalityRule.R   (single-threaded; ~1 min)

suppressMessages({library(dplyr)})
if(!exists("data.loc")) source("BeforeAnalysis.R")

MORT.INPUT<-"TraumaInStroke_DatasetPrep20260924_m2i2.RData"
MORT.ERA.LABEL<-c("1"="JTDB2004 dataset (2004\u20132019)",
                  "2"="JTDB2019 dataset (2019\u20132024)")

# Same definition as PrepareDataset.R:476-482 (UnsurvivableInjuryEstimate).
MortAIS6<-
  function(data){
    rowMeans(sapply(grep("MaxAIS",names(data)),function(i){data[,i] %in% 6}))>0}

# Crude RR, log-Wald CI, from 0/1 outcome (NA removed) by exposure.
MortCrude<-
  function(y,x){
    .ok<-!is.na(y)&!is.na(x)
    .y<-y[.ok]; .x<-x[.ok]
    a<-sum(.y[.x]); n1<-sum(.x); c<-sum(.y[!.x]); n0<-sum(!.x)
    rr<-(a/n1)/(c/n0)
    se<-sqrt(1/a-1/n1+1/c-1/n0)
    data.frame(n.stroke=a,N.stroke=n1,n.control=c,N.control=n0,
               rr=rr,lo=exp(log(rr)-1.96*se),hi=exp(log(rr)+1.96*se))}

BuildMortalityRule<-
  function(){
    .e<-new.env()
    load(paste0(data.loc(),MORT.INPUT),envir=.e)
    .tab<-list(); .rc<-list()
    for(N.df in 1:2){
      .r<-.e$ListTIS.0[[N.df]]; .p<-.e$ListTIS.1[[N.df]]
      stopifnot(nrow(.r)==nrow(.p),
                identical(as.character(.r$InstituteID),as.character(.p$InstituteID)))
      .sel<-(.p$Age>15) %in% TRUE & !is.na(.p$CM_Stroke)
      .r<-.r[.sel,]; .p<-.p[.sel,]
      .x<-.p$CM_Stroke=="Yes"
      .died<-function(v) ifelse(is.na(v),NA,as.numeric(v=="Died"))
      # Raw stay in calendar days (PrepareDataset.R:533-535 convention).
      .stay<-ifelse((.r$HospitalStay<0) %in% TRUE,NA,.r$HospitalStay+1)
      .ed<-.died(.p$ERMortality)
      .ed.alt<-ifelse(.ed==1&((.r$HospitalMortality=="Survived") %in% TRUE|
                                (.stay>=3) %in% TRUE),NA,.ed)
      .rules<-list(
        hosp.current =.died(.p$HospitalMortality),
        hosp.recorded=.died(.r$HospitalMortality),
        ed.current   =.ed,
        ed.alt       =.ed.alt)
      for(.k in names(.rules)){
        .tab[[length(.tab)+1]]<-
          cbind(data.frame(era=N.df,rule=.k),MortCrude(.rules[[.k]],.x))}
      # Reclassified to in-hospital death: recorded survival AND (ED death OR
      # maximal injury) -- PrepareDataset.R:555-557.
      .surv<-(.r$HospitalMortality=="Survived") %in% TRUE
      .viaED<-.surv&(.r$ERMortality=="Died") %in% TRUE
      .viaAIS<-.surv&MortAIS6(.r)
      stopifnot(all(((.viaED|.viaAIS))==
                      ((.p$HospitalMortality=="Died") %in% TRUE&.surv)))
      # Same counts over ALL registered records (every age), before selection:
      # the rule is applied to the whole dataset in PrepareDataset.R.
      .R<-.e$ListTIS.0[[N.df]]
      .S<-(.R$HospitalMortality=="Survived") %in% TRUE
      .E<-.S&(.R$ERMortality=="Died") %in% TRUE; .A<-.S&MortAIS6(.R)
      .rc[[length(.rc)+1]]<-
        data.frame(era=N.df,group="all.records",N=nrow(.R),reclassified=sum(.E|.A),
                   via.ED=sum(.E),via.AIS6=sum(.A),both=sum(.E&.A))
      for(.g in c("stroke","control","all")){
        .m<-switch(.g,stroke=.x,control=!.x,all=rep(TRUE,length(.x)))
        .rc[[length(.rc)+1]]<-
          data.frame(era=N.df,group=.g,N=sum(.m),
                     reclassified=sum((.viaED|.viaAIS)[.m]),
                     via.ED=sum(.viaED[.m]),via.AIS6=sum(.viaAIS[.m]),
                     both=sum((.viaED&.viaAIS)[.m]))}}
    MortalityRuleTable<-do.call(rbind,.tab)
    MortalityRuleReclass<-do.call(rbind,.rc)
    # JTDB2004: blank discharge destination (-> missing, imputed) whose
    # separate hospital-outcome item ("Outcome") records survival; raw data.
    .raw<-new.env()
    load(paste0(datasource2004.loc(),"JTDB2021_SuppFix20260719.RData"),envir=.raw)
    .era1.blank.surv<-sum(is.na(.raw$JTDB2021$DischargeTo)&
                            (.raw$JTDB2021$Outcome=="Survived") %in% TRUE)
    rm(.raw); invisible(gc())
    MortalityRuleMeta<-
      list(input=MORT.INPUT,
           era1.blank.discharge.survived=.era1.blank.surv,built=format(Sys.time(),"%Y-%m-%dT%H:%M:%S%z"),
           population="observed Age > 15 and observed CM_Stroke; outcome NA removed",
           ci="log-Wald",token="TIS-MS-DRAFT1-20261202-A")
    .f<-paste0(data.loc(),"MortalityRuleTable",format(Sys.Date(),"%Y%m%d"),".RData")
    save(MortalityRuleTable,MortalityRuleReclass,MortalityRuleMeta,file=.f)
    message("saved ",.f)
    invisible(list(table=MortalityRuleTable,reclass=MortalityRuleReclass))}

###############################################################################
# Formatting for Supplement.qmd (reads the objects loaded from ResultsConfig.R
# key "mortrule")
###############################################################################
MORT.RULE.LABEL<-
  c(hosp.current ="In-hospital death, data-handling rule",
    hosp.recorded="In-hospital death, recorded discharge status",
    ed.current   ="ED death, data-handling rule",
    ed.alt       =paste("ED death, set to missing if survival to discharge",
                        "was recorded or the stay was 3 or more calendar days"))

MakeMortalityRuleHux<-
  function(tab=MortalityRuleTable,rc=MortalityRuleReclass){
    .np<-function(n,N) sprintf("%s/%s (%s)",format(n,big.mark=","),
                               format(N,big.mark=","),
                               format(round(100*n/N,1),nsmall=1))
    .rr<-function(r) Cell.b(r$rr,r$lo,r$hi,xdigits=2,yzdigits=2)
    .rows<-list(c("","History of stroke, n/N (%)","Control, n/N (%)",
                  "Crude risk ratio [95% CI]"))
    .head<-integer(0)
    for(N.df in 1:2){
      .rows[[length(.rows)+1]]<-c(MORT.ERA.LABEL[[as.character(N.df)]],"","","")
      .head<-c(.head,length(.rows))
      for(.k in names(MORT.RULE.LABEL)){
        .r<-tab[tab$era==N.df&tab$rule==.k,]
        .rows[[length(.rows)+1]]<-
          c(paste0("  ",MORT.RULE.LABEL[[.k]]),.np(.r$n.stroke,.r$N.stroke),
            .np(.r$n.control,.r$N.control),.rr(.r))}}
    .rows[[length(.rows)+1]]<-
      c("Reclassified to in-hospital death, n (%)","History of stroke","Control","All")
    .head2<-length(.rows)
    for(N.df in 1:2){
      .rows[[length(.rows)+1]]<-c(MORT.ERA.LABEL[[as.character(N.df)]],"","","")
      .head<-c(.head,length(.rows))
      for(.v in c("reclassified","via.ED","via.AIS6","both")){
        .lab<-c(reclassified="Any",via.ED="After an ED death",
                via.AIS6="With a maximal injury (AIS 6)",
                both="Both")[[.v]]
        .cells<-vapply(c("stroke","control","all"),function(.g){
          .x<-rc[rc$era==N.df&rc$group==.g,]
          sprintf("%s (%s)",format(.x[[.v]],big.mark=","),
                  format(round(100*.x[[.v]]/.x$N,2),nsmall=2))},"")
        .rows[[length(.rows)+1]]<-c(paste0("  ",.lab),.cells)}}
    .m<-do.call(rbind,.rows)
    .ht<-huxtable::as_hux(.m,add_colnames=FALSE)
    huxtable::number_format(.ht)<-NA
    huxtable::align(.ht)[,2:4]<-"right"
    huxtable::bold(.ht)[c(1,.head2),]<-TRUE
    huxtable::italic(.ht)[.head,1]<-TRUE
    huxtable::top_border(.ht)[1,]<-1
    huxtable::bottom_border(.ht)[1,]<-1
    huxtable::top_border(.ht)[.head2,]<-1
    huxtable::bottom_border(.ht)[.head2,]<-1
    huxtable::bottom_border(.ht)[nrow(.ht),]<-1
    huxtable::width(.ht)<-1
    .ht<-huxtable::add_footnote(.ht,paste(
      "Patients aged 16 years or older (observed age) with an observed history",
      "of stroke; patients with a missing outcome were excluded from the",
      "denominator of that row. Percentages of reclassified patients are of all",
      "patients in the group. ED, emergency department; AIS, Abbreviated Injury",
      "Scale; CI, confidence interval (log-Wald)."),border=0)
    .ht}

if(any(grepl("^--file=.*MakeTableMortalityRule\\.R$",commandArgs(trailingOnly=FALSE)))){
  .o<-BuildMortalityRule()
  print(.o$table,digits=4)
  print(.o$reclass)
  load(list.files(data.loc(),"^MortalityRuleTable[0-9]{8}\\.RData$",full.names=TRUE)[1])
  cat("Era1 blank discharge destination with recorded survival:",
      MortalityRuleMeta$era1.blank.discharge.survived,"\n")}
