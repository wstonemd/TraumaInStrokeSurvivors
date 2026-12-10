# Analysis.R (TraumaInStroke)
# Analysis after MI.

# Preparation
source("BeforeAnalysis.R")
# DriveLetter        ;Indicate the working drive based on the OS environment
# datasource2004.loc ;Indicate the folder containing JTDB2004(2021)
# datasource2019.loc ;Indicate the folder containing JTDB2019(2024, frozen)
# datasource2025.loc ;Indicate the folder containing JTDB2019(2025 vintage)
# data.loc           ;Indicate the datahouse folder
# Build2LvList       ;Build list with 2 levels
# IntegrateVars      ;Integrate nominal variables
# TRIAGES            ;Compute TRIAGES score
# RTS                ;Compute RTS
# fit_ps_glmm        ;Estimate PS using glmm
# BuildDescTable     :Build table with descriptive statistics

options(encoding="UTF-8")
options(dplyr.summarise.inform = FALSE)

library(tidyverse)
library(conflicted)
conflict_prefer("filter", "dplyr")
conflict_prefer("lag", "dplyr")
conflict_prefer("select", "dplyr")
library(survey)
library(glmmTMB)
library(splines)
library(gtsummary)
library(parallel)
library(pbapply)
library(huxtable)
library(mice)

# Pillar cluster width (mechanism, severity, AIS, outcome clusters).
# THREAD-SWEEP-5f83 winner was 20x1, but at m=30 each ACTIVE worker
# retains 30 fits per rung. Set to 4 for the 2026-09-16 production run,
# chosen without a memory probe: projected peak 140-200 GB at 4
# concurrent workers (master included), roughly 30 h wall. Concurrency
# is bounded by the variables per era (mechanism 12, AIS 9, outcome 9,
# severity 6), so widths >= 12 are all equivalent; only a width below 12
# lowers the peak. The count changes no estimate: pillars parLapply over
# variables and no seed or split is tied to the worker count.
N.cores.pillar<-4

# ---- Weight-truncation sensitivity switch ---------------------------------
# NULL (the default, and the primary analysis) means no truncation and no
# change of any kind to the computation below. Set to a length-2 vector of
# probabilities, e.g. c(0.01,0.99), to run the sensitivity analysis in which
# sIPW is clipped at those quantiles SEPARATELY WITHIN the exposed and the
# control group, per era and per imputation.
#
# Nothing else in this file branches on it except (a) the truncation block
# itself, which is skipped entirely when NULL, and (b) the output file names,
# so that a sensitivity run can never overwrite the primary Results or
# workspace. The guards below make that a hard error rather than a convention.
if(!exists("IPW.truncate")) IPW.truncate<-NULL
IPW.truncate.active<-!is.null(IPW.truncate)
if(IPW.truncate.active){
  stopifnot(
    is.numeric(IPW.truncate), length(IPW.truncate)==2,
    !any(is.na(IPW.truncate)),
    IPW.truncate[1]>=0, IPW.truncate[2]<=1,
    IPW.truncate[1]<IPW.truncate[2])}

# Output tag and Results path. `Analysis.tag` is also read by the run wrapper
# to name the saved workspace (AnalysisWorkspace<tag><date>.RData).
Analysis.tag<-if(IPW.truncate.active){"SensTrunc"}else{""}
Results.file.out<-
  paste0(data.loc(),"Results",Analysis.tag,"20260924.RData")
# A sensitivity run must land on the SensTrunc name and the primary run must
# land on the primary name; neither can reach the other's file.
stopifnot(
  IPW.truncate.active==grepl("SensTrunc",Results.file.out,fixed=TRUE),
  IPW.truncate.active!=
    identical(basename(Results.file.out),"Results20260924.RData"))
cat(sprintf("IPW.truncate: %s | Results -> %s\n",
            if(IPW.truncate.active){
              paste0("c(",paste(IPW.truncate,collapse=","),")")}else{"NULL"},
            basename(Results.file.out)))

# Load data after MI.
load(paste0(data.loc(),"TraumaInStroke_DatasetPrep20260924_m30i30.RData"))

# Postprocessing after MI on multiply-imputed and naive dataset
ListTIS.2<-
  Build2LvList(
    N.df=1:length(ListTIS.2),
    N.id=1:(N.impute+1),
    FUN1=function(N.df){
      append(ListTIS.2[[N.df]],list(ListTIS.1[[N.df]]))},
    FUN2=function(N.df,N.id,res1){
      res1[[N.id]] %>% 
        mutate(
          TRIAGES.score=
            TRIAGES(Age,GCS,RR,SBP),
          RTS=
            RTS(GCS,RR,SBP),
          # Derived here for all slices (imputed + naive) from OnsetYear;
          # single source of truth.
          OnsetYear2ybin=
            factor(OnsetYear-(OnsetYear %% 2)),
          OP_AnySurgery=
            IntegrateVars(
              dataset=.,
              Strings=str_subset(names(res1[[1]]),"OP_")),
          HospitalFreeDays28=
            c(0,27:0)[
              cut(
                (HospitalMortality!="Died")*HospitalStay,
                breaks=c(0:28,Inf),
                right=F)],
          HospitalFreeDays90=
            c(0,89:0)[
              cut(
                (HospitalMortality!="Died")*HospitalStay,
                breaks=c(0:90,Inf),
                right=F)],
          # Selection criteria after the MI
          ParticipantSelection=
            ((Age>15) %in% T))
    })

# Separate the multiply-imputed and naive datasets.
# Application of the participant selection criteria
ListTIS.3<-
  Build2LvList(
    N.df=1:length(ListTIS.2),
    N.id=1:(N.impute+1),
    FUN2=function(N.df,N.id){
      ListTIS.2[[N.df]][[N.id]] %>%
        filter(ParticipantSelection) %>%
        select(-ParticipantSelection)
      })
ListTIS.3.naive<-
  lapply(
    1:length(ListTIS.3),
    function(N.df){
      ListTIS.3[[N.df]][[N.impute+1]]
      })
for(N.df in 1:length(ListTIS.2)){
  ListTIS.2[[N.df]][[N.impute+1]]<-NULL
  ListTIS.3[[N.df]][[N.impute+1]]<-NULL
}

# Build data for tree
Results<-list()
Results[[1]]<-
  lapply(
    1:length(ListTIS.2),
    function(N.df){
      matrix(
        # Number of participants before the multiple imputation.
        c(nrow(ListTIS.0[[N.df]])-nrow(ListTIS.1[[N.df]]),nrow(ListTIS.1[[N.df]]),
          length(levels(droplevels(ListTIS.1[[N.df]]$InstituteID))),
          rowMeans(
            sapply(
              1:N.impute,
              function(N.id){
                table(ListTIS.2[[N.df]][[N.id]]$ParticipantSelection)})),
          mean(
            sapply(
            1:N.impute,
            function(N.id){
              length(levels(droplevels(ListTIS.2[[N.df]][[N.id]]$InstituteID)))}))),
        ncol=3,byrow=T,
        dimnames=
          list(
            c("Registered patients","Aged ≥16"),
            c("Excluded","Included","Number of hospitals")))})
Results[[1]]<-
  append(Results[[1]],list(Results[[1]][[1]]+Results[[1]][[2]]))
names(Results)[1]<-"Participant selection"
names(Results[[1]])<-c(
  "The Japan Trauma Databank 2004-2019",
  "The Japan Trauma Databank 2019-2024",
  "Combined")

# Estimate the weight of the dataset after MI 
ListTIS.3<-
  Build2LvList(
    N.df=1:length(ListTIS.3),
    N.id=1:N.impute,
    FUN1=function(N.df){
      .weights<-
        sapply(
          1:N.impute,
          function(N.id){
            nrow(ListTIS.3[[N.df]][[N.id]])})
      .weights<-
        mean(.weights)/.weights/N.impute},
    FUN2=function(N.df,N.id,.weights){
      ListTIS.3[[N.df]][[N.id]] %>% 
        mutate(MIweights=.weights[N.id]) %>%
        return})

# Definition of the variables for PS estimation and baseline characteristics
.years<-
  unique(
    c(levels(ListTIS.3[[1]][[1]]$OnsetYear2ybin),
      levels(ListTIS.3[[2]][[1]]$OnsetYear2ybin)))
# Display labels for the 2-year injury-year bins. The binning itself
# (factor(OnsetYear - OnsetYear %% 2)) and the model are unchanged; only the
# printed label is derived here. Each bin is labelled by the injury years
# actually observed in the data for that bin, pooled across BOTH eras: a bin
# holding two years prints "2004\u20132005", a bin holding a single year prints
# that year alone (e.g. the terminal "2024" bin, which holds 2024 only).
# Derived from the data, never from a hard-coded year list.
.years.observed<-
  sort(
    unique(
      as.numeric(
        unlist(
          lapply(
            1:length(ListTIS.3),
            function(N.df){
              lapply(
                1:length(ListTIS.3[[N.df]]),
                function(N.id){
                  unique(ListTIS.3[[N.df]][[N.id]]$OnsetYear)})})))))
.years.labels<-
  vapply(
    .years,
    function(.bin){
      .inbin<-
        .years.observed[.years.observed %in% (as.numeric(.bin)+0:1)]
      if(length(.inbin)==0){
        # Bin with no observed year: fall back to the nominal 2-year range.
        paste(.bin,as.numeric(.bin)+1,sep="\u2013")
      }else if(length(.inbin)==1){
        as.character(.inbin)
      }else{
        paste(min(.inbin),max(.inbin),sep="\u2013")}},
    character(1),
    USE.NAMES=FALSE)
VarsBaseline.df<-
  data.frame(
    Labels=
      # Check the appropriateness of inserted spaces for indenting in use with
      # tbl_summary (Under construction)
      c("Age, year old","Sex",
        levels(ListTIS.0[[1]]$Gender),
        "Preinjury comorbidities",
        "Cardiovascular diseases",
        "Coronary heart disease","Congestive heart failure",
        "Peripheral arterial disease","Hypertension","Other",
        "Neuropsychological diseases",
        "Psychotic disorder","Dementia","Other",
        "Respiratory diseases",
        "Bronchial asthma","Chronic obstructive lung disease",
        "Chronic lung disease","Other",
        "Connective tissue disease",
        "Digestive system diseases",
        "Peptic ulcer","Inflammatory bowel disease","Chronic hepatitis",
        "Liver chirrhosis","Mild liver disease",
        "Moderate to severe liver disease","Other",
        "Endocrine system diseases",
        "Diabetes mellitus","Uncomplicated diabetes mellitus",
        "Advanced diabetes mellitus","Other",
        "Renal diseases",
        "Chronic renal failure","Moderate to severe kidney disease",
        "Neoplasms",
        "Solid malignancy","Metastatic malignancy","Hematologic disorders",
        "Leukemia","Lymphoma and multiple myeloma",
        "Adult immunodeficiency syndrome",
        "Other conditions",
        "Obesity","Pregnancy","Other",
        "Year of suffering injury",
        .years.labels,
        "Institutes"),
   Characteristics=
      c("Age","Gender",
        levels(ListTIS.0[[1]]$Gender),
        "Blanc_00", # Preinjury comorbidities
        "Blanc_01", # Cardiovascular diseases except for stroke
        "CM_CHD","CM_CHF","CM_PAD","CM_HT","CM_OthCardio",
        "Blanc_02", # Neurological
        "CM_Psy","CM_Dementia","CM_OthNeuro",
        "Blanc_03", # Respiratory
        "CM_BA","CM_COPD","CM_ChronicLungDis","CM_OthLung",
        "CM_CollagenDis",
        "Blanc_04", # Digestive
        "CM_PeptUlc","CM_IBD","CM_CH","CM_LC","CM_MildLiverDis",
        "CM_ModerateLiverDis","CM_OthDigest",
        "Blanc_05", # Endocrine
        "CM_DM","CM_UncomplicatedDM","CM_AdvancedDM","CM_OthEndo",
        "Blanc_06", # Renal
        "CM_CRF","CM_ModerateSevereKidneyDisease",
        "Blanc_07", # Neoplasms
        "CM_Malig","CM_MetastaticMalig","CM_Hemat","CM_Leukemia","CM_LymphomaMM",
        "CM_AIDS",
        "Blanc_08", # Other conditions
        "CM_Obese","CM_Preg","CM_Oth",
        # Year of Onset
        "OnsetYear2ybin",
        .years,
        # Institutes
        "InstituteID"),
   LeftPadding=
     c(0,0,rep(1,2),0,1,2,2,2,2,2,1,2,2,2,1,2,2,2,2,1,1,2,2,2,2,2,2,2,1,2,2,2,2,
       1,2,2,1,2,2,2,2,2,1,1,2,2,2,0,rep(1,length(.years)),0)) %>% 
  mutate(
    JTDB2004=Characteristics %in% 
      c("Age","Gender",
        str_subset(names(ListTIS.3[[1]][[1]]),"^CM_"),
        "OnsetYear2ybin","InstituteID"),
    JTDB2019=Characteristics %in% 
      c("Age","Gender",
        str_subset(names(ListTIS.3[[2]][[1]]),"^CM_"),
        "OnsetYear2ybin","InstituteID"))

# Denifition of the covariates used in doubly robust estimation
cov.list<-
  lapply(
    1:length(ListTIS.3),
    function(N.df){
      .base<-
        VarsBaseline.df[-c(1,nrow(VarsBaseline.df)),]
      return(
        list(
          cov_exp=
            "CM_Stroke",
          # Spline function applied to continuous variables
          cov_fixc=
            "ns(Age,
            knots=quantile(Age,probs=c(0.35,0.65),na.rm=T),
          Boundary.knots=quantile(Age,probs=c(0.05,0.95),na.rm=T))",
          cov_fixn=
            dplyr::filter(.base,.base[,c("JTDB2004","JTDB2019")[N.df]])[,"Characteristics"],
          cov_mix=
            "(1|InstituteID)"))
    })

# Propensity score weighting
# Build formula for the propensity score estimation.
formula_ps.list<-
  lapply(
    1:length(cov.list),
    function(N.df){
      update(
        reformulate(
          unlist(
            cov.list[[N.df]][c("cov_fixc","cov_fixn","cov_mix")])),
            I(CM_Stroke=="Yes")~.)
    })

# Propensity score estimation on parallel computing platform
# Parallel width is bounded by pblapply over N.impute, so min(m, 20)
# workers suffice (2 at the m=2 development default, 20 at m=30).
cl<-makeCluster(min(N.impute,20),setup_strategy="sequential")
clusterEvalQ(cl,{
  # Workers do NOT inherit the parent's BLAS/OMP caps — cap worker-side
  # so linear algebra stays single-threaded (THREAD-SWEEP-5f83).
  RhpcBLASctl::blas_set_num_threads(1)
  RhpcBLASctl::omp_set_num_threads(1)
  library(glmmTMB)
  library(dplyr)
  library(splines)
  })
clusterExport(
  cl,varlist=c("fit_ps_glmm", "N.impute", "formula_ps.list"))
ListTIS.3PS<-
  lapply(
    1:length(ListTIS.3),
    function(N.df){
      .datalist=ListTIS.3[[N.df]]
      .formula=formula_ps.list[[N.df]]
      clusterExport(
        cl,varlist=c(".datalist",".formula"),envir=environment())
      cat(sprintf("\nProcessing data chunk %d / %d...\n",N.df,length(ListTIS.3)))
      return(
        pblapply(
          X=1:N.impute,
          FUN=function(N.id){
            fit_ps_glmm(
              data=.datalist[[N.id]],
              formula=.formula)},
          cl=cl))
      })
stopCluster(cl)
rm(cl)
gc()

# Estimation of IPW and stabilized IPW (sIPW)
ListTIS.3<-
  Build2LvList(
    N.df=1:length(ListTIS.3),
    N.id=1:N.impute,
    FUN2=function(N.df,N.id){
      ListTIS.3[[N.df]][[N.id]] %>%
        mutate(
          PS=ListTIS.3PS[[N.df]][[N.id]]$PS,
          # Also estimate stabilized IPW
          IPW=(CM_Stroke=="Yes")*(1/PS)+(CM_Stroke=="No")*(1/(1-PS)),
          sIPW=
            mean(CM_Stroke=="Yes")*(CM_Stroke=="Yes")*IPW+
            mean(CM_Stroke =="No")*(CM_Stroke =="No")*IPW)
    })

# ---- Weight truncation (sensitivity analysis only) ------------------------
# Skipped entirely when IPW.truncate is NULL, so the primary path reaches the
# next statement with exactly the ListTIS.3 the mutate above produced.
#
# The cut points are taken WITHIN exposure group, within era and within
# imputation: the exposed and control weight distributions are on different
# scales (the control sIPW sits near 1, the exposed has the long tail), so a
# whole-sample quantile would put both cuts inside the exposed tail and leave
# the controls untouched. Group-wise quantiles clip each arm on its own scale.
IPW.truncate.cuts<-NULL
if(IPW.truncate.active){
  # Pass 1: record the cuts, per era x group x imputation, before anything is
  # modified. This is the audit record, not an intermediate.
  IPW.truncate.cuts<-
    do.call(
      rbind,
      lapply(
        1:length(ListTIS.3),
        function(N.df){
          do.call(
            rbind,
            lapply(
              1:N.impute,
              function(N.id){
                .d<-ListTIS.3[[N.df]][[N.id]]
                do.call(
                  rbind,
                  lapply(
                    c("Yes","No"),
                    function(.g){
                      .w<-.d$sIPW[.d$CM_Stroke==.g]
                      .q<-quantile(.w,probs=IPW.truncate,names=FALSE)
                      data.frame(
                        era=N.df,imp=N.id,group=.g,n=length(.w),
                        lo=.q[1],hi=.q[2],
                        n.clipped.lo=sum(.w<.q[1]),
                        n.clipped.hi=sum(.w>.q[2]),
                        max.before=max(.w),
                        stringsAsFactors=FALSE)}))}))}))
  # Pass 2: apply the clip, using the recorded cuts so the two passes cannot
  # disagree.
  ListTIS.3<-
    Build2LvList(
      N.df=1:length(ListTIS.3),
      N.id=1:N.impute,
      FUN2=function(N.df,N.id){
        .d<-ListTIS.3[[N.df]][[N.id]]
        for(.g in c("Yes","No")){
          .k<-.d$CM_Stroke==.g
          .c<-IPW.truncate.cuts[
            IPW.truncate.cuts$era==N.df&
            IPW.truncate.cuts$imp==N.id&
            IPW.truncate.cuts$group==.g,]
          stopifnot(nrow(.c)==1)
          .d$sIPW[.k]<-pmin(pmax(.d$sIPW[.k],.c$lo),.c$hi)}
        .d})
  cat("IPW truncation applied at",
      paste0("c(",paste(IPW.truncate,collapse=","),")"),
      "within exposure group; cuts recorded for",
      nrow(IPW.truncate.cuts),"era x group x imputation strata\n")
  print(
    aggregate(cbind(lo,hi,max.before,n.clipped.lo,n.clipped.hi)~era+group,
              data=IPW.truncate.cuts,FUN=mean))}

rm(ListTIS.3PS,formula_ps.list,fit_ps_glmm)

# Build summary statistics for the tree (Results[[2]]).
List.N.BeforeWeighting<-
  lapply(
    1:length(ListTIS.3),
    function(N.df){
      sapply(
        1:N.impute,
        function(N.id){
          ListTIS.3[[N.df]][[N.id]] %>%
            group_by(CM_Stroke) %>%
            summarise(nn=sum(MIweights)) %>%
            dplyr::select(nn) %>% 
            unlist}) %>% 
        rowSums %>%
        rev})
List.N.AfterWeighting<-
  lapply(
    1:length(ListTIS.3),
    function(N.df){
      sapply(
        1:N.impute,
        function(N.id){
          ListTIS.3[[N.df]][[N.id]] %>%
            group_by(CM_Stroke) %>%
            summarise(nn=sum(MIweights*sIPW)) %>%
            dplyr::select(nn) %>% 
            unlist}) %>% 
        rowSums %>%
        rev})

# Compute effective sample size (ESS) based on Kish's approximation
List.N.EffectiveSampleSize<-
  lapply(
    1:length(ListTIS.3),
    function(N.df){
      sapply(
        1:N.impute,
        function(N.id){
          ListTIS.3[[N.df]][[N.id]] %>%
            group_by(CM_Stroke) %>%
            # Effective sample size after the stabilized IPW
            summarise(nn=sum(sIPW)^2/sum(sIPW^2)*mean(MIweights)) %>%
            dplyr::select(nn) %>% 
            unlist}) %>% 
        rowSums %>% 
        rev})
Results[[2]]<-
  matrix(
    c(NA,NA,
      unlist(List.N.BeforeWeighting[c(1,2)]),
      List.N.BeforeWeighting[[1]]+List.N.BeforeWeighting[[2]],
      NA,NA,
      unlist(List.N.AfterWeighting[c(1,2)]),
      List.N.AfterWeighting[[1]]+List.N.AfterWeighting[[2]],
      NA,NA,
      unlist(List.N.EffectiveSampleSize[c(1,2)]),
      List.N.EffectiveSampleSize[[1]]+List.N.EffectiveSampleSize[[2]]),
    ncol=2,byrow=T,
    dimnames=list(
      c("Before IPW","JTDB2004","JTDB2019","Total",
        "After IPW","JTDB2004","JTDB2019","Total",
        "Effective samplesize","JTDB2004","JTDB2019","Total"),
      c("History of stroke","Control")
    )) %>% 
  round(0)
names(Results)[[2]]<-
  "Effective sample size before and after inverse probability weighting"
rm(List.N.BeforeWeighting,List.N.AfterWeighting,List.N.EffectiveSampleSize)
save(Results,file=Results.file.out)

# Build Table for the baseline characteristics
# Build list of variables and labels 

# Data used in the table
DataBaseline.dflist=
  Build2LvList(
    N.df=1:length(ListTIS.3),
    N.id=1:N.impute,
    FUN2=function(N.df,N.id){
      ListTIS.3[[N.df]][[N.id]] %>%
        dplyr::select(
          c("CM_Stroke",
            filter(VarsBaseline.df,.data[[c("JTDB2004","JTDB2019")[N.df]]])[,"Characteristics"],
            "MIweights","sIPW")) %>%
        mutate(
          Gender=factor(Gender,labels=c("Male","Female")),
          CM_Stroke=factor(!(CM_Stroke=="Yes"),labels=c("History of stroke","Control")),
          BaseWeights_before=MIweights,
          BaseWeights_after=MIweights*sIPW)
    })

# Summary statistics in the table body
List.Table_baseline.tibble<-
  lapply(
    c("unweighted","weighted"),
    function(series){
      lapply(
        1:length(DataBaseline.dflist),
        function(N.df){
          .base<-
            VarsBaseline.df[-nrow(VarsBaseline.df),]
          suppressWarnings(
            BuildDescTable(
              data=
                bind_rows(DataBaseline.dflist[[N.df]]) %>%
                mutate(
                  BaseWeights=
                    (series=="unweighted")*BaseWeights_before+
                    (series=="weighted")*BaseWeights_after),
              exposure=c("CM_Stroke"),
              varlist=.base[.base[,c("JTDB2004","JTDB2019")[N.df]],"Characteristics"],
              type=list(Gender~"categorical"),
              LabVars=.base[.base[,c("JTDB2004","JTDB2019")[N.df]],"Characteristics"],
              weights="BaseWeights",
              digits=
                list(
                  all_continuous()~c(0,0),
                  all_categorical()~c(0,1))) %>%
              as_tibble %>%
              rename(Characteristics=1))
        })
    })

# Insert the rows for Institute ID
.count<-
  lapply(
    1:length(DataBaseline.dflist),
    function(N.df){
      sapply(
        1:N.impute,
        function(N.id){
          (xtabs(
            ~InstituteID+CM_Stroke,
            data=DataBaseline.dflist[[N.df]][[N.id]])>0) %>% 
            colSums
        }) %>%
        rowMeans
    })
List.Table_baseline_institutes.c<-
  lapply(
    1:length(.count),
    function(N.df){
      c("InstituteID",paste0("(",.count[[N.df]]," institutes",")"))
    })
List.Table_baseline.tibble<-
  Build2LvList(
    N.df=1:length(List.Table_baseline.tibble),
    N.id=1:length(List.Table_baseline_institutes.c),
    FUN2=function(N.df,N.id){
      rbind(
        List.Table_baseline.tibble[[N.df]][[N.id]],
        List.Table_baseline_institutes.c[[N.id]])
    })

List.smd<-
  lapply(
    1:length(DataBaseline.dflist),
    function(N.df){
      data.frame(
        Characteristics=
          filter(
            VarsBaseline.df,
            VarsBaseline.df[,c("JTDB2004","JTDB2019")[N.df]])[,"Characteristics"],
        smd_beforeIPW=
          sapply(
            1:N.impute,
            function(N.id){
              smd::smd(
                x=DataBaseline.dflist[[N.df]][[N.id]][,filter(VarsBaseline.df,VarsBaseline.df[,c("JTDB2004","JTDB2019")[N.df]])[,"Characteristics"]],
                g=DataBaseline.dflist[[N.df]][[N.id]][,"CM_Stroke"],
                w=DataBaseline.dflist[[N.df]][[N.id]][,"BaseWeights_before"]) %>% 
                dplyr::select(estimate) %>% 
                unlist %>% 
                as.numeric
              }) %>%
          rowMeans %>% 
          abs %>% 
          round(3) %>%
          format(nsmall=3),
        smd_afterIPW=
          sapply(
            1:N.impute,
            function(N.id){
              smd::smd(
                x=DataBaseline.dflist[[N.df]][[N.id]][,filter(VarsBaseline.df,VarsBaseline.df[,c("JTDB2004","JTDB2019")[N.df]])[,"Characteristics"]],
                g=DataBaseline.dflist[[N.df]][[N.id]][,"CM_Stroke"],
                w=DataBaseline.dflist[[N.df]][[N.id]][,"BaseWeights_after"]) %>% 
                dplyr::select(estimate) %>% 
                unlist %>% 
                as.numeric
            }) %>%
          rowMeans %>% 
          abs %>% 
          round(3) %>%
          format(nsmall=3))
    })

List.Table_baseline.hux<-
  lapply(
    1:length(List.Table_baseline.tibble),
    function(N.ph){
      #   Table label
      VarsBaseline.df[,c("Labels","Characteristics")] %>%
        # Table body
        left_join(
          List.Table_baseline.tibble[[N.ph]][[1]],
          by="Characteristics") %>%
        left_join(
          List.smd[[1]],
          by="Characteristics") %>% 
        left_join(
          List.Table_baseline.tibble[[N.ph]][[2]],
          by="Characteristics") %>%
        left_join(
          List.smd[[2]],
          by="Characteristics") %>%
        # Remove key for joining
        dplyr::select(-c("Characteristics")) %>% 
        # Build huxtable
        as_huxtable %>% 
        # Align Table row labels
        set_left_padding(
          row=2:nrow(.),
          col=1,
          value=VarsBaseline.df[["LeftPadding"]]*20) %>%
        # Build Table titles
        insert_row(
          after=0,
          c("Characteristic",
            "JTDB 2004\u20132019","","","",
            "JTDB 2019\u20132024","","","")) %>%
        set_number_format(row=1:2,col=everywhere,value=NA) %>%
        insert_row(
          after=1,
          c("",
            "History of stroke","Control","SMD","",
            "History of stroke","Control","SMD","")) %>%
        insert_row(
          after=2,
          c("",
            paste0("N = ",format(Results[[2]][N.ph*4-2,],big.mark=",")),
            "before IPW","after IPW",
            paste0("N = ",format(Results[[2]][N.ph*4-1,],big.mark=",")),
            "before IPW","after IPW")) %>%
        dplyr::slice(-4) %>%
        # Insert separation of Table
        insert_column(rep("",nrow(.)),after=5) %>% 
        # Design Table titles
        merge_cells(row=1:3,col=1) %>%
        merge_cells(row=1,col=2:5) %>%
        merge_cells(row=1,col=7:10) %>%
        merge_cells(row=2,col=4:5) %>%
        merge_cells(row=2,col=9:10) %>%
        set_align(row=everywhere,col=1,        value="left") %>%
        set_align(row=everywhere,col=2:ncol(.),value="center") %>%
        set_valign(row=1,col=1,value="middle") %>%
        set_top_border(row=1,col=everywhere,value = 0.4) %>%
        set_bottom_border(row=1,col=2:5,value=0.4) %>%
        set_bottom_border(row=1,col=7:10,value=0.4) %>%
        set_bottom_border(row=2,col=4:5,value=0.4) %>%
        set_bottom_border(row=2,col=9:10,value=0.4) %>%
        set_bottom_border(row=3,col=everywhere,value=0.4) %>%
        set_bottom_border(row=nrow(.),col=everywhere,value=0.4)
        # Add the table footnotes on Quarto
      })

Results[[3]]<-
  List.Table_baseline.hux
names(Results)[[3]]<-
  "Baseline characteristics of the participants"
save(Results,file=Results.file.out)
rm(List.Table_baseline.tibble,List.Table_baseline_institutes.c,
   List.Table_baseline.hux,VarsBaseline.df,DataBaseline.dflist,
   .count,List.smd)

# Build Table for the trauma mechanism
# Build list of variables and labels 
VarsMechanism.df<-
  data.frame(
    Labels=
      # Check the appropriateness of inserted spaces for indenting in use with
      # tbl_summary (Under construction)
      c("Motor vehicle accident","Motor vehicle occupant","Motorcyclist",
        "Cyclist","Pedestrian","Ground-level fall","Fall from height",
        "Machinery-related injury","Blast injury","Crush injury",
        "Penetrating injury","Burn","Other"),
    Characteristics=
      c("Blanc_00", # Motor vehicle accident
        "SI_MVAVehicleOccupants","SI_MVABike","SI_MVABicycle","SI_MVAPedestrian",
        "SI_Fall","SI_FreeFall","SI_Machine","SI_Explosion","SI_Crush",
        "SI_Penetrating","SI_Burn","SI_OtherTrauma"),
    LeftPadding=c(0,1,1,1,1,0,0,0,0,0,0,0,0)) %>%
  mutate(
    JTDB2004_2019=Characteristics %in% 
      c(str_subset(names(ListTIS.3[[1]][[1]]),"^SI_")))

# Data used in the table
DataMechanism.dflist=
  Build2LvList(
    N.df=1:length(ListTIS.3),
    N.id=1:N.impute,
    FUN2=function(N.df,N.id){
      ListTIS.3[[N.df]][[N.id]] %>%
        dplyr::select(
          c("CM_Stroke",
            filter(VarsMechanism.df,JTDB2004_2019)[,"Characteristics"],
            "MIweights","sIPW")) %>%
        mutate(
          CM_Stroke=factor(!(CM_Stroke=="Yes"),labels=c("History of stroke","Control")),
          BaseWeights_before=MIweights,
          BaseWeights_after=MIweights*sIPW)
    })

# Summary statistics in the table body
List.Table_Mechanism.tibble<-
  lapply(
    c("unweighted","weighted"),
    function(series){
      lapply(
        1:(length(DataMechanism.dflist)+1),
        function(N.df){
          .base<-
            VarsMechanism.df
          suppressWarnings(
            BuildDescTable(
              data=
                bind_rows(
                  DataMechanism.dflist[unlist(list(1,2,c(1,2))[N.df])]) %>%
                mutate(
                  BaseWeights=
                    (series=="unweighted")*BaseWeights_before+
                    (series=="weighted")*BaseWeights_after),
              exposure=c("CM_Stroke"),
              varlist=.base[.base[,"JTDB2004_2019"],"Characteristics"],
              LabVars=.base[.base[,"JTDB2004_2019"],"Characteristics"],
              weights="BaseWeights",
              digits=
                list(
                  all_continuous()~c(0,0),
                  all_categorical()~c(0,1))) %>%
              as_tibble %>%
              rename(Characteristics=1))
        })
    })

# Definition of formulas for unadjusted and adjusted analyses.
FormulaMechanism.list<-
  Build2LvList(
    N.df=1:length(cov.list),
    N.id=1:length(filter(VarsMechanism.df,JTDB2004_2019)[,"Characteristics"]),
    FUN2=function(N.df,N.id){
      list(
        # Formula for the unadjusted analysis.
        update(
          reformulate(
            unlist(
              cov.list[[N.df]]["cov_exp"])),
          paste0(
            "I(",
            filter(VarsMechanism.df,JTDB2004_2019)[,"Characteristics"][N.id],
            "==\"Yes\")",
            "~.")),
        # Formula for the adjusted analysis.
        update(
          reformulate(
            unlist(
              cov.list[[N.df]][c("cov_exp","cov_fixc","cov_fixn","cov_mix")])),
          paste0(
            "I(",
            filter(VarsMechanism.df,JTDB2004_2019)[,"Characteristics"][N.id],
            "==\"Yes\")",
            "~.")))
    })

cl <-
  makeCluster(N.cores.pillar, setup_strategy = "sequential")
clusterEvalQ(
  cl,
  {
    # Workers do NOT inherit the parent's BLAS/OMP caps — cap worker-side
    # so every worker stays single-threaded (THREAD-SWEEP-5f83 winner: 20x1).
    RhpcBLASctl::blas_set_num_threads(1)
    RhpcBLASctl::omp_set_num_threads(1)
    library(mice)
    library(glmmTMB)
    library(splines)
    library(broom.mixed)
  })
clusterExport(
  cl,
  varlist = c("ListTIS.3", "FormulaMechanism.list", "N.impute"))

time.start<-
  Sys.time()
Estimand.TraumaMechanism <-
  lapply(
    1:length(FormulaMechanism.list),
    function(N.df){
      parLapply(
        cl,
        1:length(FormulaMechanism.list[[N.df]]),
        function(N.var){
          # Unadjusted（lm）
          fits.lm <-
            lapply(
              1:N.impute,
              function(N.id){
                lm(
                  FormulaMechanism.list[[N.df]][[N.var]][[1]],
                  data = ListTIS.3[[N.df]][[N.id]])
              })
          # RD（gaussian GLMM）
          fits.RD <-
            lapply(
              1:N.impute,
              function(N.id){
                glmmTMB(
                  FormulaMechanism.list[[N.df]][[N.var]][[2]],
                  family  = gaussian(),
                  weights = sIPW,
                  data    = ListTIS.3[[N.df]][[N.id]],
                  control = glmmTMBControl(
                    optCtrl = list(iter.max = 1000, eval.max = 1000)))
              })
          # RR (modified Poisson GLMM)
          fits.RR <-
            lapply(
              1:N.impute,
              function(N.id){
                glmmTMB(
                  FormulaMechanism.list[[N.df]][[N.var]][[2]],
                  family  = poisson(link = "log"),
                  weights = sIPW,
                  data    = ListTIS.3[[N.df]][[N.id]],
                  control = glmmTMBControl(
                    optCtrl = list(iter.max = 1000, eval.max = 1000)))
              })
          # Extract the exposure variable name
          param.name <- names(fixef(fits.RD[[1]])$cond)[2]
          list(
            # Unadjusted
            summary(mice::pool(mice::as.mira(fits.lm)),conf.int=T),
            # RD
            summary(mice::pool(mice::as.mira(fits.RD)),conf.int=T),
            # RR（後処理でexp変換）
            summary(mice::pool(mice::as.mira(fits.RR)),conf.int=T))
        })
    })
time.elapsed<-Sys.time()-time.start
stopCluster(cl)
rm(cl)
gc()

# Build Table for the trauma severity
# Six continuous measures in one pillar: four physiological (SBP, RR,
# Temp, GCS), the TRIAGES score and the ISS. All are analysed on the
# identity scale, so both rungs are cross-era poolable through
# MetaPoolIV directly (no ExpMeta). ISS is treated exactly like the
# physiological measures; its ceiling at 75 is part of the score's
# definition and is accepted as such.
# Build list of variables and labels
VarsSeverity.df<-
  data.frame(
    Labels=
      c("Physiological status",
        "Systolic blood pressure, mmHg","Respiratory rate, /minute",
        "Body temperature, Celcius","The Glasgow coma scale",
        "TRIAGES score","The Injury Severity Score"),
    Characteristics=
      c("Blanc_00", # Physiological status
        "SBP","RR","Temp","GCS",
        "TRIAGES.score","ISS"),
    LeftPadding=c(0,1,1,1,1,0,0)) %>%
  mutate(
    JTDB2004=Characteristics %in% names(ListTIS.3[[1]][[1]]),
    JTDB2019=Characteristics %in% names(ListTIS.3[[2]][[1]]),
    # Every severity measure is carried by both eras; the single-flag
    # idiom of VarsMechanism.df is kept for the downstream filters.
    # Blanc_00 is a layout-only spacer and is FALSE by construction.
    JTDB2004_2019=JTDB2004&JTDB2019)

# Definition of formulas for unadjusted and adjusted analyses.
# The outcomes are bare continuous columns, so the left-hand side is the
# variable name itself -- no I(x=="Yes") indicator as in the mechanism
# pillar.
FormulaSeverity.list<-
  Build2LvList(
    N.df=1:length(cov.list),
    N.id=1:length(filter(VarsSeverity.df,JTDB2004_2019)[,"Characteristics"]),
    FUN2=function(N.df,N.id){
      list(
        # Formula for the unadjusted analysis.
        update(
          reformulate(
            unlist(
              cov.list[[N.df]]["cov_exp"])),
          paste0(
            filter(VarsSeverity.df,JTDB2004_2019)[,"Characteristics"][N.id],
            "~.")),
        # Formula for the adjusted analysis.
        update(
          reformulate(
            unlist(
              cov.list[[N.df]][c("cov_exp","cov_fixc","cov_fixn","cov_mix")])),
          paste0(
            filter(VarsSeverity.df,JTDB2004_2019)[,"Characteristics"][N.id],
            "~.")))
    })

cl <-
  makeCluster(N.cores.pillar, setup_strategy = "sequential")
clusterEvalQ(
  cl,
  {
    # Workers do NOT inherit the parent's BLAS/OMP caps — cap worker-side
    # so every worker stays single-threaded (THREAD-SWEEP-5f83 winner: 20x1).
    RhpcBLASctl::blas_set_num_threads(1)
    RhpcBLASctl::omp_set_num_threads(1)
    library(mice)
    library(glmmTMB)
    library(splines)
    library(broom.mixed)
  })
clusterExport(
  cl,
  varlist = c("ListTIS.3", "FormulaSeverity.list", "N.impute"))

time.start<-
  Sys.time()
Estimand.TraumaSeverity <-
  lapply(
    1:length(FormulaSeverity.list),
    function(N.df){
      parLapply(
        cl,
        1:length(FormulaSeverity.list[[N.df]]),
        function(N.var){
          # Unadjusted（lm）
          fits.lm <-
            lapply(
              1:N.impute,
              function(N.id){
                lm(
                  FormulaSeverity.list[[N.df]][[N.var]][[1]],
                  data = ListTIS.3[[N.df]][[N.id]])
              })
          # Adjusted difference（gaussian GLMM, sIPW-weighted; DRE）
          fits.DRE <-
            lapply(
              1:N.impute,
              function(N.id){
                glmmTMB(
                  FormulaSeverity.list[[N.df]][[N.var]][[2]],
                  family  = gaussian(),
                  weights = sIPW,
                  data    = ListTIS.3[[N.df]][[N.id]],
                  control = glmmTMBControl(
                    optCtrl = list(iter.max = 1000, eval.max = 1000)))
              })
          list(
            # Unadjusted
            summary(mice::pool(mice::as.mira(fits.lm)),conf.int=T),
            # Adjusted difference
            summary(mice::pool(mice::as.mira(fits.DRE)),conf.int=T))
        })
    })
time.elapsed.severity<-Sys.time()-time.start
stopCluster(cl)
rm(cl)
gc()

###############################################################################
# Region-wise AIS shift -- estimation (A-plan port)
###############################################################################
# Third pillar, built to the same shape as the mechanism and the severity
# pillars: a Vars*.df, a Formula*.list, a per-era parLapply over the outcome
# index, and a two-rung Estimand.* container.
#
# Estimand: the COMMON odds ratio of a one-category shift in the region's
# MaxAIS, i.e. a proportional-odds shift analysis. The proportional-odds
# assumption is known to be violated in the most severe category of several
# regions (a handful of stroke-arm patients carry it); that is recorded as a
# LIMITATION and is deliberately NOT a reason to change the estimand.
#
# Engine: mgcv::bam(family=ocat(R=<fixed>),discrete=TRUE). This replaces the
# legacy ordinal::clm / ordinal::clmm pair (deleted legacy AIS draft), which
# fit one model per region per imputation and save()d ~36 .RData files into
# data.loc(). Nothing here is written to disk.
#
#   rung k=1  UNADJUSTED : per era, UNWEIGHTED, exposure only.
#                          Matches the unadjusted rung of the other two
#                          pillars; it is NOT the legacy MIweights fit.
#   rung k=2  ADJUSTED (DRE) : cov.list terms + s(InstituteID,bs="re"),
#                          weights = mean-1 normalised sIPW.
#
# Both rungs are RATIO-scale, so the cross-era step is MetaPoolIV on the LOG
# scale followed by ExpMeta -- never MetaPoolIV on the odds ratio itself.
#
# WARNING -- VARIANCE. The std.error carried in the pooled summaries below is
# the MODEL SE. It ignores the fact that sIPW is estimated and that patients
# cluster within institutes, so it is recorded for diagnostics only. The
# publishable interval is the cluster bootstrap, which is not in this block.
# Do NOT build a reported CI out of these SEs.

library(mgcv)

# Category count for ocat(). R is pinned to the FULL-COHORT (era-union) level
# set of each region, not to the per-era or per-fit level set, so that the
# outcome coding -- and therefore the cutpoint index -- means the same thing in
# both eras. The level sets are DATA-DERIVED (LevelsAIS.list below): any
# canonical/vintage change can silently alter which categories exist per
# region and per era, so re-verify LevelsAIS.list and the per-region R after
# every vintage change before interpreting cutpoints. Where a category is
# empty in one era, bam estimates its cutpoint anyway and pushes it out to a
# large value; the exposure coefficient and log-likelihood are unaffected.
LevelsAIS.list<-
  lapply(
    1:9,
    function(N.var){
      sort(
        unique(
          unlist(
            lapply(
              1:length(ListTIS.3),
              function(N.df){
                lapply(
                  1:N.impute,
                  function(N.id){
                    unique(
                      ListTIS.3[[N.df]][[N.id]][[paste0("MaxAIS",N.var)]])})}))))})

# Build list of variables and labels
# This unifies the two hard-coded region label vectors the deleted legacy
# block carried: the figure one and the table one. The table vector's
# "Region N (...)" wrapper is
# dropped -- the region index is already the row order -- and its
# "Abbreviated injury scale" header survives as the Blanc_00 spacer, exactly
# as VarsSeverity.df carries "Physiological status".
VarsAIS.df<-
  data.frame(
    Labels=
      c("Abbreviated injury scale",
        "Head","Face","Neck","Chest","Abdomen",
        "Spine","Upper extremities","Lower extremities","Surface"),
    Characteristics=
      c("Blanc_00", # Abbreviated injury scale
        paste0("MaxAIS",1:9)),
    LeftPadding=c(0,rep(1,9))) %>%
  mutate(
    JTDB2004=Characteristics %in% names(ListTIS.3[[1]][[1]]),
    JTDB2019=Characteristics %in% names(ListTIS.3[[2]][[1]]),
    # Every region is carried by both eras; the single-flag idiom of
    # VarsMechanism.df is kept for the downstream filters. Blanc_00 is a
    # layout-only spacer and is FALSE by construction.
    JTDB2004_2019=JTDB2004&JTDB2019,
    # ocat category count, pinned to the era-union level set (see above).
    AIS.levels=
      c(NA,sapply(LevelsAIS.list,function(x){paste(x,collapse=",")})),
    AIS.R=
      c(NA,sapply(LevelsAIS.list,length)))

# "(1|InstituteID)" is lme4/glmmTMB syntax. bam has no bar notation: a random
# intercept is a smooth with the "re" basis. The cov_mix entry must therefore
# be TRANSLATED, not pasted into the formula as the other two pillars do.
#   "(1|InstituteID)"  ->  "s(InstituteID,bs=\"re\")"
# The grouping factor must already be a factor; InstituteID is.
TranslateMixToRE<-
  function(x){
    sub("^\\(1\\|([A-Za-z0-9._]+)\\)$",'s(\\1,bs="re")',x)}

# ocat() requires the response to be an integer in 1..R, so the region's AIS
# column is recoded against the era-union level set rather than being used
# raw. The recode is a data step, not a formula step -- hence the constant
# left-hand side AISoutcome below. Identical code serves both eras and both
# rungs; the only thing that varies is which MaxAIS column is read.
# AISweights is sIPW normalised to mean 1 (see report.md, PART 0.2).
PrepAISData<-
  function(N.df,N.id,N.var){
    .var<-filter(VarsAIS.df,JTDB2004_2019)[,"Characteristics"][N.var]
    .data<-ListTIS.3[[N.df]][[N.id]]
    .data$AISoutcome<-
      as.integer(factor(.data[[.var]],levels=LevelsAIS.list[[N.var]]))
    .data$AISweights<-
      .data$sIPW/mean(.data$sIPW)
    .data}

# Definition of formulas for unadjusted and adjusted analyses.
# The outcome is the recoded AISoutcome column, so unlike the mechanism and
# severity pillars the left-hand side does NOT vary with N.var -- the region
# enters through PrepAISData() and through ocat(R=). The per-region list is
# kept anyway so that the indexing matches the other two pillars exactly.
FormulaAIS.list<-
  Build2LvList(
    N.df=1:length(cov.list),
    N.id=1:length(filter(VarsAIS.df,JTDB2004_2019)[,"Characteristics"]),
    FUN2=function(N.df,N.id){
      list(
        # Formula for the unadjusted analysis.
        update(
          reformulate(
            unlist(
              cov.list[[N.df]]["cov_exp"])),
          AISoutcome~.),
        # Formula for the adjusted analysis. cov_mix is translated, not pasted.
        update(
          reformulate(
            c(unlist(
                cov.list[[N.df]][c("cov_exp","cov_fixc","cov_fixn")]),
              TranslateMixToRE(
                unlist(cov.list[[N.df]]["cov_mix"])))),
          AISoutcome~.))
    })

cl <-
  makeCluster(N.cores.pillar, setup_strategy = "sequential")
clusterEvalQ(
  cl,
  {
    # Workers do NOT inherit the parent's BLAS/OMP caps — cap worker-side
    # so every worker stays single-threaded (THREAD-SWEEP-5f83 winner: 20x1).
    RhpcBLASctl::blas_set_num_threads(1)
    RhpcBLASctl::omp_set_num_threads(1)
    library(mice)
    library(mgcv)
    library(splines)
    library(dplyr)
  })
clusterExport(
  cl,
  varlist = c("ListTIS.3", "FormulaAIS.list", "N.impute",
              "VarsAIS.df", "LevelsAIS.list", "PrepAISData"))

time.start<-
  Sys.time()
List.TraumaAIS <-
  lapply(
    1:length(FormulaAIS.list),
    function(N.df){
      parLapply(
        cl,
        1:length(FormulaAIS.list[[N.df]]),
        function(N.var){
          .R<-filter(VarsAIS.df,JTDB2004_2019)[,"AIS.R"][N.var]
          # Unadjusted（ocat bam, unweighted, exposure only）
          # discrete=TRUE is passed for uniformity with the adjusted rung;
          # this model carries no smooth, so mgcv ignores it and warns.
          fits.U <-
            lapply(
              1:N.impute,
              function(N.id){
                bam(
                  FormulaAIS.list[[N.df]][[N.var]][[1]],
                  family   = ocat(R = .R),
                  data     = PrepAISData(N.df, N.id, N.var),
                  discrete = TRUE)
              })
          # Adjusted common OR（ocat bam, sIPW-weighted; DRE）
          fits.DRE <-
            lapply(
              1:N.impute,
              function(N.id){
                bam(
                  FormulaAIS.list[[N.df]][[N.var]][[2]],
                  family   = ocat(R = .R),
                  weights  = AISweights,
                  data     = PrepAISData(N.df, N.id, N.var),
                  discrete = TRUE)
              })
          # Convergence and the institute variance component are properties of
          # the fit objects, which are dropped once pooled; harvest them here.
          .diag<-
            do.call(
              rbind,
              lapply(
                1:N.impute,
                function(N.id){
                  data.frame(
                    N.df=N.df,N.var=N.var,N.id=N.id,
                    U.converged   =fits.U[[N.id]]$converged,
                    DRE.converged =fits.DRE[[N.id]]$converged,
                    DRE.gradient  =max(abs(fits.DRE[[N.id]]$outer.info$grad)),
                    DRE.sp        =as.numeric(fits.DRE[[N.id]]$sp[1]),
                    # gam.vcomp() returns a LIST of class "gam.vcomp"; the
                    # component matrix is $vc, so it must be indexed as
                    # $vc[,"std.dev"] and not positionally.
                    DRE.institute.sd=
                      as.numeric(
                        gam.vcomp(
                          fits.DRE[[N.id]],rescale=FALSE)$vc[1,"std.dev"]),
                    stringsAsFactors=FALSE)}))
          list(
            Estimand=
              list(
                # Unadjusted common OR (log scale)
                summary(mice::pool(mice::as.mira(fits.U)),conf.int=T),
                # Adjusted (DRE) common OR (log scale)
                summary(mice::pool(mice::as.mira(fits.DRE)),conf.int=T)),
            Diagnostics=.diag)
        })
    })
time.elapsed.AIS<-Sys.time()-time.start
stopCluster(cl)
rm(cl)
gc()

# Split the worker payload into the 2 x 9 x 2 estimand container and a flat
# diagnostics frame, so that Estimand.TraumaAIS has exactly the same shape as
# Estimand.TraumaMechanism / Estimand.TraumaSeverity.
Estimand.TraumaAIS<-
  lapply(
    List.TraumaAIS,
    function(.era){lapply(.era,function(.region){.region$Estimand})})
Diagnostics.TraumaAIS<-
  do.call(
    rbind,
    lapply(
      List.TraumaAIS,
      function(.era){
        do.call(rbind,lapply(.era,function(.region){.region$Diagnostics}))}))
rm(List.TraumaAIS)

# Cross-era pooling. Both rungs are odds ratios, so the pooling is done on the
# LOG scale by MetaPoolIV and only then exponentiated by ExpMeta. The exposure
# row is picked BY NAME with PickTermRow(); bam labels it "CM_StrokeYes",
# the same label glmmTMB produces.
#
# PROVISIONAL -- the se/ci.lo/ci.hi/ratio.lo/ratio.hi columns below inherit
# the MODEL SEs flagged at the top of this block and are diagnostics only.
# They are NOT wired into Results[[6]]; the cluster bootstrap replaces them.
Meta.TraumaAIS<-
  lapply(
    1:2,
    function(k){
      do.call(
        rbind,
        lapply(
          1:length(filter(VarsAIS.df,JTDB2004_2019)[,"Characteristics"]),
          function(N.var){
            .rows<-
              do.call(
                rbind,
                lapply(
                  1:length(Estimand.TraumaAIS),
                  function(N.df){
                    PickTermRow(
                      Estimand.TraumaAIS[[N.df]][[N.var]][[k]],
                      term="CM_StrokeYes")}))
            data.frame(
              Region=filter(VarsAIS.df,JTDB2004_2019)[,"Labels"][N.var],
              ExpMeta(MetaPoolIV(est=.rows$estimate,se=.rows$std.error)),
              stringsAsFactors=FALSE)}))})
names(Meta.TraumaAIS)<-c("Unadjusted","Adjusted")

###############################################################################
# Region-wise distribution of AIS -- figures (A-plan port)
###############################################################################
# Sits immediately after the AIS ESTIMATION block above. The legacy draft of
# both -- figures and estimation -- has been deleted.
#
# The visual style is reproduced verbatim from the legacy figure block
# (theme_gray, geom_bar(stat="identity",position="fill"),
# scale_fill_brewer("Blues"), scale_y_reverse, coord_flip, ggtitle, and the
# same ggsave device arguments). Only the DATA changes:
#   1. weights  IPW*MIweights -> sIPW
#   2. source   ListTIS.2 (flat, bind_rows over eras) -> ListTIS.3[[df]][[id]]
#   3. MI pooled by stacking the m imputations at row weight 1/m, so a
#      position="fill" bar shows the across-imputation mean proportion
#   4. two panels per file (unweighted / sIPW-weighted) instead of two files
# Bars only -- the legacy block draws no cOR, so neither does this one.

library(ggplot2)
library(RColorBrewer)

# GUARD (TIS-FIG-AISDIST-20261009-H). The whole per-region EPS figure block
# runs on the PRIMARY weights only. A weight-truncation sensitivity run writes
# its estimates to their own SensTrunc files, but these figures are written by
# filename into figures/, so without this guard a sensitivity run silently
# replaces the primary figures with truncated-weight ones -- which is exactly
# what happened on 2026-10-07.
if(!IPW.truncate.active){

  # Local output directory. NOT data.loc(): the Dropbox copies of the legacy
  # figures are all 0-byte placeholders. *.eps is already git-ignored.
  FigAIS.loc<-
    "figures/"
  if(!dir.exists(FigAIS.loc)){
    dir.create(FigAIS.loc,recursive=TRUE)}

  LabelsAIS.region<-
    c("Head","Face","Neck","Chest","Abdomen",
      "Spine","Upper extremities","Lower extremities","Surface")
  LabelsAIS.era<-
    c("JTDB 2004-2019","JTDB 2019-2024")

  # One region x one era -> the stacked per-imputation rows carrying both the
  # MI-pooling weight (1/m) and the sIPW weight (sIPW/m).
  StackAISRows<-
    function(N.df,N.region){
      do.call(
        rbind,
        lapply(
          1:N.impute,
          function(N.id){
            data.frame(
              CM_Stroke=ListTIS.3[[N.df]][[N.id]]$CM_Stroke,
              AIS      =ListTIS.3[[N.df]][[N.id]][[paste0("MaxAIS",N.region)]],
              BarWeights.0=1/N.impute,
              BarWeights.1=ListTIS.3[[N.df]][[N.id]]$sIPW/N.impute)}))}

  # Sum the two weight columns within CM_Stroke x AIS, i.e. the legacy
  # summarize(BarWeights.0=,BarWeights.1=) step done on the new weights.
  SummariseAISBars<-
    function(.rows){
      aggregate(
        cbind(BarWeights.0,BarWeights.1)~CM_Stroke+AIS,
        data=.rows,
        FUN=sum)}

  # Legacy plot call chain, with the two weightings stacked into two panels.
  BuildAISBarplot<-
    function(.bars,.title){
      .long<-
        rbind(
          data.frame(.bars[,c("CM_Stroke","AIS")],
                     BarWeights=.bars$BarWeights.0,
                     Panel="Overall population"),
          data.frame(.bars[,c("CM_Stroke","AIS")],
                     BarWeights=.bars$BarWeights.1,
                     Panel="Weighted population"))
      .long$Panel<-
        factor(.long$Panel,levels=c("Overall population","Weighted population"))
      ggplot(
        .long,
        aes(x=CM_Stroke,y=BarWeights,fill=as.factor(AIS)))+
        theme_gray()+
        geom_bar(stat = "identity", position = "fill")+
        scale_fill_brewer(palette="Blues")+
        scale_y_reverse()+
        coord_flip()+
        facet_wrap(~Panel,ncol=1)+
        ggtitle(.title)}

  # Device arguments are the legacy ones; height is doubled (2.4 -> 4.8) so that
  # each of the two panels keeps the legacy 6 x 2.4 in panel size.
  SaveAISBarplot<-
    function(.plot,.filename){
      ggsave(
        path=FigAIS.loc,
        filename=.filename,
        plot=.plot,
        device="eps",
        width=6,
        height=4.8,
        unit="in",
        dpi=600)}

  # (a) MAIN -- eras combined, one file per region.
  ListAISBars.main<-
    lapply(
      1:9,
      function(N.region){
        SummariseAISBars(
          do.call(
            rbind,
            lapply(
              1:length(ListTIS.3),
              function(N.df){StackAISRows(N.df,N.region)})))})
  for(N.region in 1:9){
    SaveAISBarplot(
      BuildAISBarplot(
        ListAISBars.main[[N.region]],
        LabelsAIS.region[N.region]),
      paste0("Figure003.AIS",N.region,".Dist.Main.eps"))}

  # (b) SUPPLEMENT -- eras separate, one file per region per era.
  ListAISBars.supp<-
    Build2LvList(
      N.df=1:length(ListTIS.3),
      N.id=1:9,
      FUN2=function(N.df,N.id){
        SummariseAISBars(StackAISRows(N.df,N.id))})
  for(N.df in 1:length(ListTIS.3)){
    for(N.region in 1:9){
      SaveAISBarplot(
        BuildAISBarplot(
          ListAISBars.supp[[N.df]][[N.region]],
          paste0(LabelsAIS.region[N.region]," (",LabelsAIS.era[N.df],")")),
        paste0("Figure003.AIS",N.region,".Dist.Supp.Era",N.df,".eps"))}}
}

###############################################################################
# In-hospital outcomes -- estimation (A-plan port)                    # >>> OUTCOME PILLAR >>>
###############################################################################
# Fourth pillar, built to the same shape as the mechanism, severity and AIS
# pillars: a Vars*.df, a Formula*.list, a per-era parLapply over the outcome
# index, and an Estimand.* container plus a Meta.* cross-era product.
#
# Nine outcomes (the legacy Table 4 set, unchanged), three rungs:
#   k=1  UNADJUSTED : per-era lm, UNWEIGHTED, exposure only. For the binary
#                     rows this is a linear-probability model, so the
#                     exposure coefficient IS the crude difference in
#                     proportions and the intercept the control-arm mean.
#   k=2  DRE RD     : glmmTMB(gaussian), weights=sIPW, full cov.list
#                     (ns(Age) spline + era-specific fixed covariates +
#                     OnsetYear2ybin fixed + (1|InstituteID)).
#   k=3  DRE RR     : modified Poisson, glmmTMB(family=poisson(link="log")),
#                     weights=sIPW, same covariates. Replaces the legacy
#                     lme4::glmer with MASS::negative.binomial(theta=2);
#                     the fixed theta is dropped.
# The two hospital-free-day counts do not support a risk ratio; their k=3
# slot is an NA stub inserted at CONSTRUCTION time (see NAPooledStub below)
# -- the model is never fitted, matching the legacy draft's skip of indices
# 3-4. The container stays rectangular: 2 eras x 9 outcomes x 3 rungs.
#
# The legacy draft of this pillar (respvars/covs.fix1/formula.char/lme4)
# remains further down in this file ("# Table 4 / Outcome assessment") and
# is left untouched for a separate cleanup commit. It is not executable on
# this HEAD (undefined formula.char, flat ListTIS.2 indexing, CM_HIV etc.).
#
# WARNING -- VARIANCE. As in the other three pillars, the std.error carried
# in the pooled summaries below is the MODEL SE: it ignores that sIPW is
# estimated and that patients cluster within institutes, so it is recorded
# for diagnostics only. The publishable interval is the cluster bootstrap.
# Do NOT build a reported CI out of these SEs.

# Build list of variables and labels.
# Characteristics holds BARE column names so the per-era availability test
# against names() works; the model left-hand side lives in Response --
# binary factors enter as I(x=="Died"/"Yes") indicators (the mechanism
# idiom), the two day counts as bare columns (the severity idiom). The
# legacy label typo "hospital free fays" is fixed here.
VarsOutcome.df<-
  data.frame(
    Labels=
      c("Hospital mortality","ER mortality",
        "28-day hospital free days","90-day hospital free days",
        "Any blood transfusion","Any surgery",
        "Cranial surgery","Orthopedic surgery","Other surgery"),
    Characteristics=
      c("HospitalMortality","ERMortality",
        "HospitalFreeDays28","HospitalFreeDays90",
        "BloodTransfusion","OP_AnySurgery",
        "OP_AnyCranialSurgery","OP_AnyOrthopedicSurgery",
        "OP_AnyOtherSurgery"),
    Response=
      c("I(HospitalMortality==\"Died\")","I(ERMortality==\"Died\")",
        "HospitalFreeDays28","HospitalFreeDays90",
        "I(BloodTransfusion==\"Yes\")","I(OP_AnySurgery==\"Yes\")",
        "I(OP_AnyCranialSurgery==\"Yes\")",
        "I(OP_AnyOrthopedicSurgery==\"Yes\")",
        "I(OP_AnyOtherSurgery==\"Yes\")"),
    # The legacy table carries nine flat rows with no group header, so there
    # is no Blanc_* spacer and no indent in this pillar.
    LeftPadding=rep(0,9)) %>%
  mutate(
    JTDB2004=Characteristics %in% names(ListTIS.3[[1]][[1]]),
    JTDB2019=Characteristics %in% names(ListTIS.3[[2]][[1]]),
    JTDB2004_2019=JTDB2004&JTDB2019,
    # k=3 is fitted only where a risk ratio is the estimand: the seven
    # binary outcomes. The bounded day counts get the NA stub instead.
    RRsupported=
      !Characteristics %in% c("HospitalFreeDays28","HospitalFreeDays90"))

# Definition of formulas for the three rungs. A 3-element list so that
# FormulaOutcome.list[[N.df]][[N.var]][[k]] is the formula of rung k; the
# k=2 and k=3 rungs share the same right-hand side, so [[3]] duplicates
# [[2]] (kept anyway to keep the k index aligned; for the two day counts
# [[3]] exists but is never consulted -- RRsupported gates the fit).
FormulaOutcome.list<-
  Build2LvList(
    N.df=1:length(cov.list),
    N.id=1:length(filter(VarsOutcome.df,JTDB2004_2019)[,"Response"]),
    FUN2=function(N.df,N.id){
      .adj<-
        update(
          reformulate(
            unlist(
              cov.list[[N.df]][c("cov_exp","cov_fixc","cov_fixn","cov_mix")])),
          paste0(
            filter(VarsOutcome.df,JTDB2004_2019)[,"Response"][N.id],
            "~."))
      list(
        # Formula for the unadjusted analysis.
        update(
          reformulate(
            unlist(
              cov.list[[N.df]]["cov_exp"])),
          paste0(
            filter(VarsOutcome.df,JTDB2004_2019)[,"Response"][N.id],
            "~.")),
        # Formula for the adjusted RD (k=2).
        .adj,
        # Formula for the adjusted RR (k=3) -- same terms.
        .adj)
    })

# NA stub for the k=3 slot of the two day-count outcomes: a one-row
# data.frame shaped like the EXPOSURE ROW of a pooled summary
# (term="CM_StrokeYes", every numeric column NA, conf.int columns present).
# Chosen over NULL because (a) PickTermRow() runs on it unchanged and
# returns an all-NA row, so generic downstream/table code needs no
# is.null() branch and renders "NA [NA, NA]" exactly as the legacy table
# did; (b) NULL elements in nested lists are fragile -- `x[[k]]<-NULL`
# deletes the slot and breaks the rectangular 2 x 9 x 3 shape. Downstream
# code tests the slot with VarsOutcome.df$RRsupported (canonical) or,
# equivalently, is.na(<slot>$estimate[1]).
NAPooledStub<-
  function(term="CM_StrokeYes"){
    .df<-
      data.frame(
        term=term,
        estimate=NA_real_,std.error=NA_real_,
        statistic=NA_real_,df=NA_real_,p.value=NA_real_,
        stringsAsFactors=FALSE)
    .df[["2.5 %"]]<-NA_real_
    .df[["97.5 %"]]<-NA_real_
    .df}

cl <-
  makeCluster(N.cores.pillar, setup_strategy = "sequential")
clusterEvalQ(
  cl,
  {
    # Workers do NOT inherit the parent's BLAS/OMP caps — cap worker-side
    # so every worker stays single-threaded (THREAD-SWEEP-5f83 winner: 20x1).
    RhpcBLASctl::blas_set_num_threads(1)
    RhpcBLASctl::omp_set_num_threads(1)
    library(mice)
    library(glmmTMB)
    library(splines)
    library(broom.mixed)
  })
clusterExport(
  cl,
  varlist = c("ListTIS.3", "FormulaOutcome.list", "N.impute",
              "VarsOutcome.df", "NAPooledStub"))

time.start<-
  Sys.time()
List.TraumaOutcome <-
  lapply(
    1:length(FormulaOutcome.list),
    function(N.df){
      parLapply(
        cl,
        1:length(FormulaOutcome.list[[N.df]]),
        function(N.var){
          .RR<-
            VarsOutcome.df[VarsOutcome.df$JTDB2004_2019,"RRsupported"][N.var]
          # Warnings raised inside parLapply workers are lost unless caught
          # here; collect them per outcome for the diagnostics payload.
          .warn<-character(0)
          .collect<-
            function(expr){
              withCallingHandlers(
                expr,
                warning=function(w){
                  .warn<<-c(.warn,conditionMessage(w))
                  invokeRestart("muffleWarning")})}
          # Unadjusted（lm）
          fits.lm <-
            lapply(
              1:N.impute,
              function(N.id){
                .collect(
                  lm(
                    FormulaOutcome.list[[N.df]][[N.var]][[1]],
                    data = ListTIS.3[[N.df]][[N.id]]))
              })
          # RD（gaussian GLMM; DRE）
          fits.RD <-
            lapply(
              1:N.impute,
              function(N.id){
                .collect(
                  glmmTMB(
                    FormulaOutcome.list[[N.df]][[N.var]][[2]],
                    family  = gaussian(),
                    weights = sIPW,
                    data    = ListTIS.3[[N.df]][[N.id]],
                    control = glmmTMBControl(
                      optCtrl = list(iter.max = 1000, eval.max = 1000))))
              })
          # RR (modified Poisson GLMM; DRE) -- binary outcomes only
          fits.RR <-
            if(.RR){
              lapply(
                1:N.impute,
                function(N.id){
                  .collect(
                    glmmTMB(
                      FormulaOutcome.list[[N.df]][[N.var]][[3]],
                      family  = poisson(link = "log"),
                      weights = sIPW,
                      data    = ListTIS.3[[N.df]][[N.id]],
                      control = glmmTMBControl(
                        optCtrl = list(iter.max = 1000, eval.max = 1000))))
                })
            }else{NULL}
          # Convergence is a property of the fit objects, which are dropped
          # once pooled; harvest it here (AIS-pillar idiom).
          .diag<-
            do.call(
              rbind,
              lapply(
                1:N.impute,
                function(N.id){
                  data.frame(
                    N.df=N.df,N.var=N.var,N.id=N.id,
                    RD.convcode=fits.RD[[N.id]]$fit$convergence,
                    RD.pdHess  =isTRUE(fits.RD[[N.id]]$sdr$pdHess),
                    RR.convcode=
                      if(.RR){fits.RR[[N.id]]$fit$convergence}else{NA_integer_},
                    RR.pdHess  =
                      if(.RR){isTRUE(fits.RR[[N.id]]$sdr$pdHess)}else{NA},
                    stringsAsFactors=FALSE)}))
          list(
            Estimand=
              list(
                # Unadjusted
                summary(mice::pool(mice::as.mira(fits.lm)),conf.int=T),
                # RD
                summary(mice::pool(mice::as.mira(fits.RD)),conf.int=T),
                # RR（後処理でexp変換）; NA stub for the day counts
                if(.RR){
                  summary(mice::pool(mice::as.mira(fits.RR)),conf.int=T)
                }else{NAPooledStub()}),
            Diagnostics=.diag,
            Warnings=.warn)
        })
    })
time.elapsed.outcome<-Sys.time()-time.start
stopCluster(cl)
rm(cl)
gc()

# Split the worker payload into the 2 x 9 x 3 estimand container, a flat
# diagnostics frame and a per-outcome warning list, so Estimand.TraumaOutcome
# has exactly the same shape as the other three pillars' containers.
Estimand.TraumaOutcome<-
  lapply(
    List.TraumaOutcome,
    function(.era){lapply(.era,function(.o){.o$Estimand})})
Diagnostics.TraumaOutcome<-
  do.call(
    rbind,
    lapply(
      List.TraumaOutcome,
      function(.era){
        do.call(rbind,lapply(.era,function(.o){.o$Diagnostics}))}))
Warnings.TraumaOutcome<-
  lapply(
    List.TraumaOutcome,
    function(.era){lapply(.era,function(.o){.o$Warnings})})
rm(List.TraumaOutcome)

# Cross-era pooling. k=1 and k=2 are DIFFERENCES (identity scale), so
# MetaPoolIV pools them directly; k=3 is a RATIO, so MetaPoolIV pools on the
# LOG scale and ExpMeta exponentiates -- the AIS-pillar idiom. The exposure
# row is picked BY NAME with PickTermRow(); lm and glmmTMB both label it
# "CM_StrokeYes". The two day-count k=3 cells are SKIPPED (never sent to
# MetaPoolIV) and carried as all-NA rows so the table stays rectangular.
#
# PROVISIONAL -- the se/ci.lo/ci.hi/ratio.lo/ratio.hi columns below inherit
# the MODEL SEs flagged at the top of this block and are diagnostics only.
# They are NOT wired into Results[[7]]; the cluster bootstrap replaces them.
NAMetaStub<-
  function(exp.scale=FALSE){
    .df<-
      data.frame(
        k=NA_integer_,k.dropped=NA_integer_,method=NA_character_,
        estimate=NA_real_,se=NA_real_,ci.lo=NA_real_,ci.hi=NA_real_,
        z=NA_real_,p.value=NA_real_,
        Q=NA_real_,Q.df=NA_integer_,Q.p=NA_real_,
        I2=NA_real_,H2=NA_real_,tau2=NA_real_,
        stringsAsFactors=FALSE)
    if(exp.scale){
      .df$ratio<-NA_real_;.df$ratio.lo<-NA_real_;.df$ratio.hi<-NA_real_}
    .df}
Meta.TraumaOutcome<-
  lapply(
    1:3,
    function(k){
      do.call(
        rbind,
        lapply(
          1:length(filter(VarsOutcome.df,JTDB2004_2019)[,"Characteristics"]),
          function(N.var){
            .lab<-filter(VarsOutcome.df,JTDB2004_2019)[,"Labels"][N.var]
            .RR <-filter(VarsOutcome.df,JTDB2004_2019)[,"RRsupported"][N.var]
            if(k==3&&!.RR){
              return(
                data.frame(
                  Outcome=.lab,NAMetaStub(exp.scale=TRUE),
                  stringsAsFactors=FALSE))}
            .rows<-
              do.call(
                rbind,
                lapply(
                  1:length(Estimand.TraumaOutcome),
                  function(N.df){
                    PickTermRow(
                      Estimand.TraumaOutcome[[N.df]][[N.var]][[k]],
                      term="CM_StrokeYes")}))
            .meta<-MetaPoolIV(est=.rows$estimate,se=.rows$std.error)
            if(k==3){.meta<-ExpMeta(.meta)}
            data.frame(
              Outcome=.lab,.meta,
              stringsAsFactors=FALSE)}))})
names(Meta.TraumaOutcome)<-c("Unadjusted","AdjustedRD","AdjustedRR")
# <<< OUTCOME PILLAR <<<
