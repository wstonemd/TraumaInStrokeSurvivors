# BuildProofCounts.R (TraumaInStroke)
# EDIT-TOKEN: TIS-MS-PROOF1-20261209-B (PendingEdits_20261209.md, item J0)
# EDIT-TOKEN: TIS-MS-PROOF2-20261209-A (PendingEdits_20261209b.md, item M1):
#   ISS9Registered added; the output file is now ProofCounts20261209b.RData
#   (the file of the first run is kept, not overwritten).
#
# Post-processing ONLY (counts; no model is fitted). Small numbers the
# proofreading edits of 2026-12-09 need and the stored result files do not
# hold, computed from the MI checkpoint named by Analysis.R's first top-level
# load() and from the stored exploratory E4 descriptives:
#
#   AntithrombByExposure  J0-a. Patients with the antithrombotic item recorded
#                   (CM_AntiCoag in the JTDB2004 dataset, CM_AntiThromb in the
#                   JTDB2019 dataset), by exposure, before imputation: the
#                   naive slice ListTIS.3[[df]][[m+1]] (observed Age > 15),
#                   observed exposure.
#   FemurProximal   J0-b. Among patients with a femur injury (E4 femur_any),
#                   the share whose injury was of the proximal femur
#                   (LECategory proximal femur codes), by exposure group and
#                   dataset and combined. From ExplE4$descriptive (study
#                   population, unweighted counts averaged over the imputed
#                   datasets) -- the counts behind Table S15; nothing is
#                   recomputed from the AIS codes.
#   AIS3Registered  J0-c. Registered records (all records of each dataset,
#                   ListTIS.1) with a registered maximum AIS score of 3 or
#                   higher in at least one body region. Records without any
#                   maximum AIS score are in the denominator and count as not
#                   having such an injury (their number is kept).
#   ISS9Registered  M1. Registered records (ListTIS.1) with an Injury Severity
#                   Score of 9 or higher, among the records with a recorded
#                   ISS (records without an ISS are NOT in the denominator;
#                   their number is kept), per dataset and combined.
#   StudyHospitals  J0-d. Hospitals contributing at least one patient to the
#                   study population (Age > 15 after imputation), per dataset,
#                   overall and by exposure group, in every imputed dataset.
#                   Results[[1]][[df]][2,3] counts the hospitals BEFORE the
#                   age criterion (ListTIS.2), so it equals the registered
#                   count; this is the count of the study population.
#   CovariateCounts J0-e. Number of comorbidity covariates in the propensity
#                   score and outcome models (cov.list of Analysis.R), per
#                   dataset; asserted to be 24 and 17, and the medication
#                   items asserted to be in the data (imputation model) but
#                   not among the covariates.
#
# Output: data.loc()ProofCounts20261209b.RData, named in ResultsConfig.R as key
# "proofnum". An existing file is never overwritten.
#
# Run from the project root, single-threaded:
#   OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript BuildProofCounts.R

source("ClusterBootstrap.R")   # defines only: ExtractAnalysisState(), data.loc()
source("ResultsConfig.R")

Out.file<-paste0(data.loc(),"ProofCounts20261209b.RData")
if(file.exists(Out.file)){stop("refusing to overwrite ",Out.file)}

message("extracting MI state ...")
ExtractAnalysisState(c("ListTIS.2","ListTIS.3",".years",".years.observed",
                       ".years.labels","VarsBaseline.df","cov.list"))
rm(list=intersect(c("ListTIS.0","ListTIS.2"),ls())); invisible(gc())
stopifnot(length(ListTIS.3)==2, all(lengths(ListTIS.3)==N.impute+1),
          length(ListTIS.1)==2)
ERA<-c("1","2")

# ---- J0-a: antithrombotic items by exposure (naive slice) ----------------
MED.ITEM<-c("CM_AntiCoag","CM_AntiThromb")
AntithrombByExposure<-
  do.call(rbind,lapply(1:2,function(.df){
    .d<-ListTIS.3[[.df]][[N.impute+1]]
    .k<-!is.na(.d$CM_Stroke)&!is.na(.d[[MED.ITEM[.df]]])
    stopifnot(all(.k))            # blank items are "No" by the registry convention
    do.call(rbind,lapply(c(stroke="Yes",control="No"),function(.g){
      .x<-.d[[MED.ITEM[.df]]][.d$CM_Stroke==.g]
      data.frame(era=ERA[.df],item=MED.ITEM[.df],n=length(.x),n.yes=sum(.x=="Yes"))}))}))
AntithrombByExposure$group<-rep(c("stroke","control"),2)
AntithrombByExposure$pct<-100*AntithrombByExposure$n.yes/AntithrombByExposure$n
rownames(AntithrombByExposure)<-NULL
print(AntithrombByExposure)

# ---- J0-b: proximal share of femur injuries (stored E4 descriptives) -----
.e4<-get("ExplE4",envir=LoadResultFile("pe.E4"))
stopifnot(identical(.e4$population,"all"),.e4$N.impute==N.impute)
.fd<-.e4$descriptive[.e4$descriptive$cat %in% c("femur_any","proximal_femur"),
                     c("era","CM_Stroke","cat","n.unweighted")]
.fw<-reshape(.fd,idvar=c("era","CM_Stroke"),timevar="cat",direction="wide")
stopifnot(nrow(.fw)==4)
.fw<-data.frame(era=as.character(.fw$era),
                group=ifelse(.fw$CM_Stroke=="Yes","stroke","control"),
                n.femur=.fw$n.unweighted.femur_any,
                n.proximal=.fw$n.unweighted.proximal_femur)
.sum<-function(.d,.era,.group){
  data.frame(era=.era,group=.group,n.femur=sum(.d$n.femur),n.proximal=sum(.d$n.proximal))}
FemurProximal<-
  rbind(.fw,
        do.call(rbind,lapply(ERA,function(.e) .sum(.fw[.fw$era==.e,],.e,"all"))),
        do.call(rbind,lapply(c("stroke","control"),function(.g){
          .sum(.fw[.fw$group==.g,],"pooled",.g)})),
        .sum(.fw,"pooled","all"))
FemurProximal$pct<-100*FemurProximal$n.proximal/FemurProximal$n.femur
rownames(FemurProximal)<-NULL
print(FemurProximal)

# ---- J0-c: registered records with a maximum AIS score >= 3 --------------
AIS3Registered<-
  do.call(rbind,lapply(1:2,function(.df){
    .m<-sapply(ListTIS.1[[.df]][,paste0("MaxAIS",1:9)],
               function(.x) as.integer(as.character(.x)))
    data.frame(era=ERA[.df],n=nrow(.m),
               n.ais3=sum(rowSums(.m>=3,na.rm=TRUE)>0),
               n.noscore=sum(rowSums(!is.na(.m))==0))}))
AIS3Registered<-
  rbind(AIS3Registered,
        data.frame(era="pooled",n=sum(AIS3Registered$n),
                   n.ais3=sum(AIS3Registered$n.ais3),
                   n.noscore=sum(AIS3Registered$n.noscore)))
AIS3Registered$pct<-100*AIS3Registered$n.ais3/AIS3Registered$n
LoadResults("results")
stopifnot(AIS3Registered$n[1]==Results[[1]][[1]][1,2],
          AIS3Registered$n[2]==Results[[1]][[2]][1,2])
print(AIS3Registered)

# ---- M1: registered records with an ISS >= 9, among those with an ISS -----
ISS9Registered<-
  do.call(rbind,lapply(1:2,function(.df){
    .x<-ListTIS.1[[.df]]$ISS
    stopifnot(is.numeric(.x))
    data.frame(era=ERA[.df],n=length(.x),n.iss=sum(!is.na(.x)),
               n.iss9=sum(.x>=9,na.rm=TRUE))}))
ISS9Registered<-
  rbind(ISS9Registered,
        data.frame(era="pooled",n=sum(ISS9Registered$n),
                   n.iss=sum(ISS9Registered$n.iss),
                   n.iss9=sum(ISS9Registered$n.iss9)))
ISS9Registered$pct<-100*ISS9Registered$n.iss9/ISS9Registered$n.iss
stopifnot(ISS9Registered$n[1:2]==AIS3Registered$n[1:2])
print(ISS9Registered)

# ---- J0-d: hospitals of the study population -----------------------------
.nu<-function(.x) length(unique(as.character(.x)))
StudyHospitals<-
  do.call(rbind,lapply(1:2,function(.df){
    .h<-sapply(seq_len(N.impute),function(.i){
      .d<-ListTIS.3[[.df]][[.i]]
      c(all=.nu(.d$InstituteID),
        stroke=.nu(.d$InstituteID[.d$CM_Stroke=="Yes"]),
        control=.nu(.d$InstituteID[.d$CM_Stroke=="No"]))})
    # the same in every imputed dataset, so the count is an integer
    stopifnot(all(apply(.h,1,function(.r) length(unique(.r))==1)))
    data.frame(era=ERA[.df],n.all=.h["all",1],n.stroke=.h["stroke",1],
               n.control=.h["control",1],
               n.registered=.nu(ListTIS.1[[.df]]$InstituteID),
               results1.row2=Results[[1]][[.df]][2,3])}))
rownames(StudyHospitals)<-NULL
print(StudyHospitals)

# ---- J0-e: comorbidity covariates in the PS / outcome models -------------
MED.ITEMS<-list(c("CM_Steroid","CM_Immuno","CM_AntiCoag"),"CM_AntiThromb")
CovariateItems<-lapply(1:2,function(.df) grep("^CM_",cov.list[[.df]]$cov_fixn,value=TRUE))
CovariateCounts<-
  data.frame(era=ERA,n.comorbidity=lengths(CovariateItems),
             n.cm.columns=sapply(1:2,function(.df){
               sum(grepl("^CM_",names(ListTIS.3[[.df]][[1]])))}))
for(.df in 1:2){
  stopifnot(!any(MED.ITEMS[[.df]] %in% cov.list[[.df]]$cov_fixn),
            all(MED.ITEMS[[.df]] %in% names(ListTIS.3[[.df]][[1]])),
            !"CM_Stroke" %in% cov.list[[.df]]$cov_fixn)}
stopifnot(identical(as.integer(CovariateCounts$n.comorbidity),c(24L,17L)))
print(CovariateCounts)

ProofCountsMeta<-
  list(edit.token=c("TIS-MS-PROOF1-20261209-B","TIS-MS-PROOF2-20261209-A"),
       built=format(Sys.time(),"%Y-%m-%dT%H:%M:%S%z"),
       n.impute=N.impute,
       antithromb.population=paste("naive slice ListTIS.3[[df]][[m+1]]: observed Age > 15",
                                   "(before imputation), observed exposure"),
       femur.source=paste("ExplE4$descriptive (pe.E4 file), n.unweighted averaged over",
                          "the imputed datasets, E4 population \"all\""),
       ais3.population="all registered records (ListTIS.1); no-score records in the denominator",
       iss9.population="registered records (ListTIS.1) with a recorded ISS",
       hospitals.population="study population (Age > 15 after imputation), every imputed dataset",
       covariate.items=CovariateItems,medication.items=MED.ITEMS)
save(AntithrombByExposure,FemurProximal,AIS3Registered,ISS9Registered,StudyHospitals,
     CovariateCounts,ProofCountsMeta,file=Out.file)
message(sprintf("saved %s (%.1f KB)",basename(Out.file),file.size(Out.file)/1024))
