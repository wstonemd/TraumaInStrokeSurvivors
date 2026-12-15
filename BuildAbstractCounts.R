# BuildAbstractCounts.R (TraumaInStroke)
# EDIT-TOKEN: TIS-MS-POLISH-20261215-A (STEP 2, item 1)
#
# Post-processing ONLY (counts and means; no model is fitted). Two numbers of
# the abstract that the stored result files hold only rounded and by group
# (Table 1), computed from the MI checkpoint named by Analysis.R's first
# top-level load():
#
#   StudyDemographics  mean age (years) and percentage of women in the whole
#                      study population (age 16 years or older after
#                      imputation; both exposure groups together), per dataset
#                      and in both datasets together. Each quantity is computed
#                      in every imputed dataset and then averaged across the
#                      imputed datasets; for both datasets together, imputed
#                      dataset i of the JTDB2004 dataset is stacked with
#                      imputed dataset i of the JTDB2019 dataset.
#
# Checks against the stored Results (a mismatch stops the build): the mean
# number of patients equals the "Included" count of the selection tree
# (Results[[1]]), and the mean number of women equals the sum of the two
# group counts of Table 1 before weighting (Results[[3]][[1]]) within rounding.
#
# Output: data.loc()AbstractCounts20261215.RData (StudyDemographics,
# AbstractCountsMeta), named in ResultsConfig.R as key "abstractnum". An
# existing file is never overwritten.
#
# Run from the project root, single-threaded:
#   OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript BuildAbstractCounts.R

source("ClusterBootstrap.R")   # defines only: ExtractAnalysisState(), data.loc()
source("ResultsConfig.R")
LoadResults("results")

Out.file<-paste0(data.loc(),"AbstractCounts20261215.RData")
if(file.exists(Out.file)){stop("refusing to overwrite ",Out.file)}

message("extracting MI state ...")
ExtractAnalysisState(c("ListTIS.2","ListTIS.3"))
rm(list=intersect(c("ListTIS.0","ListTIS.1","ListTIS.2"),ls())); invisible(gc())
stopifnot(length(ListTIS.3)==2, all(lengths(ListTIS.3)==N.impute+1))

# Per dataset x imputed dataset: number of patients, sum of age, number of
# women. No missing value may remain after imputation.
PerImp<-
  do.call(rbind,lapply(1:2,function(.df){
    do.call(rbind,lapply(seq_len(N.impute),function(.i){
      .d<-ListTIS.3[[.df]][[.i]]
      stopifnot(!anyNA(.d$Age), !anyNA(.d$Gender), all(.d$Age>15),
                all(as.character(.d$Gender) %in% c("Male","Female")))
      data.frame(era=.df, imp=.i, n=nrow(.d), age.sum=sum(.d$Age),
                 n.female=sum(.d$Gender=="Female"))}))}))

Summarise<-
  function(.p){
    # one row per imputed dataset (the datasets of `.p` stacked), then the
    # average across the imputed datasets
    .s<-aggregate(cbind(n,age.sum,n.female)~imp,data=.p,FUN=sum)
    stopifnot(nrow(.s)==N.impute)
    data.frame(n=mean(.s$n), n.female=mean(.s$n.female),
               mean.age=mean(.s$age.sum/.s$n),
               pct.female=mean(100*.s$n.female/.s$n),
               mean.age.min=min(.s$age.sum/.s$n), mean.age.max=max(.s$age.sum/.s$n),
               pct.female.min=min(100*.s$n.female/.s$n),
               pct.female.max=max(100*.s$n.female/.s$n))}
StudyDemographics<-
  rbind(cbind(era="1",Summarise(PerImp[PerImp$era==1,])),
        cbind(era="2",Summarise(PerImp[PerImp$era==2,])),
        cbind(era="pooled",Summarise(PerImp)))
rownames(StudyDemographics)<-NULL
print(StudyDemographics,digits=8)

# ---- checks against the stored Results -----------------------------------
# Selection tree: "Included" in the row of the age criterion.
.tree<-c(Results[[1]][[1]][2,2],Results[[1]][[2]][2,2],Results[[1]][[3]][2,2])
stopifnot(all(abs(StudyDemographics$n-.tree)<1e-6))
# Table 1 before weighting (Results[[3]][[1]]): the "Female" row holds
# "n (%)" per group and dataset. The four group columns are the ones whose
# header row gives "N = ...": history of stroke and control of the JTDB2004
# dataset, then of the JTDB2019 dataset.
.t1<-as.data.frame(Results[[3]][[1]])
.row<-which(trimws(.t1[[1]])=="Female"); stopifnot(length(.row)==1)
.grp<-which(vapply(.t1,function(.c) any(grepl("^N = ",.c)),TRUE))
stopifnot(length(.grp)==4)
.num<-function(.s) as.numeric(gsub(",","",sub(" *\\(.*$","",.s)))
.fem<-c(sum(.num(unlist(.t1[.row,.grp[1:2]]))),sum(.num(unlist(.t1[.row,.grp[3:4]]))))
stopifnot(!anyNA(.fem))
message(sprintf("women, Table 1 (rounded, summed over groups): %s | here: %s",
                paste(.fem,collapse=" / "),
                paste(sprintf("%.2f",StudyDemographics$n.female[1:2]),collapse=" / ")))
stopifnot(all(abs(StudyDemographics$n.female[1:2]-.fem)<=1))

AbstractCountsMeta<-
  list(edit.token="TIS-MS-POLISH-20261215-A",
       built=format(Sys.time(),"%Y-%m-%dT%H:%M:%S%z"),
       n.impute=N.impute,
       population=paste("study population: ListTIS.3[[df]][[i]], i = 1..m (Age > 15 after",
                        "imputation), both exposure groups; no weights"),
       convention=paste("computed in each imputed dataset, then averaged across the",
                        "imputed datasets; pooled = imputed dataset i of both datasets stacked"),
       per.imputation=PerImp,
       check=list(tree.included=.tree, table1.female=.fem))
save(StudyDemographics,AbstractCountsMeta,file=Out.file)
message(sprintf("saved %s (%.1f KB)",basename(Out.file),file.size(Out.file)/1024))
