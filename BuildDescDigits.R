# BuildDescDigits.R (TraumaInStroke)
# EDIT-TOKEN: TIS-MS-REVISE3-20261205-A
#
# Post-processing ONLY (no model is fitted). Two descriptive quantities that
# the stored result files do not hold, computed from the MI checkpoint named
# by Analysis.R's first top-level load():
#
#   DescContinuous  numeric mean and SD of every continuous response of
#                   Tables 3-4 (severity and outcome pillars), by exposure
#                   group and era scope ("1", "2", "pooled"), on the imputed
#                   data with MIweights = mean(n)/n_i/m and no IPW -- the
#                   convention of ResultDescriptives (BuildResultTables.R,
#                   section 5). The stored strings carry 0 decimals; the
#                   digits map of TablesResults.R (F15) needs 1 decimal for
#                   body temperature, so the numbers are kept here. Rounded to
#                   0 decimals they must reproduce the stored strings exactly
#                   (checked below; a mismatch stops the build).
#   AgeCover        share of patients with a history of stroke aged 50-85
#                   years (the age range shown for the marginal structural
#                   model, E2), per dataset and both combined, among the
#                   study population before imputation: the naive slice
#                   ListTIS.3[[df]][[m+1]] (observed Age > 15, the convention
#                   of the E3 event counts), with observed exposure.
#
# Output: data.loc()DescDigits20261205.RData (DescContinuous, AgeCover,
# DescDigitsMeta), named in ResultsConfig.R as key "descnum". An existing file
# is never overwritten.
#
# Run from the project root, single-threaded:
#   OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript BuildDescDigits.R

source("ClusterBootstrap.R")   # defines only: ExtractAnalysisState(), data.loc()
source("ResultsConfig.R")
LoadResults("main")            # ResultDescriptives (the stored strings)

Out.file<-paste0(data.loc(),"DescDigits20261205.RData")
if(file.exists(Out.file)){stop("refusing to overwrite ",Out.file)}
AGE.RANGE<-c(50,85)

message("extracting MI state ...")
ExtractAnalysisState(c("ListTIS.2","ListTIS.3"))
rm(list=intersect(c("ListTIS.0","ListTIS.1","ListTIS.2"),ls())); invisible(gc())
stopifnot(length(ListTIS.3)==2, all(lengths(ListTIS.3)==N.impute+1))

# ---- AgeCover (naive slice, before imputation) ---------------------------
AgeCover<-
  do.call(rbind,lapply(list(`1`=1L,`2`=2L,pooled=1:2),function(.dfs){
    .a<-unlist(lapply(.dfs,function(.df){
      .d<-ListTIS.3[[.df]][[N.impute+1]]
      .d$Age[!is.na(.d$CM_Stroke)&.d$CM_Stroke=="Yes"&!is.na(.d$Age)]}))
    data.frame(n.stroke=length(.a),
               n.in.range=sum(.a>=AGE.RANGE[1]&.a<=AGE.RANGE[2]),
               min.age=min(.a),max.age=max(.a))}))
AgeCover$era<-rownames(AgeCover); rownames(AgeCover)<-NULL
AgeCover$pct<-100*AgeCover$n.in.range/AgeCover$n.stroke
print(AgeCover)

# ---- DescContinuous (imputed slices, MIweights) --------------------------
.cont<-unique(ResultDescriptives[ResultDescriptives$vartype=="continuous",
                                 c("pillar","variable")])
for(.df in 1:2){
  .n<-sapply(seq_len(N.impute),function(.i) nrow(ListTIS.3[[.df]][[.i]]))
  .w<-mean(.n)/.n/N.impute
  for(.i in seq_len(N.impute)) ListTIS.3[[.df]][[.i]]$MIweights<-.w[.i]}
DescData<-
  lapply(1:2,function(.df){
    dplyr::bind_rows(lapply(seq_len(N.impute),function(.i){
      .d<-ListTIS.3[[.df]][[.i]][,c("CM_Stroke",.cont$variable,"MIweights")]
      .d$CM_Stroke<-ifelse(.d$CM_Stroke=="Yes","stroke","control")
      for(.v in .cont$variable) .d[[.v]]<-as.numeric(.d[[.v]])
      .d}))})
rm(ListTIS.3); invisible(gc())

WMeanSD<-
  function(.x,.w){
    .k<-!is.na(.x)&!is.na(.w); .x<-.x[.k]; .w<-.w[.k]; .sw<-sum(.w)
    .m<-sum(.w*.x)/.sw
    c(mean=.m, sd=sqrt(sum(.w*(.x-.m)^2)/(.sw-1)))}

DescContinuous<-
  do.call(rbind,lapply(list(`1`=1L,`2`=2L,pooled=1:2),function(.dfs){
    .d<-dplyr::bind_rows(DescData[.dfs])
    do.call(rbind,lapply(seq_len(nrow(.cont)),function(.k){
      .v<-.cont$variable[.k]
      do.call(rbind,lapply(c("stroke","control"),function(.g){
        .s<-WMeanSD(.d[[.v]][.d$CM_Stroke==.g],.d$MIweights[.d$CM_Stroke==.g])
        data.frame(pillar=.cont$pillar[.k],variable=.v,group=.g,
                   mean=.s[["mean"]],sd=.s[["sd"]])}))}))}))
DescContinuous$era<-rep(c("1","2","pooled"),each=2*nrow(.cont))
rownames(DescContinuous)<-NULL

# Check: rounded to 0 decimals, the numbers reproduce the stored strings.
.chk<-merge(DescContinuous,
            ResultDescriptives[,c("era","variable","stat.stroke","stat.control")],
            by=c("era","variable"))
.chk$stored<-ifelse(.chk$group=="stroke",.chk$stat.stroke,.chk$stat.control)
# foround() is applied per value: format() over a vector pads to a common width.
.f0<-function(x) vapply(x,function(.v) trimws(foround(.v,0)),"")
.chk$recomputed<-sprintf("%s (%s)",.f0(.chk$mean),.f0(.chk$sd))
.chk$agree<-trimws(.chk$stored)==trimws(.chk$recomputed)
message(sprintf("check against ResultDescriptives: %d/%d cells agree",
                sum(.chk$agree),nrow(.chk)))
if(!all(.chk$agree)){
  print(.chk[!.chk$agree,c("era","variable","group","stored","recomputed")])
  stop("recomputed means/SDs do not reproduce the stored descriptives")}

DescDigitsMeta<-
  list(edit.token="TIS-MS-REVISE3-20261205-A",
       built=format(Sys.time(),"%Y-%m-%dT%H:%M:%S%z"),
       n.impute=N.impute,
       age.range=AGE.RANGE,
       agecover.population=paste("naive slice ListTIS.3[[df]][[m+1]]: observed Age > 15",
                                 "(before imputation), history of stroke, observed age"),
       continuous.convention=paste("imputed data, all",N.impute,"completed datasets stacked",
                                   "with MIweights = mean(n)/n_i/m; no IPW; numeric mean and",
                                   "SD (sum(w)-1 denominator); 0-decimal rounding checked",
                                   "against ResultDescriptives"),
       check=.chk[,c("era","variable","group","stored","recomputed","agree")])
save(DescContinuous,AgeCover,DescDigitsMeta,file=Out.file)
message(sprintf("saved %s (%.1f KB)",basename(Out.file),file.size(Out.file)/1024))
print(DescContinuous,digits=5)
