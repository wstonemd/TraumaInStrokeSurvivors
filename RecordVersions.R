# RecordVersions.R (TraumaInStroke)
# EDIT-TOKEN: TIS-FINALPREP-20261117-F1
#
# Records, for THIS host, the R build, the BLAS/LAPACK in use and the version
# of every package the production scripts attach or load, so that the
# DeepOcean (R 4.6.1) and MacBook (R 4.6.2) runs can be compared package by
# package. Nothing is installed or updated.
#
# Package set: every library()/require()/requireNamespace() and pkg:: reference
# in the scripts below (plus the files they source), together with a fixed core
# list. Each one is loaded with loadNamespace() (not attached), and the record
# then lists EVERY namespace loaded at that point, so the dependencies that the
# scripts load indirectly (TMB, Matrix, RcppEigen, ...) are recorded too.
#
# Output: data.loc()logs/versions/<hostname>_<YYYYMMDD>.txt, with the full
# sessionInfo() at the end. An existing file is never overwritten.
#
# Usage: Rscript RecordVersions.R

source("BeforeAnalysis.R")   # data.loc(); defines only

RV.scripts<-c("BeforeAnalysis.R","Analysis.R","ClusterBootstrap.R",
              "ClusterBootstrapExt.R","ExploratoryAnalyses.R",
              "BuildResultTables.R","BuildSensTables.R",
              # sourced by the scripts above
              "functions_expl.R","functions_results.R","BootExtPost.R",
              "functions_mi.R")
RV.core<-c("glmmTMB","TMB","Matrix","RcppEigen","mgcv","nlme","mice","splines",
           "dplyr","tidyr","parallel","future","future.apply","sandwich",
           "survey","gtsummary","huxtable","broom.mixed","RhpcBLASctl","ranger",
           "lme4","stats")

# Package names referenced by a script (library/require/requireNamespace and
# pkg::). Comments are stripped first so a package named only in a comment is
# not counted.
RV.Scan<-
  function(f){
    if(!file.exists(f)){return(character(0))}
    .l<-sub("#.*$","",readLines(f,warn=FALSE))
    .a<-regmatches(.l,gregexpr(
      "(library|require|requireNamespace)\\(\\s*[\"']?[A-Za-z][A-Za-z0-9.]*",.l))
    .a<-sub(".*\\(\\s*[\"']?","",unlist(.a))
    .b<-regmatches(.l,gregexpr("\\b[A-Za-z][A-Za-z0-9.]*(?=:::?)",.l,perl=TRUE))
    unique(c(.a,unlist(.b)))}

RV.pkgs<-sort(unique(c(RV.core,unlist(lapply(RV.scripts,RV.Scan)))))
RV.pkgs<-RV.pkgs[RV.pkgs %in% rownames(installed.packages())|RV.pkgs %in% RV.core]

RV.load<-
  vapply(RV.pkgs,function(p){
    tryCatch({suppressPackageStartupMessages(loadNamespace(p));"loaded"},
             error=function(e){paste("NOT LOADED:",conditionMessage(e))})},
    character(1))

RV.Row<-
  function(p){
    .v<-tryCatch(as.character(utils::packageVersion(p)),error=function(e){NA_character_})
    .d<-tryCatch(utils::packageDescription(p),error=function(e){NULL})
    data.frame(package=p,version=.v,
               built=if(is.list(.d)&&!is.null(.d$Built)){.d$Built}else{NA_character_},
               repository=if(is.list(.d)&&!is.null(.d$Repository)){.d$Repository}else{NA_character_},
               listed=p %in% RV.pkgs,attached=p %in% .packages(),
               stringsAsFactors=FALSE)}
RV.table<-do.call(rbind,lapply(sort(unique(c(RV.pkgs,loadedNamespaces()))),RV.Row))

RV.host<-Sys.info()[["nodename"]]
RV.dir<-paste0(data.loc(),"logs/versions/")
dir.create(RV.dir,showWarnings=FALSE,recursive=TRUE)
RV.file<-paste0(RV.dir,RV.host,"_",format(Sys.Date(),"%Y%m%d"),".txt")
if(file.exists(RV.file)){stop("refusing to overwrite ",RV.file)}

RV.si<-sessionInfo()
RV.out<-c(
  "# RecordVersions.R (TIS-FINALPREP-20261117-F1)",
  paste("written:",format(Sys.time(),"%Y-%m-%d %H:%M:%S %Z")),
  paste("host:",RV.host),
  paste("R:",R.version.string),
  paste("platform:",R.version$platform),
  paste("running:",RV.si$running),
  paste("BLAS:",RV.si$BLAS),
  paste("LAPACK:",RV.si$LAPACK),
  paste("La_version():",La_version()),
  paste("extSoftVersion():",paste(names(extSoftVersion()),extSoftVersion(),sep="=",collapse="; ")),
  paste("BLAS threads (RhpcBLASctl):",
        tryCatch(RhpcBLASctl::blas_get_num_procs(),error=function(e){NA})),
  paste("scripts scanned:",paste(RV.scripts[file.exists(RV.scripts)],collapse=", ")),
  "",
  "## packages (listed = named by a scanned script or the core list;",
  "## the other rows are namespaces those loaded)",
  utils::capture.output(print(RV.table,row.names=FALSE,right=FALSE)),
  "",
  if(any(RV.load!="loaded")){
    c("## packages that could not be loaded",
      paste0(names(RV.load)[RV.load!="loaded"],": ",RV.load[RV.load!="loaded"]),"")},
  "## sessionInfo()",
  utils::capture.output(print(RV.si)))
writeLines(RV.out,RV.file)
message("wrote ",RV.file," (",nrow(RV.table)," packages)")
