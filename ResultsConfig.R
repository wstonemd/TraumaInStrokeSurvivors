# ResultsConfig.R (TraumaInStroke)
# EDIT-TOKEN: TIS-MS-REVISE3-20261205-A (previous: TIS-POOL-BOOTW-20261203-A,
#             TIS-REPORTING-PIPELINE-20261124-R1)
#
# THE single place that names the final result files. TablesResults.R,
# TablesExploratory.R, InlineHelpers.R and the setup chunks of the qmd files
# read file names from here and from nothing else. To move the manuscript to a
# new result file, change the name here and re-render.
#
# Every path is relative to data.loc() (Dropbox; never git).
#
# The loader checks each file before use -- it exists, it is not empty (a
# 0-byte file is an un-hydrated Dropbox placeholder) and it holds the expected
# objects -- and stop()s with a message naming the file otherwise. Files are
# loaded LAZILY: a qmd pays only for, and fails only on, the files it uses.

if(!exists("data.loc")) source("BeforeAnalysis.R")

###############################################################################
# File names (the configuration)
###############################################################################
ResultsFiles<-
  c(# Analysis.R: Results[[1]] selection tree, [[2]] ESS, [[3]] Table 1
    results ="Results20260924.RData",
    # main analysis, decision rules D1/D2 (BuildResultTables.R); cross-era
    # combination with fixed weights 1/Var_boot (TIS-POOL-BOOTW-20261203-A;
    # the model-SE pooled build ResultTables20261117.RData is kept)
    main    ="ResultTables20261203.RData",
    # weight-truncation sensitivity with bootstrap intervals (BuildSensTables.R)
    trunc   ="SensTruncTables20261203.RData",
    # exploratory bootstrap tables, D3 post-processing (BuildExplTables.R ->
    # BootExtPost.R; weights 1/Var_boot; bootpost_20261120 is the model-SE build)
    E1      ="bootpost_20261203/E1_tables.RData",   # sex strata
    E2      ="bootpost_20261203/E2_tables.RData",   # age curve
    E3      ="bootpost_20261203/E3_tables.RData",   # cutpoint RD
    E4      ="bootpost_20261203/E4_tables.RData",   # injury sites
    # exploratory m30 point estimates (ExploratoryAnalyses.R); E4 also holds
    # the weighted descriptive proportions, E2 the outcome labels and spline
    # knots, E3 the fitted/unfitted cutpoint cells
    pe.E1   ="ExplE1_m30_20261117.RData",
    pe.E2   ="ExplE2_m30_20261117.RData",
    pe.E3   ="ExplE3_m30_20261117.RData",
    pe.E4   ="ExplE4_m30_20261117.RData",
    # Figure 2 bar proportions, primary untruncated sIPW, per era and pooled
    # (MakeFigureAIS.R BuildFigureAISBars(); the cORs come from `main`)
    bars    ="FigureAISBars20261009.RData",
    # Supplemental Table: crude mortality under alternative data-handling
    # rules and reclassification counts (MakeTableMortalityRule.R)
    mortrule="MortalityRuleTable20261202.RData",
    # numeric means/SDs of the continuous responses of Tables 3-4 (digits map,
    # TIS-MS-REVISE3-20261205-A F15) and the share of patients with a history
    # of stroke aged 50-85 years (F2); BuildDescDigits.R, no model fitted
    descnum ="DescDigits20261205.RData",
    # counts for the proofreading edits of 2026-12-09 (TIS-MS-PROOF1-20261209-B,
    # item J0): antithrombotic items by exposure, proximal share of femur
    # injuries, registered records with an AIS score >= 3 and with an ISS >= 9
    # (the "b" file, TIS-MS-PROOF2-20261209-A, adds the latter), hospitals of the
    # study population, comorbidity covariate counts; BuildProofCounts.R, no
    # model fitted
    proofnum="ProofCounts20261209b.RData",
    # mean age and percentage of women in the whole study population, per
    # dataset and both together (abstract; TIS-MS-POLISH-20261215-A);
    # BuildAbstractCounts.R, no model fitted
    abstractnum="AbstractCounts20261215.RData")

# Package-version records written by RecordVersions.R (plain text, relative
# to data.loc()), read by the Software subsection of the Supplemental Methods
# (TIS-MS-REVISE2-20261203-A). Keys are the labels printed there.
VersionLogFiles<-
  c(linux="logs/versions/DeepOcean_20261124.txt",
    macos="logs/versions/shiraishiatsushinoMacBook-Pro.local_20261117.txt")

###############################################################################
# Expected contents (checked by the loader; not configuration)
###############################################################################
# Named objects for the files whose object names are fixed.
ResultsExpectedObjects<-
  list(results=c("Results"),
       main   =c("ResultTables","ResultDescriptives","ResultTablesMeta"),
       trunc  =c("SensTrunc","SensTruncMeta"),
       pe.E1  =c("ExplE1"), pe.E2=c("ExplE2"),
       pe.E3  =c("ExplE3"), pe.E4=c("ExplE4"),
       bars   =c("FigureAISBars","FigureAISBarsMeta"),
       mortrule=c("MortalityRuleTable","MortalityRuleReclass","MortalityRuleMeta"),
       descnum=c("DescContinuous","AgeCover","DescDigitsMeta"),
       proofnum=c("AntithrombByExposure","FemurProximal","AIS3Registered",
                  "ISS9Registered",
                  "StudyHospitals","CovariateCounts","ProofCountsMeta"),
       abstractnum=c("StudyDemographics","AbstractCountsMeta"))
# Slots each Expl<E> object must carry for the helpers and tables.
ResultsExpectedSlots<-
  list(pe.E1=c("era","pooled"),
       pe.E2=c("era","pooled","outcomes","basis"),
       pe.E3=c("era","pooled","cells","NE","min.events"),
       pe.E4=c("era","pooled","descriptive"))
# The E<k>_tables files are checked by SCHEMA, not by object name: the file
# must hold a data frame in BootExtResultTable() layout (BootExtPost.R), at top
# level or as the "table" element of a list; if several qualify, the one named
# `full` is used (the D3 files carry `full` and a subset `view`), otherwise
# the loader stops. Not-estimable cells are read from
# `status` (and `d2.pass` where present).
ResultsExplTableColumns<-
  c("era","pillar","variable","scale","stratum","B","B.ok",
    "b.lo","b.hi","pe","status")

###############################################################################
# Loader
###############################################################################
.ResultsCache<-new.env(parent=emptyenv())

ResultsPath<-
  function(key){
    if(!key %in% names(ResultsFiles)){
      stop("ResultsConfig.R: unknown result key \"",key,"\" (known: ",
           paste(names(ResultsFiles),collapse=", "),")")}
    paste0(data.loc(),ResultsFiles[[key]])}

# Locate the BootExtResultTable data frame inside a loaded E<k>_tables file.
.ExplTableIn<-
  function(.e,.key,.f){
    .cand<-list()
    for(.n in ls(.e)){
      .o<-get(.n,.e)
      if(is.data.frame(.o)) .cand[[.n]]<-.o
      else if(is.list(.o)&&is.data.frame(.o$table)) .cand[[paste0(.n,"$table")]]<-.o$table}
    .ok<-Filter(function(.d) all(ResultsExplTableColumns %in% names(.d)),.cand)
    # The D3 bootpost files (2026-11-20, 2026-12-03) hold `full` (the complete
    # BootExtResultTable) next to `view` (a display subset: E1 outcome rows,
    # E2 ages 50-85 without coefficients). With several candidates, `full`
    # is the one to use.
    if(length(.ok)>1&&"full" %in% names(.ok)){.ok<-.ok["full"]}
    if(length(.ok)==0){
      stop("ResultsConfig.R: ",.f," (",.key,") holds no data frame with the ",
           "BootExtResultTable columns ",paste(ResultsExplTableColumns,collapse=", "),
           "; objects found: ",paste(ls(.e),collapse=", "))}
    if(length(.ok)>1){
      stop("ResultsConfig.R: ",.f," (",.key,") holds more than one candidate ",
           "table (",paste(names(.ok),collapse=", "),"); name the one to use")}
    .t<-.ok[[1]]
    if(!all(.t$pillar==.key)){
      stop("ResultsConfig.R: ",.f," is not variant ",.key," (pillar: ",
           paste(unique(.t$pillar),collapse=","),")")}
    .t$era<-as.character(.t$era)
    attr(.t,"object")<-names(.ok)[1]
    .t}

# Load (once per session) and check one result file. Returns an environment
# with the file's objects; for an E<k> key, also `ExplTable` (the checked
# BootExtResultTable data frame).
LoadResultFile<-
  function(key,reload=FALSE){
    if(!reload&&exists(key,envir=.ResultsCache,inherits=FALSE)){
      return(get(key,envir=.ResultsCache))}
    .f<-ResultsPath(key)
    if(!file.exists(.f)){
      stop("ResultsConfig.R: result file not found (",key,"): ",.f)}
    .sz<-file.size(.f)
    if(is.na(.sz)||.sz==0){
      stop("ResultsConfig.R: result file is empty, 0 bytes (",key,"): ",.f,
           " -- an un-hydrated Dropbox placeholder; make it available offline ",
           "in Dropbox and re-run")}
    .e<-new.env()
    .n<-tryCatch(load(.f,envir=.e),
                 error=function(.x) stop("ResultsConfig.R: cannot load (",key,
                                         "): ",.f," -- ",conditionMessage(.x)))
    .need<-ResultsExpectedObjects[[key]]
    if(!is.null(.need)&&!all(.need %in% .n)){
      stop("ResultsConfig.R: ",.f," (",key,") lacks object(s) ",
           paste(setdiff(.need,.n),collapse=", "),"; found: ",paste(.n,collapse=", "))}
    .slots<-ResultsExpectedSlots[[key]]
    if(!is.null(.slots)){
      .o<-get(.need[1],.e)
      if(!all(.slots %in% names(.o))){
        stop("ResultsConfig.R: ",.f," (",key,") object ",.need[1]," lacks slot(s) ",
             paste(setdiff(.slots,names(.o)),collapse=", "))}}
    if(grepl("^E[1-4]$",key)){
      assign("ExplTable",.ExplTableIn(.e,key,.f),envir=.e)}
    attr(.e,"file")<-.f
    assign(key,.e,envir=.ResultsCache)
    .e}

# Load the named files and copy their objects into `envir` (the global
# environment by default, which is where TablesResults.R and the inline
# helpers look for ResultTables, SensTrunc, Results, ...). E<k> keys are not
# copied (their objects are reached through ExplTable()/ExplPE()).
LoadResults<-
  function(keys=c("results","main","trunc"),envir=globalenv(),reload=FALSE){
    for(.k in keys){
      .e<-LoadResultFile(.k,reload=reload)
      if(grepl("^E[1-4]$",.k)) next
      for(.n in ls(.e)) assign(.n,get(.n,.e),envir=envir)}
    invisible(keys)}

# Accessors for the exploratory files (loaded on first use).
ExplTable<-function(variant) get("ExplTable",envir=LoadResultFile(variant))
ExplPE<-
  function(variant){
    .k<-paste0("pe.",variant)
    get(ResultsExpectedObjects[[.k]][1],envir=LoadResultFile(.k))}

# Check every configured file at once (for a pre-render check); returns a
# data frame of key / file / bytes / status instead of stopping.
CheckResultFiles<-
  function(keys=names(ResultsFiles)){
    do.call(rbind,lapply(keys,function(.k){
      .f<-ResultsPath(.k)
      .st<-tryCatch({LoadResultFile(.k,reload=TRUE); "ok"},
                    error=function(.x) conditionMessage(.x))
      data.frame(key=.k,file=ResultsFiles[[.k]],
                 bytes=if(file.exists(.f)) file.size(.f) else NA_real_,
                 status=.st,stringsAsFactors=FALSE)}))}
