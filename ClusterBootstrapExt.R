# ClusterBootstrapExt.R (TraumaInStroke)
# BUILD-TOKEN: TIS-BOOTEXT-LAUNCH-MAC-20261103-M3 (generalized in TIS-BOOTEXT-GENERALIZE-20261103-M2)
# (previous: TIS-PRE-OUTAGE-20261022-G, variant "trunc" only)
#
# Extension of the facility-cluster bootstrap (ClusterBootstrap.R) to the
# analyses whose intervals are not yet bootstrapped. Variants:
#   "trunc"  weight-truncation sensitivity (sIPW clipped at the replicate's
#            own 1st/99th percentiles within exposure group). UNCHANGED from
#            TIS-PRE-OUTAGE-20261022-G (cells identical; see report.md).
#   "main"   the four pillars with no clip: the main analysis, as a
#            production run (Era2 independent-stream rerun). Cells in the main
#            harness schema, so CombineBootRuns / BuildResultTables consume
#            them unchanged.
#   "E1"     sex strata: per stratum PS refit with the pillar formula minus
#            Gender (within-stratum constant covariates dropped, recorded),
#            stratum sIPW, the adjusted pillar estimands minus Gender
#            (glmmTMB; AIS via bam ocat as the main harness).
#   "E2"     continuous-age MSM: main PS + sIPW, numerator glm on the
#            resample, SW, six binomial glmmTMB MSMs; coefficients, model
#            vcov and the grid RD / log RR at ages 40-95. femur_any over the
#            FULL population (NoCode = 0).
#   "E3"     cutpoint binaries MaxAISk >= c: main sIPW; the $fit cells of
#            ExplE3_m30_20261022; RD only (gaussian identity glmmTMB).
#   "E4"     injury site: main sIPW, ALL Age > 15 rows; RD and RR of the 8
#            indicators (7 sites incl. femur_any, plus unknown = NoCode).
# The E-variant estimands are built by functions_expl.R, the code
# ExploratoryAnalyses.R uses for the point estimates (formula pieces, E1
# strata, E2 basis/grid, E3 response, E4 indicators by canonical row).
# Within a replicate every SE is the MODEL SE (glmmTMB / bam), as the main
# harness: no glm, no vcovCL.
#
# RELATION TO THE MAIN HARNESS. ClusterBootstrap.R is NOT edited. It is
# source()d (it only defines) and its functions are reused unchanged:
# BuildBootState, ResampleClusters, AddBootWeights, PrepAISDataBoot,
# FitGlmmTMBBoot, FitBamBoot, BootConv, BootEst, FitOneCell, WorkerVmHWM,
# BootDrawField, BootPercentileTable, CombineBootRuns. Pieces that live
# inside function bodies there are restated here, each citing its anchor:
#   - the per-iteration stream list      (ClusterBootstrap.R:471-477)
#   - the PS block of RunOneIteration    (ClusterBootstrap.R:322-356)
#   - the pillar loop of RunOneIteration (ClusterBootstrap.R:363-418)
#   - the row stacking of ResampleClusters, with a given draw (:159-164)
#   - the wave/resume driver             (ClusterBootstrap.R:521-591)
#
# SEEDS AND REPLAY. Runs are SINGLE-ERA (length(BootEras)==1). In a
# single-era run the RNG calls of iteration b are, in order, the imputation
# draw (ClusterBootstrap.R:313) and that era's facility draw (:158). If
# BootExt.seed for the era equals 20260818 the run REPLAYS the published
# draws (Era1: prod1000m30, Era1 first in its era loop; Era2: prod1000m30e2,
# Era2 only): every replicate's imp, n.rows and times.drawn are asserted
# against the stored BootDetails of that run (BootExtRef below) and a
# mismatch stops the wave. Any other seed is an INDEPENDENT stream: no
# replay assertion ("independent stream" is logged). The main replicates'
# PS/sIPW were not stored, so the PS is refitted per replicate
# (deterministic given the resample). Default seeds (decision D1,
# 2026-11-03): Era1 20260818 (replay of prod1000m30), Era2 20261103
# (independent stream, final for every Era2 run).
#
# IDENTITY REPLICATE (BootExt.identity=TRUE; tags start with "identity").
# No resampling: every facility once (draw = 1..G), imputation
# BootExt.identity.imp, no RNG. Used to check the estimand code against the
# per-imputation point estimates. BootExt.identity.order "original" (default)
# fits the slice as it is; "stacked" stacks and relabels the facilities as a
# real resample does (same data, different row order: optimizer-level noise).
# Pass criteria, BootExt.identity.tol: |diff| <= 1e-6 x max(1,|est|) for the
# same machine and original order; |diff| <= 1e-2 x SE for stacked-order or
# cross-platform comparisons (glmmTMB optima move with row order/platform).
#
# STOPFILE. Before each fresh wave the driver checks BootExt.stopfile
# (default logs/bootqueue/STOP_<hostname>); if it exists the run returns
# status "stopfile" (a STOPFILE line in boot_progress.txt; the driver quits
# with status 0). The tag is NOT finished; resume with start.wave="auto".
#
# SHARDING. BootExt.waves selects the GLOBAL wave indices this process runs;
# wave files keep the global index, so two machines can split one tag
# (waves 1-25 here, 26-50 there). Logs go to logs/bootext/<tag>/<host>/.
# The combined cells file is written by whichever process finds every wave
# file of the tag present; otherwise BootExtAssembleCells(tag) builds it
# later (after the wave files of both machines are in one boot/ folder).
#
# MEMORY. Each worker receives ListTIS.3 of the run's era. With
# BootExt.prune.imps=TRUE (default) the imputations that no replicate of
# THIS process draws are dropped first (the draws are known in advance from
# the streams), so a short run (smoke, identity, small shard) exports a few
# slices instead of all 30. Measured at m30 (DeepOcean, all 30 slices):
# ~13 GB per worker, 10 workers safe on 251 GB, 20 OOM.

source("ClusterBootstrap.R")   # defines only; brings in BeforeAnalysis.R
source("functions_expl.R")     # shared E1-E4 estimand definitions
# E1-E4 post-processing (cross-era pooling, percentiles, D5 rule, point
# estimates); definitions only.
if(file.exists("BootExtPost.R")) source("BootExtPost.R")

###############################################################################
# Switches (if(!exists()) so a driver can set them before source())
###############################################################################
if(!exists("BootExt.variant"))  BootExt.variant <- "trunc"   # see header
if(!exists("BootEras"))         BootEras        <- 1         # single-era runs only
if(!exists("BootExt.seed"))     BootExt.seed    <- c(era1=20260818, era2=20261103) # D1
if(!exists("B"))                B               <- 1000
if(!exists("wave.size"))        wave.size       <- 20
if(!exists("workers"))          workers         <- 10
if(!exists("BootExt.tag"))      BootExt.tag     <- "trunc_e1_20261022"
# Deadline: NA = none. A driver may set a POSIXct; only then is the
# before-each-wave deadline check applied.
if(!exists("BootExt.deadline")) BootExt.deadline<- NA
# Truncation probabilities ("trunc" only). Must equal the IPW.truncate of the
# sensitivity run whose point estimates these intervals accompany (checked
# against the SensTrunc workspace in BootExtCheckTruncRule).
if(!exists("BootExt.truncate")) BootExt.truncate<- c(0.01,0.99)
# TEST ONLY (TIS-BOOTEXT-SELFTEST-ARM-20261022-H). TRUE = self-test of the
# fitting path against the published cells: the truncation-rule check is
# skipped, sIPW is NOT clipped (so the cells must reproduce prod1000m30), only
# BootExt.selftest.iters are run (one wave), and every output (wave, cells,
# logs) goes under scratch/bootext_selftest/. Production keeps FALSE.
if(!exists("BootExt.selftest")) BootExt.selftest<- FALSE
BootExt.selftest.iters<-c(1L,2L)
# Identity replicate (see header). B is forced to 1.
if(!exists("BootExt.identity"))     BootExt.identity    <- FALSE
if(!exists("BootExt.identity.imp")) BootExt.identity.imp<- 1L
if(!exists("BootExt.identity.order")) BootExt.identity.order<- "original" # or "stacked"
# Identity / gate pass criteria (see header): exact = same machine, original
# order (relative to max(1,|est|)); se = stacked order or cross-platform
# (relative to the model SE).
if(!exists("BootExt.identity.tol")) BootExt.identity.tol<- c(exact=1e-6, se=1e-2)
# Global wave indices run by this process (NULL = all).
if(!exists("BootExt.waves"))    BootExt.waves   <- NULL
# Drop the imputations no replicate of this process draws (see MEMORY).
if(!exists("BootExt.prune.imps")) BootExt.prune.imps<- TRUE
# E3 cells (the $fit cells of this point-estimate file, under data.loc()).
if(!exists("BootExt.E3.file"))  BootExt.E3.file <- "ExplE3_m30_20261022.RData"
# E2 basis cross-check (knots must equal this point-estimate file's basis).
if(!exists("BootExt.E2.file"))  BootExt.E2.file <- "ExplE2_m30_20261022.RData"
# Graceful stop: if this file exists, the run stops before its next wave.
if(!exists("BootExt.stopfile")){
  BootExt.stopfile<-paste0(logs.loc(),"bootqueue/STOP_",
                           gsub("[^A-Za-z0-9._-]","_",Sys.info()[["nodename"]]))}
# Seed whose draws are those of the published runs (replayed, asserted).
BootExt.replay.seed<-20260818
BootExt.variants<-c("trunc","main","E1","E2","E3","E4")
# Published runs replayed, per era (the source of the reference draws).
BootExt.ref.tag<-c(era1="prod1000m30", era2="prod1000m30e2")
# Fallback wave wall time when no wave has been timed yet (deadline logic).
BootExt.wave.default.secs<-3.5*3600
BootExt.deadline.factor<-1.25

###############################################################################
# Paths
###############################################################################
# Tag class: "selftest*", "identity*" and "smoke_*" tags write ONLY under
# scratch/bootext_<class>/; every other tag is a production tag (data.loc()boot/).
BootExtTagClass<-
  function(tag=BootExt.tag){
    if(grepl("^selftest",tag)){"selftest"
    }else if(grepl("^identity",tag)){"identity"
    }else if(grepl("^smoke_",tag)){"smoke"
    }else{"production"}}
BootExtHost<-
  function(){gsub("[^A-Za-z0-9._-]","_",Sys.info()[["nodename"]])}
BootExtOutDir<-
  function(tag=BootExt.tag){
    .cls<-BootExtTagClass(tag)
    if(.cls=="production"){return(paste0(data.loc(),"boot/"))}
    .d<-file.path(getwd(),"scratch",paste0("bootext_",.cls),"")
    dir.create(.d,showWarnings=FALSE,recursive=TRUE)
    .d}
BootExtLogDir<-
  function(tag=BootExt.tag){
    .d<-if(BootExtTagClass(tag)=="production"){
      paste0(logs.loc(),"bootext/",tag,"/",BootExtHost(),"/")
    }else{paste0(BootExtOutDir(tag),"logs/",tag,"/",BootExtHost(),"/")}
    dir.create(.d,showWarnings=FALSE,recursive=TRUE)
    .d}
BootExtWaveFile<-
  function(w,tag=BootExt.tag){
    paste0(BootExtOutDir(tag),sprintf("boot_%s_wave%03d.RData",tag,w))}
BootExtStateFile<-
  function(tag=BootExt.tag){
    paste0(BootExtOutDir(tag),sprintf("boot_%s_state.RData",tag))}

###############################################################################
# Checks
###############################################################################
BootExtCheckSwitches<-
  function(){
    if(!(length(BootExt.variant)==1&&BootExt.variant %in% BootExt.variants)){
      stop("BootExt.variant must be one of ",paste(BootExt.variants,collapse=", "))}
    if(!(is.numeric(BootEras)&&length(BootEras)==1&&BootEras %in% 1:2)){
      stop("BootEras must be a single era (1 or 2): exact replay needs the ",
           "era's facility draw to follow the imputation draw directly")}
    .seed<-BootExt.seed[[paste0("era",BootEras)]]
    if(!BootExt.identity&&is.na(.seed)){
      stop("BootExt.seed for era ",BootEras," is NA (set it in the driver)")}
    stopifnot(is.numeric(BootExt.truncate),length(BootExt.truncate)==2,
              BootExt.truncate[1]>=0,BootExt.truncate[2]<=1,
              BootExt.truncate[1]<BootExt.truncate[2],
              B>=1,wave.size>=1,workers>=1,workers<=10,
              (length(BootExt.deadline)==1&&is.na(BootExt.deadline))||
                inherits(BootExt.deadline,"POSIXct"),
              is.logical(BootExt.selftest),length(BootExt.selftest)==1,
              is.logical(BootExt.identity),length(BootExt.identity)==1,
              is.null(BootExt.waves)||(is.numeric(BootExt.waves)&&length(BootExt.waves)>=1),
              is.character(BootExt.stopfile),length(BootExt.stopfile)==1,
              is.numeric(BootExt.identity.tol),
              all(c("exact","se") %in% names(BootExt.identity.tol)))
    # A test can never write under a production tag, nor a production run
    # under a test tag.
    if(BootExt.selftest!=grepl("^selftest",BootExt.tag)){
      stop("BootExt.selftest=",BootExt.selftest," but BootExt.tag=\"",
           BootExt.tag,"\" (self-test tags must start with \"selftest\")")}
    if(BootExt.identity!=grepl("^identity",BootExt.tag)){
      stop("BootExt.identity=",BootExt.identity," but BootExt.tag=\"",
           BootExt.tag,"\" (identity tags must start with \"identity\")")}
    if(BootExt.selftest&&!(BootExt.variant %in% c("trunc","main"))){
      stop("BootExt.selftest applies to \"trunc\"/\"main\" only")}
    if(BootExt.identity&&B!=1){stop("an identity run has B = 1")}
    invisible(.seed)}

# The sensitivity run's truncation rule must be the one bootstrapped here.
BootExtCheckTruncRule<-
  function(){
    if(BootExt.selftest){return("skipped (selftest: no clip)")}
    .f<-sort(list.files(data.loc(),
                        pattern="^AnalysisWorkspaceSensTrunc[0-9]{8}\\.RData$",
                        full.names=TRUE))
    if(length(.f)==0){stop("no AnalysisWorkspaceSensTrunc<date>.RData")}
    .e<-new.env(); load(.f[length(.f)],envir=.e)
    if(!isTRUE(all.equal(as.numeric(.e$IPW.truncate),
                         as.numeric(BootExt.truncate)))){
      stop("BootExt.truncate (",paste(BootExt.truncate,collapse=","),
           ") != IPW.truncate of ",basename(.f[length(.f)]),
           " (",paste(.e$IPW.truncate,collapse=","),")")}
    basename(.f[length(.f)])}

# Dropbox keeps files online-only; a 0-byte file is an unhydrated placeholder.
BootExtLoadChecked<-
  function(f,envir){
    .sz<-file.size(f)
    if(is.na(.sz)||.sz==0)
      stop("Missing or Dropbox placeholder (0 bytes, hydrate first): ",f)
    load(f,envir=envir)}

# Pass/fail of an identity or gate comparison under BootExt.identity.tol.
# mode "exact": |boot-ref| <= tol["exact"] x max(1,|ref|);
# mode "se":    |boot-ref| <= tol["se"] x se.
BootExtWithinTol<-
  function(boot,ref,se=NULL,mode=c("exact","se")){
    mode<-match.arg(mode)
    if(mode=="exact"){
      abs(boot-ref)<=BootExt.identity.tol[["exact"]]*pmax(1,abs(ref))}else{
      abs(boot-ref)<=BootExt.identity.tol[["se"]]*se}}

###############################################################################
# Reference draws of the published run being replayed
###############################################################################
# Returns, by iteration 1..B: imp, n.rows, times.drawn of era `era` from the
# newest boot_<ref.tag>_cells_*.RData. Small (B x G integers); exported to
# the workers so each replicate is checked where it is drawn.
BootExtRef<-
  function(era,B){
    .tag<-BootExt.ref.tag[[paste0("era",era)]]
    .f<-sort(list.files(paste0(data.loc(),"boot/"),
                        pattern=sprintf("^boot_%s_cells_.*\\.RData$",.tag),
                        full.names=TRUE))
    if(length(.f)==0){stop("no reference cells file for tag ",.tag)}
    .e<-new.env(); load(.f[length(.f)],envir=.e)
    .m<-.e$BootIterMeta[order(.e$BootIterMeta$iteration),]
    if(nrow(.m)<B||!identical(as.numeric(.m$iteration[1:B]),as.numeric(1:B))){
      stop("reference ",basename(.f[length(.f)])," does not cover iterations 1..",B)}
    list(tag=.tag,file=basename(.f[length(.f)]),
         imp=as.integer(.m$imp[1:B]),
         n.rows=sapply(1:B,function(.b){.e$BootDetails$draws[[.b]][[era]]$n.rows}),
         times.drawn=lapply(1:B,function(.b){
           as.integer(.e$BootDetails$draws[[.b]][[era]]$times.drawn)}))}

###############################################################################
# Streams (restated from ClusterBootstrap.R:471-477)
###############################################################################
BootExtStreams<-
  function(seed,B){
    .old.rng<-RNGkind("L'Ecuyer-CMRG")
    on.exit(RNGkind(.old.rng[1]),add=TRUE)
    set.seed(seed)
    .st<-vector("list",B)
    .s<-get(".Random.seed",envir=globalenv())
    for(.b in seq_len(B)){
      .st[[.b]]<-.s
      .s<-parallel::nextRNGStream(.s)}
    .st}

###############################################################################
# Draw of one iteration (the RNG prefix of RunOneIteration)
###############################################################################
# ClusterBootstrap.R:310 (stream), :313 (imputation draw), :316-317 (the era's
# facility resample). Single era, so nothing else consumes the stream first.
BootExtDraw<-
  function(.iter,.era,.fit.data=TRUE){
    assign(".Random.seed",BootExtStreamsList[[.iter]],envir=globalenv())
    .imp<-sample.int(N.impute,size=1)
    .rowidx<-BootRowIdx[[.era]][[.imp]]
    if(.fit.data){
      .rs<-ResampleClusters(ListTIS.3[[.era]][[.imp]],.rowidx)
      .n<-nrow(.rs$data)
    }else{
      # Dry replay: the same RNG call as ResampleClusters (:158) without
      # materialising the rows.
      .G<-length(.rowidx)
      .draw<-sample.int(.G,size=.G,replace=TRUE)
      .rs<-list(data=NULL,draw=.draw)
      .n<-sum(lengths(.rowidx)[.draw])}
    .td<-tabulate(.rs$draw,nbins=length(.rowidx))
    list(imp=.imp,rs=.rs,G=length(.rowidx),n.rows=.n,times.drawn=.td)}

# Row stacking of ResampleClusters (ClusterBootstrap.R:159-164) for a GIVEN
# draw (no RNG): same relabel to unique "B%04d" ids, same droplevels.
ResampleWithDraw<-
  function(.data,.rowidx,.draw){
    .G<-length(.rowidx)
    .picked<-.rowidx[.draw]
    .out<-.data[unlist(.picked,use.names=FALSE),,drop=FALSE]
    .out$InstituteID<-
      factor(sprintf("B%04d",rep.int(seq_len(.G),lengths(.picked))))
    .out$OnsetYear2ybin<-droplevels(.out$OnsetYear2ybin)
    list(data=.out,draw=.draw)}

# Identity "resample": every facility once, imputation .imp, no RNG.
# BootExt.identity.order "stacked": rows stacked by facility and relabelled
# exactly as a real resample (exercises ResampleClusters' row path);
# "original": the slice itself, original row order and InstituteID (the data
# the point estimates were fitted on; a pure check of the estimand code).
BootExtIdentityDraw<-
  function(.era,.imp){
    .rowidx<-BootRowIdx[[.era]][[.imp]]
    .G<-length(.rowidx)
    .rs<-if(identical(BootExt.identity.order,"original")){
      list(data=ListTIS.3[[.era]][[.imp]],draw=seq_len(.G))}else{
      ResampleWithDraw(ListTIS.3[[.era]][[.imp]],.rowidx,seq_len(.G))}
    list(imp=as.integer(.imp),rs=.rs,G=.G,n.rows=nrow(.rs$data),
         times.drawn=tabulate(.rs$draw,nbins=.G))}

BootExtDrawMatches<-
  function(.iter,.d){
    identical(.d$imp,BootExtRefDraws$imp[.iter])&&
      identical(as.numeric(.d$n.rows),as.numeric(BootExtRefDraws$n.rows[.iter]))&&
      identical(as.integer(.d$times.drawn),BootExtRefDraws$times.drawn[[.iter]])}

###############################################################################
# Truncation (restated from Analysis.R:410-455; whole block 409-462)
###############################################################################
# Analysis.R pass 1 records, per exposure group, quantile(sIPW, probs =
# IPW.truncate, names = FALSE) (default type 7) over that group's rows; pass 2
# clips the group's sIPW to [lo, hi] with pmin(pmax()). Only sIPW changes
# (PS and IPW are left as they are); AISweights are derived downstream from
# the clipped sIPW (PrepAISDataBoot), exactly as Analysis.R's PrepAISData
# reads the clipped ListTIS.3. Here the cuts are the REPLICATE's own.
TruncateSIPW<-
  function(.data,.probs){
    .cuts<-
      do.call(
        rbind,
        lapply(
          c("Yes","No"),
          function(.g){
            .w<-.data$sIPW[.data$CM_Stroke==.g]
            .q<-quantile(.w,probs=.probs,names=FALSE)
            data.frame(
              group=.g,n=length(.w),lo=.q[1],hi=.q[2],
              n.clipped.lo=sum(.w<.q[1]),
              n.clipped.hi=sum(.w>.q[2]),
              max.before=max(.w),
              stringsAsFactors=FALSE)}))
    for(.g in c("Yes","No")){
      .k<-.data$CM_Stroke==.g
      .c<-.cuts[.cuts$group==.g,]
      stopifnot(nrow(.c)==1)
      .data$sIPW[.k]<-pmin(pmax(.data$sIPW[.k],.c$lo),.c$hi)}
    list(data=.data,cuts=.cuts)}

###############################################################################
# PS refit (restated from ClusterBootstrap.R:322-356)
###############################################################################
# Returns list(row, ps): the "ps" cell row (status/convcode/message as the
# main harness) and the fit_ps_glmm() return (NULL on error). .variable is
# "PS" for the main PS ("PS:<sex>" for an E1 stratum).
BootExtFitPS<-
  function(.iter,.era,.data,.formula,.variable="PS"){
    .t0<-Sys.time()
    .ps<-
      tryCatch(
        suppressWarnings(
          fit_ps_glmm(data=.data,formula=.formula)),
        error=function(e){e})
    .ps.row<-
      data.frame(
        iteration=.iter,era=.era,pillar="ps",variable=.variable,
        rung=NA_integer_,engine="glmmTMB",
        estimate=NA_real_,std.error=NA_real_,
        convcode=NA_integer_,status="error",message="",
        secs=as.numeric(difftime(Sys.time(),.t0,units="secs")),
        stringsAsFactors=FALSE)
    if(inherits(.ps,"error")){
      .ps.row$message<-conditionMessage(.ps)
      LogLine(WorkerLogFile,
              sprintf("iter=%d era=%d pillar=ps var=%s rung=NA secs=%.1f conv=error",
                      .iter,.era,.variable,.ps.row$secs))
      return(list(row=.ps.row,ps=NULL))}
    .ps.row$convcode<-as.integer(attr(.ps,"convcode"))
    .ps.row$status<-if(.ps.row$convcode==0L){"ok"}else{"nonconv"}
    .ps.row$message<-attr(.ps,"convmessage")
    LogLine(WorkerLogFile,
            sprintf("iter=%d era=%d pillar=ps var=%s rung=NA secs=%.1f conv=%s",
                    .iter,.era,.variable,.ps.row$secs,
                    if(.ps.row$status=="ok"){"ok"}else{
                      paste0("convcode=",.ps.row$convcode)}))
    list(row=.ps.row,ps=.ps)}

###############################################################################
# Pillar loop (restated from ClusterBootstrap.R:363-418)  [trunc, main]
###############################################################################
# Same cells, engines, rungs and order as the main harness; only the weights
# in .data differ. Returns list(cells, aisobs).
FitPillarsBoot<-
  function(.iter,.era,.data){
    .cells<-list();.aisobs<-list()
    # ---- pillar 1: mechanism (ClusterBootstrap.R:364-375) ----
    .vars<-dplyr::filter(VarsMechanism.df,JTDB2004_2019)[,"Characteristics"]
    for(.v in seq_along(.vars)){
      .f<-FormulaMechanism.list[[.era]][[.v]]
      .cells[[length(.cells)+1]]<-
        FitOneCell(.iter,.era,"mechanism",.vars[.v],1L,"lm",
                   function(){lm(.f[[1]],data=.data)})
      .cells[[length(.cells)+1]]<-
        FitOneCell(.iter,.era,"mechanism",.vars[.v],2L,"glmmTMB",
                   function(){FitGlmmTMBBoot(.f[[2]],gaussian(),.data)})
      .cells[[length(.cells)+1]]<-
        FitOneCell(.iter,.era,"mechanism",.vars[.v],3L,"glmmTMB",
                   function(){FitGlmmTMBBoot(.f[[2]],poisson(link="log"),.data)})}
    # ---- pillar 2: severity (ClusterBootstrap.R:377-385) ----
    .vars<-dplyr::filter(VarsSeverity.df,JTDB2004_2019)[,"Characteristics"]
    for(.v in seq_along(.vars)){
      .f<-FormulaSeverity.list[[.era]][[.v]]
      .cells[[length(.cells)+1]]<-
        FitOneCell(.iter,.era,"severity",.vars[.v],1L,"lm",
                   function(){lm(.f[[1]],data=.data)})
      .cells[[length(.cells)+1]]<-
        FitOneCell(.iter,.era,"severity",.vars[.v],2L,"glmmTMB",
                   function(){FitGlmmTMBBoot(.f[[2]],gaussian(),.data)})}
    # ---- pillar 3: AIS (ClusterBootstrap.R:387-404) ----
    .vars<-dplyr::filter(VarsAIS.df,JTDB2004_2019)[,"Characteristics"]
    .Rs<-dplyr::filter(VarsAIS.df,JTDB2004_2019)[,"AIS.R"]
    for(.v in seq_along(.vars)){
      .ais<-PrepAISDataBoot(.data,.v)
      .aisobs[[length(.aisobs)+1]]<-
        data.frame(
          iteration=.iter,era=.era,region=.v,
          R=.Rs[.v],
          obs.levels=length(unique(.ais$AISoutcome)),
          stringsAsFactors=FALSE)
      .cells[[length(.cells)+1]]<-
        FitOneCell(.iter,.era,"ais",.vars[.v],1L,"bam-ocat",
                   function(){FitBamBoot(FormulaAIS.list[[.era]][[.v]][[1]],
                                         .Rs[.v],.ais,.weighted=FALSE)})
      .cells[[length(.cells)+1]]<-
        FitOneCell(.iter,.era,"ais",.vars[.v],2L,"bam-ocat",
                   function(){FitBamBoot(FormulaAIS.list[[.era]][[.v]][[2]],
                                         .Rs[.v],.ais,.weighted=TRUE)})}
    # ---- pillar 4: outcome (ClusterBootstrap.R:406-418) ----
    .vo<-dplyr::filter(VarsOutcome.df,JTDB2004_2019)
    for(.v in seq_len(nrow(.vo))){
      .f<-FormulaOutcome.list[[.era]][[.v]]
      .cells[[length(.cells)+1]]<-
        FitOneCell(.iter,.era,"outcome",.vo$Characteristics[.v],1L,"lm",
                   function(){lm(.f[[1]],data=.data)})
      .cells[[length(.cells)+1]]<-
        FitOneCell(.iter,.era,"outcome",.vo$Characteristics[.v],2L,"glmmTMB",
                   function(){FitGlmmTMBBoot(.f[[2]],gaussian(),.data)})
      if(.vo$RRsupported[.v]){
        .cells[[length(.cells)+1]]<-
          FitOneCell(.iter,.era,"outcome",.vo$Characteristics[.v],3L,"glmmTMB",
                     function(){FitGlmmTMBBoot(.f[[3]],poisson(link="log"),.data)})}}
    list(cells=.cells,aisobs=.aisobs)}

###############################################################################
# E-variant engines and cell layout
###############################################################################
# Cell schema of the E variants: the 12 main-harness columns plus `scale`
# and `stratum`. (era, pillar, variable, rung) is unique per iteration, so
# BootPercentileTable() works on them as it stands:
#   pillar  "E1".."E4" ("ps" for a PS row)
#   rung    2 = gaussian identity (RD / MD), 3 = poisson log (RR),
#           2 for the weighted bam cOR, NA for E2 coefficient / grid rows
#   E1 variable "<sex>:<pillar>:<var>"     E3 variable "MaxAIS<k>>=<c>"
#   E2 variable "<outcome>:coef:<term>" | "<outcome>:RD:<age>" |
#               "<outcome>:logRR:<age>"    E4 variable "<indicator>"
# The binomial MSM fit with the MSM weights in column .W (the FitPair call of
# ExploratoryAnalyses.R; FitGlmmTMBBoot reads weights = sIPW).
FitGlmmTMBBootW<-
  function(.formula,.family,.data){
    glmmTMB(
      .formula,
      family  = .family,
      weights = .W,
      data    = .data,
      control = glmmTMBControl(
        optCtrl = list(iter.max = 1000, eval.max = 1000)))}

TagCell<-
  function(.row,.scale,.stratum=NA_character_){
    .row$scale<-.scale; .row$stratum<-.stratum; .row}

ScaleRung<-function(.scale){c(RD=2L,MD=2L,RR=3L,cOR=2L)[[.scale]]}
ScaleFamily<-
  function(.scale){
    switch(.scale,RD=gaussian(),MD=gaussian(),RR=poisson(link="log"))}

# One glmmTMB fit whose result is SEVERAL rows (E2): `.extract(fit)` returns
# data.frame(variable, estimate, std.error, scale). Recorded like FitOneCell:
# a hard error or non-convergence becomes rows with that status, one
# worker-log line per fit.
FitMultiCell<-
  function(.iter,.era,.pillar,.label,.engine,.fitfun,.extract,.variables){
    .t0<-Sys.time()
    .res<-
      tryCatch({
        .fit<-suppressWarnings(.fitfun())
        list(ok=TRUE,cv=BootConv(.fit,.engine),ex=.extract(.fit))},
        error=function(e){list(ok=FALSE,msg=conditionMessage(e))})
    .secs<-as.numeric(difftime(Sys.time(),.t0,units="secs"))
    if(.res$ok){
      .ex<-.res$ex
      .rows<-data.frame(
        iteration=.iter,era=.era,pillar=.pillar,variable=.ex$variable,
        rung=NA_integer_,engine=.engine,
        estimate=.ex$estimate,std.error=.ex$std.error,
        convcode=.res$cv$convcode,status=if(.res$cv$ok){"ok"}else{"nonconv"},
        message=.res$cv$message,secs=.secs,stringsAsFactors=FALSE)
      .rows$scale<-.ex$scale
    }else{
      .rows<-data.frame(
        iteration=.iter,era=.era,pillar=.pillar,variable=.variables$variable,
        rung=NA_integer_,engine=.engine,estimate=NA_real_,std.error=NA_real_,
        convcode=NA_integer_,status="error",message=.res$msg,secs=.secs,
        stringsAsFactors=FALSE)
      .rows$scale<-.variables$scale}
    .rows$stratum<-NA_character_
    LogLine(
      WorkerLogFile,
      sprintf("iter=%d era=%d pillar=%s var=%s rung=NA secs=%.1f conv=%s",
              .iter,.era,.pillar,.label,.secs,
              if(!.res$ok){"error"}else if(.res$cv$ok){"ok"}else{
                paste0("convcode=",.res$cv$convcode)}))
    list(rows=.rows,fit.extra=if(.res$ok){.res$ex}else{NULL})}

# ---- E1: sex strata (ExploratoryAnalyses.R E1, TaskE1PS / TaskE1) ----------
FitE1Boot<-
  function(.iter,.era,.data){
    .cells<-list();.aisobs<-list();.diag<-list();.sipw<-list()
    for(.sex in c("Male","Female")){
      .s<-E1StratumData(.data,.sex,CovFixn(.era))
      .ps<-BootExtFitPS(.iter,.era,.s$d,stats::as.formula(E1PSFormula(.era,.s$covs)),
                        paste0("PS:",.sex))
      .cells[[length(.cells)+1]]<-TagCell(.ps$row,"PS",.sex)
      .diag[[length(.diag)+1]]<-
        data.frame(iteration=.iter,era=.era,sex=.sex,n=nrow(.s$d),
                   n.stroke=sum(.s$d$CM_Stroke=="Yes"),
                   convcode=.ps$row$convcode,status=.ps$row$status,
                   dropped=paste(.s$const,collapse=","),stringsAsFactors=FALSE)
      if(is.null(.ps$ps)){next}
      .d<-.s$d; .d$sIPW<-sIPWof(.ps$ps$PS,.d$CM_Stroke)
      .sipw[[.sex]]<-setNames(as.numeric(summary(.d$sIPW)),
                              c("min","q1","median","mean","q3","max"))
      .rhs<-E1AdjRhs(.era,.s$covs)
      for(.i in seq_len(nrow(E1.outcomes.boot))){
        .o<-E1.outcomes.boot[.i,]
        .var<-paste0(.sex,":",.o$pillar,":",.o$var)
        if(.o$scale=="cOR"){
          .k<-as.integer(sub("MaxAIS","",.o$var))
          .lev<-LevelsAIS.list[[.k]]
          .d$AISoutcome<-as.integer(factor(.d[[.o$var]],levels=.lev))
          .d$AISweights<-.d$sIPW/mean(.d$sIPW)
          .aisobs[[length(.aisobs)+1]]<-
            data.frame(iteration=.iter,era=.era,region=.k,R=length(.lev),
                       obs.levels=length(unique(.d$AISoutcome)),stratum=.sex,
                       stringsAsFactors=FALSE)
          .f<-stats::as.formula(paste0("AISoutcome ~ ",.rhs," + s(InstituteID,bs=\"re\")"))
          .cells[[length(.cells)+1]]<-TagCell(
            FitOneCell(.iter,.era,"E1",.var,2L,"bam-ocat",
                       function(){FitBamBoot(.f,length(.lev),.d,.weighted=TRUE)}),
            "cOR",.sex)
        }else{
          .f<-stats::as.formula(paste0(.o$response," ~ ",.rhs," + (1|InstituteID)"))
          .fam<-ScaleFamily(.o$scale)
          .cells[[length(.cells)+1]]<-TagCell(
            FitOneCell(.iter,.era,"E1",.var,ScaleRung(.o$scale),"glmmTMB",
                       function(){FitGlmmTMBBoot(.f,.fam,.d)}),
            .o$scale,.sex)}}
      rm(.d,.s);gc(verbose=FALSE)}
    list(cells=.cells,aisobs=.aisobs,sipw=.sipw,
         extra=list(strata=do.call(rbind,.diag)))}

# ---- E2: continuous-age MSM (ExploratoryAnalyses.R E2) ----------------------
FitE2Boot<-
  function(.iter,.era,.data){
    .data$femur_any<-E4.ind.boot[[.era]]$femur_any[.data$CanonRow]
    .d<-cbind(.data,E2Basis(.data$Age,E2.basis.boot))
    .num<-tryCatch(
      suppressWarnings(glm(I(CM_Stroke=="Yes") ~ AgeB1 + AgeB2 + AgeB3,
                           data=.d,family=binomial())),
      error=function(e){e})
    .cells<-list();.vc<-list()
    if(inherits(.num,"error")){
      .cells[[1]]<-
        data.frame(iteration=.iter,era=.era,pillar="E2",variable="SW:numerator",
                   rung=NA_integer_,engine="glm",estimate=NA_real_,std.error=NA_real_,
                   convcode=NA_integer_,status="error",message=conditionMessage(.num),
                   secs=NA_real_,scale="SW",stratum=NA_character_,stringsAsFactors=FALSE)
      return(list(cells=.cells,aisobs=list(),extra=NULL))}
    .pn<-fitted(.num)
    .A<-.d$CM_Stroke=="Yes"
    .d$.W<-ifelse(.A,.pn/.d$PS,(1-.pn)/(1-.d$PS))
    .sw<-data.frame(iteration=.iter,era=.era,group=c("Yes","No"),
                    mean=c(mean(.d$.W[.A]),mean(.d$.W[!.A])),
                    max=c(max(.d$.W[.A]),max(.d$.W[!.A])),
                    num.converged=isTRUE(.num$converged))
    rm(.num,.pn)
    .lev<-levels(.d$CM_Stroke)
    for(.i in seq_len(nrow(E2.outcomes))){
      .o<-E2.outcomes[.i,]
      .f<-stats::as.formula(paste0(.o$response," ~ ",E2.rhs," + (1|InstituteID)"))
      .terms<-c("(Intercept)","CM_StrokeYes",paste0("AgeB",1:3),
                paste0("CM_StrokeYes:AgeB",1:3))
      .vars<-rbind(
        data.frame(variable=paste0(.o$outcome,":coef:",.terms),scale="coef"),
        data.frame(variable=paste0(.o$outcome,":RD:",E2.grid),scale="RD"),
        data.frame(variable=paste0(.o$outcome,":logRR:",E2.grid),scale="logRR"))
      .r<-FitMultiCell(
        .iter,.era,"E2",.o$outcome,"glmmTMB",
        function(){FitGlmmTMBBootW(.f,binomial(link="logit"),.d)},
        function(.fit){
          .b<-glmmTMB::fixef(.fit)$cond
          .V<-as.matrix(stats::vcov(.fit)$cond)
          .g<-E2Grid(.b,.V,.lev,E2.basis.boot)
          list(variable=c(paste0(.o$outcome,":coef:",names(.b)),
                          paste0(.o$outcome,":RD:",.g$age),
                          paste0(.o$outcome,":logRR:",.g$age)),
               estimate=c(unname(.b),.g$RD,.g$logRR),
               std.error=c(sqrt(diag(.V)),.g$RD.se,.g$logRR.se),
               scale=c(rep("coef",length(.b)),rep("RD",nrow(.g)),rep("logRR",nrow(.g))),
               V=.V,
               V.int=.V[grep("^CM_StrokeYes:",names(.b)),grep("^CM_StrokeYes:",names(.b)),
                        drop=FALSE])},
        .vars)
      .cells[[length(.cells)+1]]<-.r$rows
      .vc[[.o$outcome]]<-if(is.null(.r$fit.extra)){NULL}else{
        list(V=.r$fit.extra$V,V.int=.r$fit.extra$V.int)}}
    list(cells=.cells,aisobs=list(),extra=list(sw=.sw,vcov=.vc))}

# ---- E3: cutpoint binaries, RD only (ExploratoryAnalyses.R E3) --------------
FitE3Boot<-
  function(.iter,.era,.data){
    .cells<-list()
    .rhs<-AdjRhs(.era)
    .cc<-E3.cells.boot[E3.cells.boot$era==.era,]
    for(.i in seq_len(nrow(.cc))){
      .k<-.cc$region[.i]; .c<-.cc$cut[.i]
      .f<-stats::as.formula(paste0(E3Response(.k,.c)," ~ ",.rhs," + (1|InstituteID)"))
      .cells[[length(.cells)+1]]<-TagCell(
        FitOneCell(.iter,.era,"E3",sprintf("MaxAIS%d>=%d",.k,.c),2L,"glmmTMB",
                   function(){FitGlmmTMBBoot(.f,gaussian(),.data)}),
        "RD")}
    list(cells=.cells,aisobs=list(),extra=NULL)}

# ---- E4: injury-site indicators, full population (ExploratoryAnalyses.R E4) -
FitE4Boot<-
  function(.iter,.era,.data){
    .cats<-E4FitCats("all")
    for(.k in .cats){.data[[.k]]<-E4.ind.boot[[.era]][[.k]][.data$CanonRow]}
    .rhs<-AdjRhs(.era)
    .cells<-list()
    for(.k in .cats){
      for(.sc in c("RD","RR")){
        .f<-stats::as.formula(paste0("as.numeric(",.k,") ~ ",.rhs," + (1|InstituteID)"))
        .fam<-ScaleFamily(.sc)
        .cells[[length(.cells)+1]]<-TagCell(
          FitOneCell(.iter,.era,"E4",.k,ScaleRung(.sc),"glmmTMB",
                     function(){FitGlmmTMBBoot(.f,.fam,.data)}),
          .sc)}}
    .A<-.data$CM_Stroke=="Yes"
    .prop<-do.call(rbind,lapply(c("Yes","No"),function(.g){
      .s<-if(.g=="Yes"){.A}else{!.A}
      data.frame(iteration=.iter,era=.era,CM_Stroke=.g,cat=.cats,
                 n=sapply(.cats,function(.k){sum(.data[[.k]][.s])}),
                 prop.weighted=sapply(.cats,function(.k){
                   sum(.data$sIPW[.s]*.data[[.k]][.s])/sum(.data$sIPW[.s])}),
                 row.names=NULL)}))
    list(cells=.cells,aisobs=list(),extra=list(proportions=.prop))}

###############################################################################
# One iteration (runs inside one worker)
###############################################################################
# Mirrors RunOneIteration (ClusterBootstrap.R:306-426) for ONE era. "trunc"
# and "main" are its pillar loop (with the replicate's clip for "trunc");
# E2/E3/E4 refit the main PS and then fit their own cells; E1 refits a PS per
# sex stratum instead. The variant, era and identity flag default to the
# globals, so a test driver can run several variants in one session.
RunOneIterationExt<-
  function(.iter,.variant=BootExt.variant,.era=BootEras,.identity=BootExt.identity){
    .t.iter<-Sys.time()
    .dr<-if(.identity){BootExtIdentityDraw(.era,BootExt.identity.imp)}else{
      BootExtDraw(.iter,.era,.fit.data=TRUE)}
    if(!.identity&&BootExtReplay&&!BootExtDrawMatches(.iter,.dr)){
      stop(sprintf("REPLAY MISMATCH iter=%d era=%d (imp %d vs ref %d)",
                   .iter,.era,.dr$imp,BootExtRefDraws$imp[.iter]))}
    .imp<-.dr$imp
    .data<-.dr$rs$data
    .cells<-list();.sipw<-list();.cuts<-NULL;.aisobs<-list();.extra<-NULL
    .draws<-list()
    .draws[[.era]]<-list(G=.dr$G,n.rows=.dr$n.rows,times.drawn=.dr$times.drawn)
    if(.variant=="E1"){
      .p<-FitE1Boot(.iter,.era,.data)
      .cells<-.p$cells; .aisobs<-.p$aisobs; .extra<-.p$extra
      .sipw[[.era]]<-list(imp=.imp,strata=.p$sipw)
    }else{
      # ---- main PS refit (ClusterBootstrap.R:322-356) ----
      .ps<-BootExtFitPS(.iter,.era,.data,formula_ps.list[[.era]],"PS")
      .cells[[1]]<-
        if(.variant %in% c("trunc","main")){.ps$row}else{TagCell(.ps$row,"PS")}
      if(!is.null(.ps$ps)){
        # sIPW exactly as the main harness, then ("trunc") the replicate's clip.
        .data<-AddBootWeights(.data,.ps$ps)
        .before<-summary(.data$sIPW)
        if(.variant=="trunc"){
          # Self-test: identity (no clip), so the cells reproduce prod1000m30.
          .tr<-if(BootExt.selftest){list(data=.data,cuts=NULL)}else{
            TruncateSIPW(.data,BootExt.truncate)}
          .data<-.tr$data
          .cuts<-if(is.null(.tr$cuts)){NULL}else{
            cbind(iteration=.iter,era=.era,imp=.imp,.tr$cuts)}}
        .sipw[[.era]]<-
          list(imp=.imp,
               before=setNames(as.numeric(.before),
                               c("min","q1","median","mean","q3","max")),
               after=setNames(as.numeric(summary(.data$sIPW)),
                              c("min","q1","median","mean","q3","max")))
        .p<-switch(.variant,
                   trunc=FitPillarsBoot(.iter,.era,.data),
                   main =FitPillarsBoot(.iter,.era,.data),
                   E2   =FitE2Boot(.iter,.era,.data),
                   E3   =FitE3Boot(.iter,.era,.data),
                   E4   =FitE4Boot(.iter,.era,.data))
        .cells<-c(.cells,.p$cells)
        .aisobs<-.p$aisobs; .extra<-.p$extra}}
    rm(.dr,.data);gc(verbose=FALSE)
    list(
      iteration=.iter,imp=.imp,variant=.variant,identity=.identity,
      cells=do.call(rbind,.cells),
      draws=.draws,sipw=.sipw,cuts=.cuts,
      ais.obs=if(length(.aisobs)){do.call(rbind,.aisobs)}else{NULL},
      extra=.extra,
      secs=as.numeric(difftime(Sys.time(),.t.iter,units="secs")),
      vmhwm.kb=WorkerVmHWM())}

###############################################################################
# State
###############################################################################
# Checkpoint file Analysis.R loads (its first top-level load()), unless given.
BootExtCheckpointFile<-
  function(checkpoint=NULL){
    if(!is.null(checkpoint)){return(checkpoint)}
    for(.e in as.list(parse("Analysis.R",keep.source=FALSE))){
      if(is.call(.e)&&identical(.e[[1]],quote(load))){
        return(eval(.e[[2]],envir=globalenv()))}}
    stop("no top-level load() in Analysis.R")}

# Inputs of the E variants that BuildBootState() does not keep (it drops
# ListTIS.0/1/2): the canonical row of every ListTIS.3 row (E2, E4), the E4
# indicators by canonical row (E2 femur_any, E4) and the E2 basis knots (from
# the naive Age > 15 of both eras, as ExploratoryAnalyses.R). Read from the
# same checkpoint, before BuildBootState().
BootExtPreload<-
  function(variant,checkpoint=NULL){
    .out<-list(canon=NULL,age=NULL,E4.ind=NULL,E2.basis=NULL)
    if(!(variant %in% c("E2","E4"))){return(.out)}
    .ck<-new.env()
    BootExtLoadChecked(BootExtCheckpointFile(checkpoint),.ck)
    # ListTIS.3 = filter(ListTIS.2-mutated, (Age > 15) %in% T), order kept.
    .out$canon<-lapply(1:2,function(.e){lapply(seq_len(.ck$N.impute),function(.j){
      which((.ck$ListTIS.2[[.e]][[.j]]$Age>15) %in% TRUE)})})
    .out$age<-lapply(1:2,function(.e){lapply(seq_len(.ck$N.impute),function(.j){
      .ck$ListTIS.2[[.e]][[.j]]$Age[.out$canon[[.e]][[.j]]]})})
    .e4<-E4BuildIndicators(.ck$ListTIS.0,loader=BootExtLoadChecked)
    .out$E4.ind<-lapply(.e4$ind,function(.x){.x[,c("CanonRow","HasCode",E4FitCats("all"))]})
    .naive<-lapply(1:2,function(.e){
      .a<-.ck$ListTIS.1[[.e]]$Age; .a[(.a>15) %in% TRUE]})
    .out$E2.basis<-E2BuildBasis(c(.naive[[1]],.naive[[2]]))
    rm(.ck);invisible(gc())
    .out}

# BuildBootState() (ClusterBootstrap.R:107-143) loads the MI checkpoint and the
# Analysis.R objects; the era not being run is then emptied (kept as a
# length-N.impute list of NULLs so indices are unchanged) to halve the
# per-worker export. Variant inputs, streams and reference draws are set as
# globals.
BuildBootExtState<-
  function(checkpoint=NULL){
    .seed<-BootExtCheckSwitches()
    .pre<-BootExtPreload(BootExt.variant,checkpoint)
    BuildBootState(checkpoint=checkpoint)
    for(.e in setdiff(seq_along(ListTIS.3),BootEras)){
      ListTIS.3[[.e]]<<-vector("list",N.impute)
      BootRowIdx[[.e]]<<-vector("list",N.impute)}
    invisible(gc())
    BootExtSetVariantInputs(BootExt.variant,BootEras,.pre)
    BootExtReplay<<-(!BootExt.identity)&&identical(as.numeric(.seed),BootExt.replay.seed)
    BootExtStreamsList<<-if(BootExt.identity){NULL}else{BootExtStreams(.seed,B)}
    BootExtRefDraws<<-if(BootExtReplay){BootExtRef(BootEras,B)}else{NULL}
    invisible(NULL)}

# Variant inputs as globals (NULL when the variant does not use them, so the
# worker export list is fixed). eras: the eras whose ListTIS.3 slices get the
# CanonRow column (E2, E4); asserted row-by-row on Age.
BootExtSetVariantInputs<-
  function(variant,eras,pre){
    E1.outcomes.boot<<-NULL; E2.basis.boot<<-NULL; E3.cells.boot<<-NULL
    E4.ind.boot<<-NULL
    if(variant=="E1"){
      E1.outcomes.boot<<-E1BuildOutcomes(VarsMechanism.df,VarsSeverity.df,VarsOutcome.df)}
    if(variant=="E3"){
      .e<-new.env(); BootExtLoadChecked(paste0(data.loc(),BootExt.E3.file),.e)
      .c<-.e$ExplE3$cells
      E3.cells.boot<<-.c[.c$fit&.c$era %in% eras,c("era","region","cut")]}
    if(variant %in% c("E2","E4")){
      for(.e in eras){
        for(.j in seq_len(N.impute)){
          if(is.null(ListTIS.3[[.e]][[.j]])){next}
          stopifnot(nrow(ListTIS.3[[.e]][[.j]])==length(pre$canon[[.e]][[.j]]),
                    identical(as.numeric(ListTIS.3[[.e]][[.j]]$Age),
                              as.numeric(pre$age[[.e]][[.j]])))
          ListTIS.3[[.e]][[.j]]$CanonRow<<-pre$canon[[.e]][[.j]]}}
      E4.ind.boot<<-pre$E4.ind
      E2.basis.boot<<-pre$E2.basis
      .f<-paste0(data.loc(),BootExt.E2.file)
      if(variant=="E2"&&!is.na(file.size(.f))&&file.size(.f)>0){
        .e<-new.env(); load(.f,envir=.e)
        if(!isTRUE(all.equal(.e$ExplE2$basis,E2.basis.boot,tolerance=0))){
          stop("E2 basis differs from ",BootExt.E2.file)}}}
    invisible(NULL)}

# Imputations drawn by the given iterations (dry draws; no data touched).
BootExtNeededImps<-
  function(iters){
    if(BootExt.identity){return(as.integer(BootExt.identity.imp))}
    sort(unique(vapply(iters,function(.b){BootExtDraw(.b,BootEras,.fit.data=FALSE)$imp},
                       integer(1))))}

# Drop (set to NULL, indices kept) the ListTIS.3 slices of the run's era that
# no iteration in `iters` draws. BootRowIdx stays complete (the draws need it).
BootExtPruneImps<-
  function(iters){
    .need<-BootExtNeededImps(iters)
    # A slice pruned by an earlier call in the same session cannot come back.
    if(any(vapply(.need,function(.j){is.null(ListTIS.3[[BootEras]][[.j]])},logical(1)))){
      stop("imputation slice(s) needed but already pruned in this session; ",
           "rebuild the state (BuildBootExtState) or set BootExt.prune.imps<-FALSE")}
    for(.j in setdiff(seq_len(N.impute),.need)){ListTIS.3[[BootEras]][.j]<<-list(NULL)}
    invisible(gc())
    .need}

###############################################################################
# Dry replay: resampling only, no fits, all B replicates (master process)
###############################################################################
# Needs BootRowIdx, N.impute and the streams -- not the data rows. Returns one
# row per iteration and stops nothing; the caller reports the tally.
RunDryReplay<-
  function(){
    stopifnot(BootExtReplay)
    do.call(
      rbind,
      lapply(seq_len(B),function(.b){
        .d<-BootExtDraw(.b,BootEras,.fit.data=FALSE)
        data.frame(
          iteration=.b,imp=.d$imp,imp.ref=BootExtRefDraws$imp[.b],
          n.rows=.d$n.rows,n.rows.ref=BootExtRefDraws$n.rows[.b],
          td.equal=identical(as.integer(.d$times.drawn),
                             BootExtRefDraws$times.drawn[[.b]]),
          match=BootExtDrawMatches(.b,.d))}))}

###############################################################################
# Waves
###############################################################################
BootExtAllWaves<-
  function(){
    if(BootExt.selftest){return(list(BootExt.selftest.iters))}
    if(BootExt.identity){return(list(1L))}
    split(seq_len(B),ceiling(seq_len(B)/wave.size))}

# Combined cells file from the wave files of `tag` (all of them must exist):
# the same objects as the main harness (+ BootExtCuts, BootExtExtra,
# BootExtMeta), so BootPercentileTable()/CombineBootRuns() consume it
# unchanged. Usable on its own after a sharded run.
BootExtAssembleCells<-
  function(tag=BootExt.tag,n.waves=length(BootExtAllWaves()),meta=NULL){
    .files<-sapply(seq_len(n.waves),BootExtWaveFile,tag=tag)
    .miss<-which(!file.exists(.files))
    if(length(.miss)){
      stop("cannot assemble ",tag,": missing wave(s) ",paste(.miss,collapse=","))}
    .all<-list()
    for(.f in .files){
      .e<-new.env(); load(.f,envir=.e)
      for(.r in .e$.res){.all[[length(.all)+1]]<-.r}}
    .all<-.all[order(sapply(.all,function(.r){.r$iteration}))]
    BootCells<-do.call(rbind,lapply(.all,function(.r){.r$cells}))
    BootIterMeta<-
      do.call(rbind,lapply(.all,function(.r){
        data.frame(
          iteration=.r$iteration,imp=.r$imp,secs=.r$secs,vmhwm.kb=.r$vmhwm.kb,
          G.era1=BootDrawField(.r$draws,1L,"G"),
          n.era1=BootDrawField(.r$draws,1L,"n.rows"),
          G.era2=BootDrawField(.r$draws,2L,"G"),
          n.era2=BootDrawField(.r$draws,2L,"n.rows"),
          stringsAsFactors=FALSE)}))
    BootDetails<-
      list(draws=lapply(.all,function(.r){.r$draws}),
           sipw=lapply(.all,function(.r){.r$sipw}),
           ais.obs=do.call(rbind,lapply(.all,function(.r){.r$ais.obs})))
    BootExtCuts<-do.call(rbind,lapply(.all,function(.r){.r$cuts}))
    BootExtExtra<-lapply(.all,function(.r){.r$extra})
    BootExtMeta<-meta
    .e<-new.env(); load(.files[1],envir=.e)
    seed<-.e$.seed.used;tag<-tag
    .out<-paste0(BootExtOutDir(tag),
                 sprintf("boot_%s_cells_%s.RData",tag,format(Sys.Date(),"%Y%m%d")))
    save(BootCells,BootIterMeta,BootDetails,BootExtCuts,BootExtExtra,BootExtMeta,
         seed,tag,file=.out)
    invisible(.out)}

###############################################################################
# Driver: waves, deadline, resume, shards (restated from ClusterBootstrap.R:459-591)
###############################################################################
# start.wave: as in the main harness (waves < start.wave are reloaded, not
# refitted); "auto" = first wave of this process's set whose file is missing.
# Only the waves in BootExt.waves (NULL = all) are run or reloaded.
# DEADLINE (only when BootExt.deadline is a POSIXct): before starting a fresh
# wave, if now + 1.25 x (median wall time of the waves timed so far, or
# 3.5 h) exceeds the deadline, the state file is written, a DEADLINE line is
# logged, and the function returns status "deadline" (the driver then quits
# with status 0). Wave wall times are stored in each wave file, so a resumed
# process uses the earlier timings too.
# STOPFILE: before each fresh wave (and before the deadline check), if
# BootExt.stopfile exists, a STOPFILE line is logged and the function returns
# status "stopfile" without writing the cells file (the tag is unfinished).
RunClusterBootstrapExt<-
  function(start.wave="auto"){
    BootExtCheckSwitches()
    .seed<-BootExt.seed[[paste0("era",BootEras)]]
    .log.dir<-BootExtLogDir()
    .fail.file<-paste0(.log.dir,"boot_failures.csv")
    .prog.file<-paste0(.log.dir,"boot_progress.txt")
    if(!file.exists(.fail.file)){
      cat("iteration,era,pillar,variable,rung,engine,convcode,message\n",
          file=.fail.file)}
    .waves<-BootExtAllWaves()
    .sel<-if(is.null(BootExt.waves)){seq_along(.waves)}else{
      sort(unique(as.integer(BootExt.waves)))}
    if(!all(.sel %in% seq_along(.waves))){
      stop("BootExt.waves outside 1..",length(.waves))}
    .has.deadline<-inherits(BootExt.deadline,"POSIXct")
    if(identical(start.wave,"auto")){
      .have<-file.exists(sapply(.sel,BootExtWaveFile))
      start.wave<-if(all(.have)){max(.sel)+1L}else{.sel[which(!.have)[1]]}}
    .fresh.waves<-.sel[.sel>=start.wave]
    .wave.secs<-numeric(0)
    for(.w in .sel[.sel<start.wave]){
      .e<-new.env(); load(BootExtWaveFile(.w),envir=.e)
      if(!is.null(.e$.wave.wall)){.wave.secs<-c(.wave.secs,.e$.wave.wall)}}
    LogLine(.prog.file,
            sprintf(paste("run start tag=%s variant=%s era=%d B=%d workers=%d",
                          "wave.size=%d seed=%s stream=%s waves=%s start.wave=%d",
                          "deadline=%s host=%s"),
                    BootExt.tag,BootExt.variant,BootEras,B,workers,wave.size,
                    if(BootExt.identity){"none"}else{format(.seed)},
                    if(BootExt.identity){"identity (no resampling)"}else if(BootExtReplay){
                      paste0("replay of ",BootExtRefDraws$tag)}else{"independent stream"},
                    if(is.null(BootExt.waves)){"all"}else{paste(range(.sel),collapse="-")},
                    start.wave,
                    if(.has.deadline){format(BootExt.deadline,"%Y-%m-%d %H:%M %Z")}else{"none"},
                    BootExtHost()))
    # Drop the imputations no fresh iteration draws, BEFORE the export.
    if(BootExt.prune.imps&&length(.fresh.waves)){
      .need<-BootExtPruneImps(unlist(.waves[.fresh.waves]))
      LogLine(.prog.file,sprintf("export: %d of %d imputation slice(s) kept (%s)",
                                 length(.need),N.impute,paste(.need,collapse=",")))}
    # Workers start LAZILY, once the first deadline check has passed, so a
    # deadline stop (fresh or on resume) never builds or exports to a cluster.
    cl<-NULL
    on.exit(if(!is.null(cl)){stopCluster(cl)},add=TRUE)
    .start.cluster<-function(){
      .cl<-makeCluster(workers,setup_strategy="sequential")
      clusterEvalQ(
        .cl,
        {
          RhpcBLASctl::blas_set_num_threads(1)
          RhpcBLASctl::omp_set_num_threads(1)
          library(glmmTMB)
          library(splines)
          library(mgcv)
          library(dplyr)})
      clusterExport(.cl,varlist=BootExtExportList())
      clusterExport(.cl,varlist=".log.dir",envir=parent.env(environment()))
      invisible(
        clusterApply(
          .cl,seq_len(workers),
          function(.i){
            WorkerID<<-.i
            WorkerLogFile<<-paste0(.log.dir,"boot_worker_",.i,".log")
            LogLine(WorkerLogFile,sprintf("worker %d start pid=%d",.i,Sys.getpid()))
            invisible(NULL)}))
      .cl}
    .t.run<-Sys.time();.done<-0;.done.fresh<-0
    .n.sel<-length(unlist(.waves[.sel]))
    .status<-"complete"
    for(.w in .sel){
      .wave.file<-BootExtWaveFile(.w)
      .fresh<-(.w>=start.wave)
      if(.fresh){
        if(file.exists(BootExt.stopfile)){
          LogLine(.prog.file,
                  sprintf(paste("STOPFILE before wave %d: %s exists; %d/%d waves done;",
                                "resume with start.wave=\"auto\" after deleting it"),
                          .w,BootExt.stopfile,sum(.sel<.w),length(.sel)))
          .status<-"stopfile"
          break}
        if(.has.deadline){
          .med<-if(length(.wave.secs)){median(.wave.secs)}else{
            BootExt.wave.default.secs}
          .need<-BootExt.deadline.factor*.med
          if(Sys.time()+.need>BootExt.deadline){
            save(.w,.wave.secs,BootExt.tag,BootExt.variant,BootEras,B,wave.size,
                 file=BootExtStateFile())
            LogLine(.prog.file,
                    sprintf(paste("DEADLINE STOP before wave %d: now + %.2f h",
                                  "(1.25 x %s %.2f h) > %s; %d/%d waves done;",
                                  "resume with start.wave=%d (or \"auto\")"),
                            .w,.need/3600,
                            if(length(.wave.secs)){"median"}else{"default"},
                            .med/3600,format(BootExt.deadline,"%Y-%m-%d %H:%M %Z"),
                            sum(.sel<.w),length(.sel),.w))
            .status<-"deadline"
            break}}
        if(is.null(cl)){cl<-.start.cluster()}
        .t.wave<-Sys.time()
        .res<-parLapply(cl,.waves[[.w]],RunOneIterationExt)
        .wave.wall<-as.numeric(difftime(Sys.time(),.t.wave,units="secs"))
        .wave.iters<-.waves[[.w]]
        .seed.used<-.seed;tag<-BootExt.tag;.host<-BootExtHost()
        .variant<-BootExt.variant
        save(.res,.wave.iters,.wave.wall,.seed.used,tag,.host,.variant,file=.wave.file)
        .wave.secs<-c(.wave.secs,.wave.wall)
        LogLine(.prog.file,sprintf("wave %d done wall=%.1fs",.w,.wave.wall))
      }else{
        load(.wave.file)}
      for(.r in .res){
        .done<-.done+1
        if(!.fresh){next}
        .done.fresh<-.done.fresh+1
        .rate<-as.numeric(difftime(Sys.time(),.t.run,units="secs"))/.done.fresh
        .rem<-(.n.sel-.done)*.rate
        LogLine(.prog.file,
                sprintf("iter=%d elapsed=%.1fs done=%d/%d eta=%s (+%.1fh)",
                        .r$iteration,.r$secs,.done,.n.sel,
                        format(Sys.time()+.rem,"%Y-%m-%dT%H:%MZ",tz="UTC"),
                        .rem/3600))
        .fail<-.r$cells[.r$cells$status!="ok",,drop=FALSE]
        if(nrow(.fail)>0){
          write.table(
            .fail[,c("iteration","era","pillar","variable",
                     "rung","engine","convcode","message")],
            file=.fail.file,append=TRUE,sep=",",
            row.names=FALSE,col.names=FALSE,qmethod="double")}}}
    if(.status %in% c("deadline","stopfile")){
      return(invisible(list(status=.status,next.wave=.w)))}
    .elapsed<-as.numeric(difftime(Sys.time(),.t.run,units="secs"))
    LogLine(.prog.file,
            sprintf("run end tag=%s B=%d waves=%d elapsed=%.1fs (%.1f s/iter effective)",
                    BootExt.tag,B,length(.sel),.elapsed,.elapsed/max(.done.fresh,1)))
    .meta<-
      list(build.token="TIS-BOOTEXT-LAUNCH-MAC-20261103-M3",variant=BootExt.variant,
           era=BootEras,seed=.seed,identity=BootExt.identity,
           identity.imp=if(BootExt.identity){BootExt.identity.imp}else{NA},
           identity.order=if(BootExt.identity){BootExt.identity.order}else{NA},
           stream=if(BootExt.identity){"identity"}else if(BootExtReplay){"replay"}else{
             "independent"},
           truncate=if(BootExt.variant=="trunc"){BootExt.truncate}else{NULL},
           replay.ref=if(BootExtReplay){BootExtRefDraws[c("tag","file")]}else{NULL})
    .all.files<-file.exists(sapply(seq_along(.waves),BootExtWaveFile))
    if(!all(.all.files)){
      LogLine(.prog.file,
              sprintf(paste("shard done (waves %s); combined cells NOT written:",
                            "%d wave file(s) missing; run BootExtAssembleCells(\"%s\")",
                            "once all wave files are in %s"),
                      paste(range(.sel),collapse="-"),sum(!.all.files),BootExt.tag,
                      BootExtOutDir()))
      return(invisible(list(status="shard")))}
    .f<-BootExtAssembleCells(BootExt.tag,length(.waves),meta=.meta)
    LogLine(.prog.file,sprintf("cells written: %s",basename(.f)))
    invisible(list(status="complete",cells.file=.f))}

# Everything a worker needs (fixed list; variant inputs are NULL when unused).
BootExtExportList<-
  function(){
    c("ListTIS.3","BootRowIdx","N.impute","BootEras",
      "formula_ps.list","fit_ps_glmm","cov.list",
      "VarsMechanism.df","FormulaMechanism.list",
      "VarsSeverity.df","FormulaSeverity.list",
      "VarsAIS.df","LevelsAIS.list","FormulaAIS.list",
      "VarsOutcome.df","FormulaOutcome.list",
      "ResampleClusters","AddBootWeights","PrepAISDataBoot",
      "FitGlmmTMBBoot","FitBamBoot","BootConv","BootEst","FitOneCell",
      "WorkerVmHWM","DriveLetter","data.loc","logs.loc","LogLine",
      "BootExtStreamsList","BootExtRefDraws","BootExtReplay",
      "BootExt.truncate","BootExt.selftest","BootExt.variant",
      "BootExt.identity","BootExt.identity.imp","BootExt.identity.order",
      "BootExt.identity.tol",
      "BootExtDraw","BootExtDrawMatches","BootExtIdentityDraw","ResampleWithDraw",
      "TruncateSIPW","BootExtFitPS","FitPillarsBoot","RunOneIterationExt",
      "FitGlmmTMBBootW","TagCell","ScaleRung","ScaleFamily","FitMultiCell",
      "FitE1Boot","FitE2Boot","FitE3Boot","FitE4Boot",
      "Rhs","CovFixc","CovFixn","AdjRhs","sIPWof",
      "E1StratumData","E1PSFormula","E1AdjRhs",
      "E2Basis","E2Grid","E2.grid","E2.outcomes","E2.rhs",
      "E3Response","E4FitCats","E4.cats","E4.unknown",
      "E1.outcomes.boot","E2.basis.boot","E3.cells.boot","E4.ind.boot")}

###############################################################################
# Execution
###############################################################################
# source() only defines. Driver templates: report.md of
# TIS-BOOTEXT-GENERALIZE-20261103-M2. In short, set the switches, then
#   if(BootExt.variant=="trunc"){BootExtCheckTruncRule()}
#   BuildBootExtState(); .s<-RunClusterBootstrapExt(start.wave="auto"); quit(status=0)
# Dry replay (no fits; replay seed only):
#   BuildBootExtState(); r<-RunDryReplay(); table(r$match)
