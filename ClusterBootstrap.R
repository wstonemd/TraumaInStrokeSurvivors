# ClusterBootstrap.R (TraumaInStroke)
# Facility-cluster bootstrap for the publishable confidence intervals of
# all four analysis pillars (mechanism / severity / AIS / outcome).
#
# WHY THIS EXISTS. The pooled summaries produced by Analysis.R carry
# MODEL standard errors that ignore (a) that sIPW is estimated and
# (b) that patients cluster within institutes (see the WARNING blocks at
# the AIS and outcome pillars). The publishable interval is the cluster
# bootstrap implemented here: percentile intervals over B replicates.
#
# DESIGN (decided upstream; layout 1b per THREAD-SWEEP-5f83):
#   - 20 iteration-parallel workers, BLAS/OMP pinned to 1 per worker;
#     the four pillars run SERIALLY within an iteration.
#   - Resampling unit: facility (InstituteID), sampled WITH replacement,
#     per era independently, to the era's original facility count. Every
#     draw gets a UNIQUE relabel, so a facility drawn twice enters the
#     mixed models as two distinct clusters.
#   - Per iteration ONE imputation is drawn at random from the m
#     available (makes B independent of m; the draw is recorded).
#   - The PS model is RE-FITTED on each resample and sIPW is recomputed
#     exactly as Analysis.R does; nothing is carried over.
#   - Convergence failures are RECORDED (logs/boot_failures.csv) and
#     NOT retried; the estimate row is kept with its status.
#   - Work proceeds in WAVES persisted to data.loc()boot/ so a crash
#     costs at most one wave.
#
# DRIFT GUARD. This file does NOT restate the model specifications.
# Every formula object, variable list and level set is extracted from
# Analysis.R itself at run time (ExtractAnalysisState below): the parse
# tree of Analysis.R is walked and the first top-level assignment to
# each whitelisted name is evaluated verbatim. If Analysis.R changes a
# formula, this harness follows automatically; if a name disappears the
# harness stop()s. Only the engine CALLS (family/weights/control
# arguments) are restated, each citing its Analysis.R anchor.

source("BeforeAnalysis.R")

options(encoding="UTF-8")
options(dplyr.summarise.inform=FALSE)

library(tidyverse)
library(conflicted)
conflict_prefer("filter","dplyr")
conflict_prefer("lag","dplyr")
conflict_prefer("select","dplyr")
library(glmmTMB)
library(splines)
library(mgcv)
library(parallel)
library(mice)

###############################################################################
# State extraction from Analysis.R
###############################################################################
# Evaluate, in file order, the FIRST top-level assignment to each name in
# `targets`, plus the first top-level load() call (the MI checkpoint).
# Later reassignments (e.g. ListTIS.3 gaining MIweights/sIPW columns) are
# deliberately skipped: the bootstrap recomputes weights per resample.
# checkpoint: when given, THIS file is loaded in place of the file named
# in Analysis.R's first top-level load(). Everything else is still taken
# from Analysis.R, so the drift guard is untouched; the argument exists so
# a smoke run can point at a development checkpoint without editing
# Analysis.R (and without the edit leaking into a production run).
ExtractAnalysisState<-
  function(targets,file="Analysis.R",checkpoint=NULL){
    .exprs<-parse(file,keep.source=FALSE)
    .found<-character(0)
    .loaded<-FALSE
    for(.e in as.list(.exprs)){
      if(!is.call(.e)){next}
      if(!.loaded&&identical(.e[[1]],quote(load))){
        if(is.null(checkpoint)){
          eval(.e,envir=globalenv())
        }else{
          if(!file.exists(checkpoint)){
            stop("checkpoint not found: ",checkpoint)}
          load(checkpoint,envir=globalenv())}
        .loaded<-TRUE
        next}
      if(identical(.e[[1]],quote(`<-`))||identical(.e[[1]],quote(`=`))){
        .t<-deparse(.e[[2]])
        if(length(.t)==1&&.t %in% targets&&!(.t %in% .found)){
          eval(.e,envir=globalenv())
          .found<-c(.found,.t)}}}
    if(!.loaded){stop("no top-level load() found in ",file)}
    .missing<-setdiff(targets,.found)
    if(length(.missing)>0){
      stop("targets not found in ",file,": ",paste(.missing,collapse=", "))}
    invisible(.found)}

# Whitelist, in Analysis.R file order. ListTIS.2 is the post-MI mutate
# (TRIAGES/RTS/OnsetYear2ybin/OP_AnySurgery/HospitalFreeDays*);
# ListTIS.3 is the age-filtered container BEFORE any weight columns.
BootStateTargets<-
  c("ListTIS.2","ListTIS.3",
    # .years.observed/.years.labels (Analysis.R 2026-09-12) are consumed by
    # VarsBaseline.df; without them the extraction dies on that target, which
    # is why scratch drivers used to patch them in by hand.
    ".years",".years.observed",".years.labels",
    "VarsBaseline.df","cov.list","formula_ps.list",
    "VarsMechanism.df","FormulaMechanism.list",
    "VarsSeverity.df","FormulaSeverity.list",
    "LevelsAIS.list","VarsAIS.df","TranslateMixToRE","PrepAISData",
    "FormulaAIS.list",
    "VarsOutcome.df","FormulaOutcome.list")

BuildBootState<-
  function(checkpoint=NULL){
    ExtractAnalysisState(BootStateTargets,checkpoint=checkpoint)
    # Era selector. Default: every era present in ListTIS.3 (unchanged
    # behaviour). A driver may pre-set BootEras (e.g. BootEras<-2) BEFORE
    # calling this, so an era whose data was rebuilt can be bootstrapped on
    # its own and its cells combined with the other era's cells from an
    # earlier run (CombineBootRuns below).
    if(!exists("BootEras",envir=globalenv())){
      BootEras<<-seq_along(ListTIS.3)}
    if(!is.numeric(BootEras)||length(BootEras)==0||
       !all(BootEras %in% seq_along(ListTIS.3))){
      stop("BootEras must be a non-empty subset of 1:",length(ListTIS.3),
           "; got: ",paste(BootEras,collapse=","))}
    # Drop the naive (non-imputed) slice: iterations draw from 1:N.impute
    # only, and the slice would triple-count in clusterExport.
    for(.df in seq_along(ListTIS.3)){
      ListTIS.3[[.df]][[N.impute+1]]<<-NULL}
    # The raw containers are no longer needed once the Vars*/Formula*
    # objects exist; free them before the 20-worker export.
    rm(list=intersect(c("ListTIS.0","ListTIS.1","ListTIS.2"),
                      ls(envir=globalenv())),
       envir=globalenv())
    invisible(gc())
    # Row indices by facility, per era x imputation (the age filter can
    # retain different rows per imputation, so the split is per slice).
    BootRowIdx<<-
      lapply(
        seq_along(ListTIS.3),
        function(.df){
          lapply(
            1:N.impute,
            function(.id){
              split(
                seq_len(nrow(ListTIS.3[[.df]][[.id]])),
                droplevels(ListTIS.3[[.df]][[.id]]$InstituteID))})})
    invisible(NULL)}

###############################################################################
# Resampling and weighting
###############################################################################
# Draw G facilities with replacement from the G facilities of one
# era x imputation slice, and stack their rows. Draw j (j=1..G) is
# relabelled to the UNIQUE cluster id "B%04d" j, so a facility drawn k
# times contributes k distinct levels to (1|InstituteID) and
# s(InstituteID,bs="re"). OnsetYear2ybin is droplevels()ed in case a
# resample loses an epoch entirely (rare; avoids an all-zero column in
# the fixed-effect design).
ResampleClusters<-
  function(.data,.rowidx){
    .G<-length(.rowidx)
    .draw<-sample.int(.G,size=.G,replace=TRUE)
    .picked<-.rowidx[.draw]
    .out<-.data[unlist(.picked,use.names=FALSE),,drop=FALSE]
    .out$InstituteID<-
      factor(sprintf("B%04d",rep.int(seq_len(.G),lengths(.picked))))
    .out$OnsetYear2ybin<-droplevels(.out$OnsetYear2ybin)
    list(data=.out,draw=.draw)}

# sIPW recomputation, verbatim from Analysis.R "Estimation of IPW and
# stabilized IPW (sIPW)" (the mutate() applied to ListTIS.3): .ps is the
# fit_ps_glmm() return for THIS resample.
AddBootWeights<-
  function(.data,.ps){
    .data %>%
      mutate(
        PS=.ps$PS,
        # Also estimate stabilized IPW
        IPW=(CM_Stroke=="Yes")*(1/PS)+(CM_Stroke=="No")*(1/(1-PS)),
        sIPW=
          mean(CM_Stroke=="Yes")*(CM_Stroke=="Yes")*IPW+
          mean(CM_Stroke =="No")*(CM_Stroke =="No")*IPW)}

# PrepAISData (Analysis.R) reads the global ListTIS.3; this variant does
# the SAME two data steps on the resampled frame. The recode is against
# the extracted full-cohort LevelsAIS.list, so ocat's R stays pinned to
# the era-union level count even when a resample loses a rare level.
PrepAISDataBoot<-
  function(.data,N.var){
    .var<-dplyr::filter(VarsAIS.df,JTDB2004_2019)[,"Characteristics"][N.var]
    .data$AISoutcome<-
      as.integer(factor(.data[[.var]],levels=LevelsAIS.list[[N.var]]))
    .data$AISweights<-
      .data$sIPW/mean(.data$sIPW)
    .data}

###############################################################################
# Engine wrappers and per-fit bookkeeping
###############################################################################
# Engine calls mirror the pillar parLapply bodies in Analysis.R
# (mechanism fits.RD/fits.RR, severity fits.DRE, AIS fits.U/fits.DRE,
# outcome fits.RD/fits.RR); only the single-imputation lapply wrapper is
# gone. weights=sIPW / weights=AISweights resolve inside `data`, exactly
# as in Analysis.R.
FitGlmmTMBBoot<-
  function(.formula,.family,.data){
    glmmTMB(
      .formula,
      family  = .family,
      weights = sIPW,
      data    = .data,
      control = glmmTMBControl(
        optCtrl = list(iter.max = 1000, eval.max = 1000)))}
FitBamBoot<-
  function(.formula,.R,.data,.weighted){
    if(.weighted){
      bam(
        .formula,
        family   = ocat(R = .R),
        weights  = AISweights,
        data     = .data,
        discrete = TRUE)
    }else{
      bam(
        .formula,
        family   = ocat(R = .R),
        data     = .data,
        discrete = TRUE)}}

# Convergence status of one fit. glmmTMB: $fit$convergence (0 = ok),
# the Diagnostics.* idiom of Analysis.R. bam: $converged, mapped to
# convcode 0/1 so the failures CSV stays one integer column. lm always
# "converges"; an NA exposure coefficient (rank deficiency) is the
# failure condition instead.
BootConv<-
  function(.fit,.engine){
    if(.engine=="glmmTMB"){
      .code<-as.integer(.fit$fit$convergence)
      .msg<-if(is.null(.fit$fit$message)){""}else{as.character(.fit$fit$message)}
      list(ok=(.code==0L),convcode=.code,message=.msg)
    }else if(.engine=="bam-ocat"){
      .ok<-isTRUE(.fit$converged)
      list(ok=.ok,convcode=as.integer(!.ok),
           message=if(.ok){""}else{"bam converged=FALSE"})
    }else{ # lm
      .na<-is.na(stats::coef(.fit)["CM_StrokeYes"])
      list(ok=!.na,convcode=NA_integer_,
           message=if(.na){"NA exposure coefficient"}else{""})}}

# Exposure coefficient and its model SE (the SE is diagnostics only; the
# interval is the percentile over B).
BootEst<-
  function(.fit,.engine){
    if(.engine=="glmmTMB"){
      .est<-glmmTMB::fixef(.fit)$cond["CM_StrokeYes"]
      .se<-
        tryCatch(
          sqrt(diag(stats::vcov(.fit)$cond)["CM_StrokeYes"]),
          error=function(e){NA_real_})
    }else{
      .est<-stats::coef(.fit)["CM_StrokeYes"]
      .se<-
        tryCatch(
          sqrt(diag(stats::vcov(.fit))["CM_StrokeYes"]),
          error=function(e){NA_real_})}
    c(estimate=unname(.est),std.error=unname(.se))}

# Fit one cell (era x pillar x variable x rung), never abort: a hard
# error or non-convergence becomes a recorded row. One worker-log line
# per fit (BOOT-HARNESS contract, boot_worker_<id>.log).
FitOneCell<-
  function(.iter,.era,.pillar,.variable,.rung,.engine,.fitfun){
    .t0<-Sys.time()
    .row<-
      data.frame(
        iteration=.iter,era=.era,pillar=.pillar,variable=.variable,
        rung=.rung,engine=.engine,
        estimate=NA_real_,std.error=NA_real_,
        convcode=NA_integer_,status="error",message="",secs=NA_real_,
        stringsAsFactors=FALSE)
    .res<-
      tryCatch({
        .fit<-suppressWarnings(.fitfun())
        list(ok=TRUE,cv=BootConv(.fit,.engine),est=BootEst(.fit,.engine))},
        error=function(e){list(ok=FALSE,msg=conditionMessage(e))})
    .row$secs<-as.numeric(difftime(Sys.time(),.t0,units="secs"))
    if(.res$ok){
      .row$estimate<-.res$est["estimate"]
      .row$std.error<-.res$est["std.error"]
      .row$convcode<-.res$cv$convcode
      .row$status<-if(.res$cv$ok){"ok"}else{"nonconv"}
      .row$message<-.res$cv$message
    }else{
      .row$message<-.res$msg}
    LogLine(
      WorkerLogFile,
      sprintf(
        "iter=%d era=%d pillar=%s var=%s rung=%s secs=%.1f conv=%s",
        .iter,.era,.pillar,.variable,as.character(.rung),.row$secs,
        switch(
          .row$status,
          ok="ok",
          nonconv=paste0("convcode=",.row$convcode),
          error="error")))
    .row}

###############################################################################
# One bootstrap iteration (runs entirely inside one worker)
###############################################################################
RunOneIteration<-
  function(.iter){
    # Per-iteration L'Ecuyer-CMRG stream: reproducible regardless of
    # which worker executes which iteration.
    assign(".Random.seed",BootStreams[[.iter]],envir=globalenv())
    .t.iter<-Sys.time()
    # ONE imputation per iteration (recorded; makes B independent of m).
    .imp<-sample.int(N.impute,size=1)
    .cells<-list();.draws<-list();.sipw<-list();.aisobs<-list()
    for(.era in BootEras){
      .rowidx<-BootRowIdx[[.era]][[.imp]]
      .rs<-ResampleClusters(ListTIS.3[[.era]][[.imp]],.rowidx)
      .data<-.rs$data
      .draws[[.era]]<-
        list(G=length(.rowidx),n.rows=nrow(.data),
             times.drawn=tabulate(.rs$draw,nbins=length(.rowidx)))
      # ---- PS refit on the resample (Analysis.R PS block idiom) ----
      .t0<-Sys.time()
      .ps<-
        tryCatch(
          suppressWarnings(
            fit_ps_glmm(data=.data,formula=formula_ps.list[[.era]])),
          error=function(e){e})
      .ps.row<-
        data.frame(
          iteration=.iter,era=.era,pillar="ps",variable="PS",
          rung=NA_integer_,engine="glmmTMB",
          estimate=NA_real_,std.error=NA_real_,
          convcode=NA_integer_,status="error",message="",
          secs=as.numeric(difftime(Sys.time(),.t0,units="secs")),
          stringsAsFactors=FALSE)
      if(inherits(.ps,"error")){
        # A PS that cannot be fitted invalidates every weighted fit of
        # this era-iteration: record and SKIP the era (not retried).
        .ps.row$message<-conditionMessage(.ps)
        .cells[[length(.cells)+1]]<-.ps.row
        LogLine(
          WorkerLogFile,
          sprintf("iter=%d era=%d pillar=ps var=PS rung=NA secs=%.1f conv=error",
                  .iter,.era,.ps.row$secs))
        next}
      .ps.row$convcode<-as.integer(attr(.ps,"convcode"))
      .ps.row$status<-if(.ps.row$convcode==0L){"ok"}else{"nonconv"}
      .ps.row$message<-attr(.ps,"convmessage")
      .cells[[length(.cells)+1]]<-.ps.row
      LogLine(
        WorkerLogFile,
        sprintf("iter=%d era=%d pillar=ps var=PS rung=NA secs=%.1f conv=%s",
                .iter,.era,.ps.row$secs,
                if(.ps.row$status=="ok"){"ok"}else{
                  paste0("convcode=",.ps.row$convcode)}))
      # sIPW recomputed from THIS refit (never reused across iterations).
      .data<-AddBootWeights(.data,.ps)
      .sipw[[.era]]<-
        c(imp=.imp,
          setNames(as.numeric(summary(.data$sIPW)),
                   c("min","q1","median","mean","q3","max")))
      # ---- pillar 1: mechanism (Analysis.R mechanism parLapply body) ----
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
      # ---- pillar 2: severity (Analysis.R severity parLapply body) ----
      .vars<-dplyr::filter(VarsSeverity.df,JTDB2004_2019)[,"Characteristics"]
      for(.v in seq_along(.vars)){
        .f<-FormulaSeverity.list[[.era]][[.v]]
        .cells[[length(.cells)+1]]<-
          FitOneCell(.iter,.era,"severity",.vars[.v],1L,"lm",
                     function(){lm(.f[[1]],data=.data)})
        .cells[[length(.cells)+1]]<-
          FitOneCell(.iter,.era,"severity",.vars[.v],2L,"glmmTMB",
                     function(){FitGlmmTMBBoot(.f[[2]],gaussian(),.data)})}
      # ---- pillar 3: AIS (Analysis.R AIS parLapply body) ----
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
      # ---- pillar 4: outcome (Analysis.R outcome parLapply body) ----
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
      rm(.rs,.data);gc(verbose=FALSE)}
    list(
      iteration=.iter,imp=.imp,
      cells=do.call(rbind,.cells),
      draws=.draws,sipw=.sipw,
      ais.obs=do.call(rbind,.aisobs),
      secs=as.numeric(difftime(Sys.time(),.t.iter,units="secs")),
      vmhwm.kb=WorkerVmHWM())}

# Draw bookkeeping for one era of one iteration. With BootEras selecting a
# subset, the unfitted era's slot is absent (BootEras<-2 leaves draws[[1]]
# NULL) or off the end (BootEras<-1 leaves no [[2]]); either way the meta row
# gets NA instead of erroring at the very end of the run, after all compute.
BootDrawField<-
  function(.draws,.era,.field){
    if(length(.draws)<.era){return(NA_real_)}
    .d<-.draws[[.era]]
    if(is.null(.d)||is.null(.d[[.field]])){return(NA_real_)}
    as.numeric(.d[[.field]])}

# Peak RSS (high-water mark) of the calling process, from /proc (Linux).
WorkerVmHWM<-
  function(){
    .l<-tryCatch(readLines("/proc/self/status"),error=function(e){character(0)})
    .h<-grep("^VmHWM:",.l,value=TRUE)
    if(length(.h)==0){return(NA_real_)}
    as.numeric(gsub("[^0-9]","",.h[1]))}

###############################################################################
# Driver: waves of iterations on an iteration-parallel cluster
###############################################################################
# wave.size defaults to n.workers (one iteration per worker per wave):
# iteration durations are near-uniform (THREAD-SWEEP sweep), so the
# per-wave barrier wastes little, and persisting every wave bounds a
# crash to ~one iteration-time of lost work.
# start.wave: resume support. Waves < start.wave are NOT refitted; their
# persisted boot_<tag>_wave<W>.RData payloads are reloaded so the final
# combined cells file still covers all B iterations. Safe because the
# per-iteration RNG streams are fixed by `seed` alone: rerunning wave w
# in a new process yields byte-identical draws regardless of history.
RunClusterBootstrap<-
  function(B,n.workers=20,wave.size=n.workers,seed=20260818,tag="prod",
           start.wave=1){
    .boot.dir<-paste0(data.loc(),"boot/")
    dir.create(.boot.dir,showWarnings=FALSE,recursive=TRUE)
    .fail.file<-paste0(logs.loc(),"boot_failures.csv")
    .prog.file<-paste0(logs.loc(),"boot_progress.txt")
    # Fixed failures schema (BOOT-HARNESS contract); header written once.
    if(!file.exists(.fail.file)){
      cat("iteration,era,pillar,variable,rung,engine,convcode,message\n",
          file=.fail.file)}
    # Per-iteration reproducible L'Ecuyer-CMRG streams.
    .old.rng<-RNGkind("L'Ecuyer-CMRG")
    set.seed(seed)
    BootStreams<-vector("list",B)
    .s<-get(".Random.seed",envir=globalenv())
    for(.b in seq_len(B)){
      BootStreams[[.b]]<-.s
      .s<-parallel::nextRNGStream(.s)}
    RNGkind(.old.rng[1])
    cl<-makeCluster(n.workers,setup_strategy="sequential")
    on.exit(stopCluster(cl),add=TRUE)
    clusterEvalQ(
      cl,
      {
        # Workers do NOT inherit the parent's BLAS/OMP caps — cap
        # worker-side (THREAD-SWEEP-5f83 winner: 20x1).
        RhpcBLASctl::blas_set_num_threads(1)
        RhpcBLASctl::omp_set_num_threads(1)
        library(glmmTMB)
        library(splines)
        library(mgcv)
        library(dplyr)   # last, so filter/select resolve to dplyr
      })
    clusterExport(
      cl,
      varlist=c(
        "ListTIS.3","BootRowIdx","N.impute","BootEras",
        "formula_ps.list","fit_ps_glmm",
        "VarsMechanism.df","FormulaMechanism.list",
        "VarsSeverity.df","FormulaSeverity.list",
        "VarsAIS.df","LevelsAIS.list","FormulaAIS.list",
        "VarsOutcome.df","FormulaOutcome.list",
        "ResampleClusters","AddBootWeights","PrepAISDataBoot",
        "FitGlmmTMBBoot","FitBamBoot","BootConv","BootEst","FitOneCell",
        "RunOneIteration","WorkerVmHWM",
        "DriveLetter","data.loc","logs.loc","LogLine"))
    clusterExport(cl,varlist="BootStreams",envir=environment())
    # Per-worker log files (one appender per file; contract item 1).
    invisible(
      clusterApply(
        cl,seq_len(n.workers),
        function(.i){
          WorkerID<<-.i
          WorkerLogFile<<-paste0(logs.loc(),"boot_worker_",.i,".log")
          LogLine(WorkerLogFile,
                  sprintf("worker %d start pid=%d",.i,Sys.getpid()))
          invisible(NULL)}))
    LogLine(
      .prog.file,
      sprintf("run start tag=%s B=%d workers=%d wave.size=%d seed=%d start.wave=%d",
              tag,B,n.workers,wave.size,seed,start.wave))
    .waves<-split(seq_len(B),ceiling(seq_len(B)/wave.size))
    .t.run<-Sys.time()
    .done<-0
    .done.fresh<-0
    .all<-vector("list",B)
    for(.w in seq_along(.waves)){
      .wave.file<-paste0(.boot.dir,sprintf("boot_%s_wave%03d.RData",tag,.w))
      .fresh<-(.w>=start.wave)
      if(.fresh){
        .res<-parLapply(cl,.waves[[.w]],RunOneIteration)
        # Persist the wave FIRST: a crash while post-processing loses no fits.
        .wave.iters<-.waves[[.w]]
        save(.res,.wave.iters,seed,tag,file=.wave.file)
      }else{
        # RESUME path: this wave completed in a previous process; reuse its
        # persisted payloads (restores .res and .wave.iters) and skip the
        # heartbeat/failures re-logging that process already wrote.
        load(.wave.file)}
      for(.r in .res){
        .all[[.r$iteration]]<-.r
        .done<-.done+1
        if(!.fresh){next}
        .done.fresh<-.done.fresh+1
        # Heartbeat: ONE line per iteration, parent-written (contract 2).
        .rate<-as.numeric(difftime(Sys.time(),.t.run,units="secs"))/.done.fresh
        .rem<-(B-.done)*.rate
        LogLine(
          .prog.file,
          sprintf("iter=%d elapsed=%.1fs done=%d/%d eta=%s (+%.1fh)",
                  .r$iteration,.r$secs,.done,B,
                  format(Sys.time()+.rem,"%Y-%m-%dT%H:%MZ",tz="UTC"),
                  .rem/3600))
        # Failures CSV: one row per non-converged fit (contract 3).
        .fail<-.r$cells[.r$cells$status!="ok",,drop=FALSE]
        if(nrow(.fail)>0){
          write.table(
            .fail[,c("iteration","era","pillar","variable",
                     "rung","engine","convcode","message")],
            file=.fail.file,append=TRUE,sep=",",
            row.names=FALSE,col.names=FALSE,qmethod="double")}}}
    .elapsed<-as.numeric(difftime(Sys.time(),.t.run,units="secs"))
    # Denominator: iterations fitted by THIS process (== B unless resuming).
    LogLine(
      .prog.file,
      sprintf("run end tag=%s B=%d elapsed=%.1fs (%.1f s/iter effective)",
              tag,B,.elapsed,.elapsed/max(.done.fresh,1)))
    # Combined tidy container for the percentile step.
    BootCells<-do.call(rbind,lapply(.all,function(.r){.r$cells}))
    BootIterMeta<-
      do.call(
        rbind,
        lapply(
          .all,
          function(.r){
            data.frame(
              iteration=.r$iteration,imp=.r$imp,secs=.r$secs,
              vmhwm.kb=.r$vmhwm.kb,
              G.era1=BootDrawField(.r$draws,1L,"G"),
              n.era1=BootDrawField(.r$draws,1L,"n.rows"),
              G.era2=BootDrawField(.r$draws,2L,"G"),
              n.era2=BootDrawField(.r$draws,2L,"n.rows"),
              stringsAsFactors=FALSE)}))
    BootDetails<-
      list(draws=lapply(.all,function(.r){.r$draws}),
           sipw=lapply(.all,function(.r){.r$sipw}),
           ais.obs=do.call(rbind,lapply(.all,function(.r){.r$ais.obs})))
    save(BootCells,BootIterMeta,BootDetails,seed,tag,
         file=paste0(.boot.dir,
                     sprintf("boot_%s_cells_%s.RData",
                             tag,format(Sys.Date(),"%Y%m%d"))))
    invisible(list(cells=BootCells,meta=BootIterMeta,details=BootDetails))}

# Percentile intervals over the converged replicates of each era-cell.
# Ratio-scale rungs stay on the LOG scale here (exponentiate downstream,
# the MetaPoolIV/ExpMeta idiom).
BootPercentileTable<-
  function(cells,conf.level=0.95){
    .a<-(1-conf.level)/2
    cells %>%
      dplyr::filter(pillar!="ps",status=="ok") %>%
      group_by(era,pillar,variable,rung) %>%
      summarise(
        B.ok=dplyr::n(),
        est.median=median(estimate,na.rm=TRUE),
        ci.lo=quantile(estimate,probs=.a,na.rm=TRUE,names=FALSE),
        ci.hi=quantile(estimate,probs=1-.a,na.rm=TRUE,names=FALSE),
        .groups="drop")}

###############################################################################
# Cross-run combination (one era from each of two runs)
###############################################################################
# Pair the Era1 cells of one run with the Era2 cells of another, by
# iteration. This exists because an era whose DATA was rebuilt can be
# re-bootstrapped alone (BootEras) while the other era's finished cells
# stand: Analysis.R's pooling joins era 1 to era 2 BY ITERATION, and the
# per-iteration RNG streams depend only on `seed`, so iteration r of two
# runs sharing a seed resamples the same facilities. Nothing about the
# fitting, the resampling or the pooling rules changes here.
#
# NOTE the one property that does change: within an iteration each run
# draws its own imputation, so a combined iteration r pairs two eras drawn
# independently. For a common-effect inverse-variance pooling over
# independent era samples that is a re-pairing, not a bias, but it is a
# methods-section fact.
#
# Returns list(BootCells, BootIterMeta, sources). BootPercentileTable()
# and BootRunReport.R's pooling consume BootCells unchanged.
CombineBootRuns<-
  function(tag.era1,tag.era2,boot.dir=paste0(data.loc(),"boot/")){
    .newest<-
      function(.tag){
        .f<-sort(list.files(
          boot.dir,pattern=sprintf("^boot_%s_cells_.*\\.RData$",.tag),
          full.names=TRUE))
        if(length(.f)==0){
          stop("no cells file for tag \"",.tag,"\" under ",boot.dir)}
        .f[length(.f)]}
    .slurp<-function(.f){.e<-new.env();load(.f,envir=.e);.e}
    .f1<-.newest(tag.era1);.f2<-.newest(tag.era2)
    .e1<-.slurp(.f1);.e2<-.slurp(.f2)
    if(is.null(.e1$BootCells)||is.null(.e2$BootCells)){
      stop("a cells file has no BootCells object")}
    .c1<-dplyr::filter(.e1$BootCells,era==1)
    .c2<-dplyr::filter(.e2$BootCells,era==2)
    if(nrow(.c1)==0){stop("no era==1 rows in ",basename(.f1))}
    if(nrow(.c2)==0){stop("no era==2 rows in ",basename(.f2))}
    # The pooling is an inner_join on `iteration`: mismatched ranges would
    # silently drop replicates instead of failing, so fail here.
    .i1<-sort(unique(as.numeric(.c1$iteration)))
    .i2<-sort(unique(as.numeric(.c2$iteration)))
    if(!identical(.i1,.i2)){
      stop(sprintf(
        paste0("iteration ranges differ, so the two runs cannot be paired: ",
               "%s has %d iteration(s) %g..%g, %s has %d iteration(s) %g..%g"),
        basename(.f1),length(.i1),min(.i1),max(.i1),
        basename(.f2),length(.i2),min(.i2),max(.i2)))}
    .cells<-rbind(.c1,.c2)
    # Meta merged COLUMN-WISE by iteration: the era columns come from the
    # run that fitted that era, and the per-run columns (imp, secs,
    # vmhwm.kb) are suffixed because each run has its own values.
    .pick<-
      function(.m,.era){
        if(is.null(.m)){return(NULL)}
        .cols<-intersect(
          c("imp","secs","vmhwm.kb",
            sprintf(c("G.era%d","n.era%d"),.era)),
          names(.m))
        .out<-.m[,c("iteration",.cols),drop=FALSE]
        .gen<-intersect(c("imp","secs","vmhwm.kb"),names(.out))
        names(.out)[match(.gen,names(.out))]<-sprintf("%s.run%d",.gen,.era)
        .out}
    .m1<-.pick(.e1$BootIterMeta,1L);.m2<-.pick(.e2$BootIterMeta,2L)
    .meta<-
      if(is.null(.m1)||is.null(.m2)){NULL
      }else{dplyr::inner_join(.m1,.m2,by="iteration")}
    list(
      BootCells=.cells,
      BootIterMeta=.meta,
      sources=
        list(era1=list(tag=tag.era1,file=.f1,rows=nrow(.c1)),
             era2=list(tag=tag.era2,file=.f2,rows=nrow(.c2)),
             iterations=length(.i1),
             combined=format(Sys.time(),"%Y-%m-%dT%H:%M:%S%z")))}

###############################################################################
# Execution
###############################################################################
# source() only defines; the bootstrap is launched explicitly. Validation
# (BOOT-HARNESS-7a15, tag "val20") is signed off; PRODUCTION runs as:
#   BuildBootState()
#   RunClusterBootstrap(B=1000,n.workers=20,wave.size=20,
#                       seed=20260818,tag="prod1000")
# launched detached via scratch/prod_b1000_launch.sh, which chains the
# completion hook BootRunReport.R on BOTH driver exits (success/abort).
# RESUME after a crash: N completed waves leave boot_prod1000_wave001..
# wave<N>.RData under data.loc()boot/; relaunch with start.wave=N+1
# (scratch/prod_b1000_resume.R computes N from the wave files).
