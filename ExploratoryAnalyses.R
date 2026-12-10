# ExploratoryAnalyses.R (TraumaInStroke)
# Exploratory, NOT pre-planned analyses for the supplement.
#   E0  Population check (Age > 15, per imputation) against Results[[1]]
#   E1  Sex-stratified pillar estimates (PS refitted within sex, minus Gender)
#   E2  Continuous-age effect modification, marginal structural model
#       (Hernan & Robins, What If, section 12.5)
#   E3  Cutpoint-specific binary AIS outcomes, MaxAISk >= c (9 regions x 1..5)
#   E4  Lower-extremity injury-site breakdown from the raw AIS codes
#
# Exposure CM_Stroke; population = per-imputation Age > 15, as the pillars.
# E4 and the E2 femur_any outcome: E4.population "all" (default since
# 2026-11-03) uses every Age > 15 patient, NoCode patients (no AIS code rows)
# counting 0 for every site plus an explicit "unknown" indicator (= NoCode);
# "hascode" restricts to patients with >= 1 code row (the 20261021/20261022
# behaviour, reproduced exactly).
# Estimand definitions shared with ClusterBootstrapExt.R live in
# functions_expl.R (formula pieces, E1 strata, E2 basis/grid, E3 cells, E4
# indicators).
#
# Estimation engine (binary / continuous outcomes):
#   POINT ESTIMATE  glmmTMB with (1|InstituteID) and the pillar covariate set
#                   (Age natural spline + Gender + all CM_* + OnsetYear2ybin),
#                   weights = sIPW (E1, E3, E4) or SW (E2). Families as the
#                   pillars: gaussian for RD / MD, poisson(log) for RR
#                   (modified Poisson); binomial(logit) for the E2 MSM.
#   SE              the MODEL SE of the same glmmTMB fit, vcov(fit)$cond
#                   (se.source "glmmTMB model"; decision D3, 2026-11-14). It
#                   is the SE the main pillars carry (mice::pool over the
#                   glmmTMB fits, Analysis.R:1688-1691) and the one every
#                   bootstrap replicate carries (ClusterBootstrap.R BootEst),
#                   so the eras are weighted here exactly as there. No glm
#                   counterpart, no sandwich / vcovCL. E2 uses the full
#                   fixed-effect vcov. (The only glm left is the E2 SW
#                   numerator P(A | age), a weight model, as in the bootstrap.)
#   Convergence (convcode, pdHess) is recorded, not used to drop a fit, as
#   Analysis.R:1670-1681 records it; a non-finite model SE (e.g. a negative
#   variance from a non-positive-definite Hessian) is kept as NA and makes
#   that era's Rubin pool NA, as mice::pool returns a non-finite SE then.
# AIS ordinal models keep the pillar engine (mgcv::bam ocat +
# s(InstituteID, bs = "re"), mean-1 sIPW) and carry its MODEL SE.
# No bootstrap. RubinR across imputations, then MetaPoolIV across eras on the
# link scale (ExpMeta to back-transform ratio measures). A pooled row is
# produced only when BOTH eras are finite (no single-era pass-through);
# otherwise it is NA with the reason in `pool.reason`. The publishable
# intervals are the cluster-bootstrap percentiles (BootExtPost.R); the model
# CIs here are diagnostics.
#
# Propensity score. Neither the Analysis.R workspace nor the MI checkpoint
# stores PS or sIPW (AnalysisWorkspace20261002.RData carries only the pooled
# Estimand.* summaries), so the main PS is REFITTED with fit_ps_glmm exactly as
# Analysis.R does and cached per era x imputation in ExplPS_<input>_<tag>.RData.
# E0 cross-checks the refit against Results[[2]] (exact only on the m30 input).
#
# Parallelism and memory. glmmTMB fits keep memory in the R process that ran
# them, even after rm() + gc(). Every model task therefore runs in a FRESH
# forked child (parallel::mcparallel) that exits when the task is done, so the
# retained memory is returned to the OS after each task. A task is one era x
# imputation (x sex) x outcome, i.e. at most two glmmTMB fits. At most
# Expl.workers children run at once. Each child records its own peak RSS
# (VmHWM, Linux /proc; NA elsewhere). Unix only (fork: Linux or macOS).
#
# Each section saves data.loc()/ExplE<k>_<input>_<tag>.RData and is SKIPPED
# when that file already exists (restartable). Section and era start/end times
# are logged to data.loc()/ExplLog_<input>_<tag>.txt.

source("BeforeAnalysis.R")

options(encoding="UTF-8")
options(dplyr.summarise.inform = FALSE)

suppressPackageStartupMessages({
  library(dplyr)
  library(splines)
  library(parallel)
  library(RhpcBLASctl)})
blas_set_num_threads(1)
omp_set_num_threads(1)

source("functions_expl.R")

# ---- Switches ---------------------------------------------------------------
# if(!exists()) so a production wrapper can set them before source().
if(!exists("Expl.input"))    Expl.input   <- "m2i2"   # or "m30"
if(!exists("Expl.sections")) Expl.sections<- c("E0","E1","E2","E3","E4")
# Concurrent forked children. Projected peak at 10 (smoke test, see report.md)
# is far below the 200 GB budget; never > 10.
if(!exists("Expl.workers"))  Expl.workers <- 10
if(!exists("Expl.tag"))      Expl.tag     <- "20261021"
# Population of E4 and of the E2 femur_any outcome (see header).
if(!exists("E4.population")) E4.population<- "all"     # or "hascode"
# E2 outcomes to fit (default: all six of E2.outcomes).
if(!exists("Expl.E2.outcomes")) Expl.E2.outcomes<- E2.outcomes$outcome
# Output directory of the section files and the log (inputs always come
# from data.loc()); a test run can point it at scratch.
if(!exists("Expl.out.dir"))  Expl.out.dir <- data.loc()
stopifnot(
  Expl.input %in% c("m2i2","m30"),
  all(Expl.sections %in% c("E0","E1","E2","E3","E4")),
  Expl.workers>=1, Expl.workers<=10,
  E4.population %in% c("all","hascode"),
  length(Expl.E2.outcomes)>=1, all(Expl.E2.outcomes %in% E2.outcomes$outcome),
  .Platform$OS.type=="unix")
E4.fit.cats<-E4FitCats(E4.population)

Expl.checkpoint<-
  c(m2i2="TraumaInStroke_DatasetPrep20260924_m2i2.RData",
    m30 ="TraumaInStroke_DatasetPrep20260924_m30i30.RData")[[Expl.input]]
Expl.workspace<-"AnalysisWorkspace20261002.RData"
Expl.log<-paste0(Expl.out.dir,"ExplLog_",Expl.input,"_",Expl.tag,".txt")
ExplFile<-
  function(name){
    paste0(Expl.out.dir,name,"_",Expl.input,"_",Expl.tag,".RData")}
EraLabel<-c("JTDB 2004-2019","JTDB 2019-2024")

LogLine(Expl.log,"==== run start | input",Expl.input,"| sections",
        paste(Expl.sections,collapse=","),"| E4.population",E4.population,
        "| E2 outcomes",paste(Expl.E2.outcomes,collapse=","),"| workers",Expl.workers,
        "| host",Sys.info()[["nodename"]],"| pid",Sys.getpid())

# ---- Dropbox guard ----------------------------------------------------------
# Dropbox keeps files online-only; a 0-byte file is an unhydrated placeholder.
LoadChecked<-
  function(f,envir){
    .sz<-file.size(f)
    if(is.na(.sz)||.sz==0)
      stop("Missing or Dropbox placeholder (0 bytes, hydrate first): ",f)
    load(f,envir=envir)}

# Peak RSS of the calling process, GB (Linux /proc; NA where /proc is absent,
# e.g. macOS).
VmHWM<-
  function(){
    if(!file.exists("/proc/self/status")){return(NA_real_)}
    .l<-grep("^VmHWM:",readLines("/proc/self/status"),value=TRUE)
    as.numeric(gsub("[^0-9]","",.l))/1024^2}

# ---- Load -------------------------------------------------------------------
LoadChecked(paste0(data.loc(),Expl.checkpoint),environment())
stopifnot(exists("N.impute"),length(ListTIS.2)==2,
          all(sapply(ListTIS.2,length)==N.impute),
          N.impute==c(m2i2=2,m30=30)[[Expl.input]])
# Build identity, as asserted in PrepareDataset.R. Era1 carries no build
# attribute anywhere in this project, so its identity is the shape only.
stopifnot(
  identical(attr(ListTIS.0[[2]],"build"),"JTDB2025_ReconcileFix20260922"),
  nrow(ListTIS.0[[1]])==338744L, nrow(ListTIS.0[[2]])==230528L,
  nrow(ListTIS.1[[1]])==nrow(ListTIS.0[[1]]),
  nrow(ListTIS.1[[2]])==nrow(ListTIS.0[[2]]))

# Pillar definitions are taken from the production workspace, not retyped:
# covariate list and outcome tables. LevelsAIS.list is re-derived below exactly
# as Analysis.R does and compared with the stored one.
AW<-new.env()
LoadChecked(paste0(data.loc(),Expl.workspace),AW)
cov.list        <-AW$cov.list
VarsMechanism.df<-AW$VarsMechanism.df
VarsSeverity.df <-AW$VarsSeverity.df
VarsOutcome.df  <-AW$VarsOutcome.df
Results.ref     <-AW$Results

# ---- Post-MI derivation (verbatim from Analysis.R:86-144) --------------------
# CanonRow is added: the row index in ListTIS.0/1/2, which is the row index of
# the raw JTDB file (no rows are dropped upstream). E4 maps AIS codes on it.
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
          OnsetYear2ybin=
            factor(OnsetYear-(OnsetYear %% 2)),
          OP_AnySurgery=
            IntegrateVars(
              dataset=.,
              Strings=stringr::str_subset(names(res1[[1]]),"OP_")),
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
          ParticipantSelection=
            ((Age>15) %in% T),
          CanonRow=seq_len(nrow(.)))
    })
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
  lapply(1:length(ListTIS.3),function(N.df){ListTIS.3[[N.df]][[N.impute+1]]})
for(N.df in 1:length(ListTIS.3)){ListTIS.3[[N.df]][[N.impute+1]]<-NULL}
# CanonRow of the analysis population, per imputation; identical to
# which(ListTIS.2[[df]][[j]]$Age > 15).
for(N.df in 1:2){
  for(N.id in 1:N.impute){
    stopifnot(identical(ListTIS.3[[N.df]][[N.id]]$CanonRow,
                        which(ListTIS.2[[N.df]][[N.id]]$Age>15)))}}
rm(ListTIS.2); invisible(gc())

# Debug only: keep a random fraction of rows (same rows in every imputation)
# for a fast plumbing check. Refused under the production tag and when the
# output directory is data.loc() (debug files never sit beside production).
if(exists("Expl.debug.frac")){
  stopifnot(Expl.tag!="20261021",
            normalizePath(Expl.out.dir,mustWork=FALSE)!=normalizePath(data.loc(),mustWork=FALSE))
  set.seed(20261021)
  for(N.df in 1:2){
    .keep<-sample(ListTIS.3.naive[[N.df]]$CanonRow,
                  round(Expl.debug.frac*nrow(ListTIS.3.naive[[N.df]])))
    ListTIS.3.naive[[N.df]]<-
      ListTIS.3.naive[[N.df]][ListTIS.3.naive[[N.df]]$CanonRow %in% .keep,]
    for(N.id in 1:N.impute){
      ListTIS.3[[N.df]][[N.id]]<-
        ListTIS.3[[N.df]][[N.id]][ListTIS.3[[N.df]][[N.id]]$CanonRow %in% .keep,]}}
  LogLine(Expl.log,"DEBUG subsample fraction",Expl.debug.frac)}

for(N.df in 1:2){
  stopifnot(all(cov.list[[N.df]]$cov_fixn %in% names(ListTIS.3[[N.df]][[1]])))}

# LevelsAIS.list, Analysis.R:1081-1095 (era-union level set over imputations).
LevelsAIS.list<-
  lapply(
    1:9,
    function(N.var){
      sort(unique(unlist(lapply(1:length(ListTIS.3),function(N.df){
        lapply(1:N.impute,function(N.id){
          unique(ListTIS.3[[N.df]][[N.id]][[paste0("MaxAIS",N.var)]])})}))))})
LogLine(Expl.log,"LevelsAIS.list identical to workspace:",
        identical(lapply(LevelsAIS.list,as.numeric),
                  lapply(AW$LevelsAIS.list,as.numeric)))

# ---- Model helpers (evaluated inside the forked children) --------------------
# Run expr, collecting warnings instead of printing them; errors become a
# "fitError" string instead of aborting the task.
Collect<-
  function(expr){
    .w<-character(0)
    .v<-withCallingHandlers(
      tryCatch(expr,error=function(e){structure(conditionMessage(e),class="fitError")}),
      warning=function(w){.w<<-c(.w,conditionMessage(w));invokeRestart("muffleWarning")})
    list(value=.v,warnings=unique(.w))}

# Rhs() is in functions_expl.R.

# glmmTMB family per effect scale (the pillars' families).
Engine<-c(RD="gaussian",MD="gaussian",RR="poisson",BIN="binomial")
FamilyOf<-
  function(x){
    switch(x,
           gaussian=stats::gaussian(),
           poisson=stats::poisson(link="log"),
           binomial=stats::binomial(link="logit"))}

# Point estimate AND SE from one glmmTMB fit (fixed + (1|InstituteID)): the
# coefficient and its model vcov, vcov(fit)$cond, as ClusterBootstrap.R
# BootEst / the E2 extractor of ClusterBootstrapExt.R read them. `rhs` is the
# fixed part only; `d$.W` holds the weights. The fit object is discarded as
# soon as its numbers are extracted. A non-finite or negative variance (non-
# positive-definite Hessian) gives se = NA; pdHess and convcode are recorded.
# keep: regex of coefficient names to return (NULL = all, with full vcov).
FitPair<-
  function(resp,rhs,d,scale,keep="^CM_StrokeYes$"){
    .ft<-stats::as.formula(paste0(resp," ~ ",rhs," + (1|InstituteID)"))
    .out<-list(est=NULL,se=NULL,V=NULL,se.source="glmmTMB model",
               tmb.convcode=NA_integer_,tmb.pdHess=NA,tmb.message=NA_character_,
               error=NA_character_,warnings=character(0),n=NA_integer_)
    .rt<-Collect(glmmTMB::glmmTMB(
      .ft,family=FamilyOf(Engine[[scale]]),weights=.W,data=d,
      control=glmmTMB::glmmTMBControl(optCtrl=list(iter.max=1000,eval.max=1000))))
    .out$warnings<-if(length(.rt$warnings)){paste0("tmb: ",.rt$warnings)}else{character(0)}
    if(inherits(.rt$value,"fitError")){
      .out$error<-paste("glmmTMB:",.rt$value); return(.out)}
    .bt<-glmmTMB::fixef(.rt$value)$cond
    .V<-tryCatch(as.matrix(stats::vcov(.rt$value)$cond),error=function(e){NULL})
    .out$tmb.convcode<-as.integer(.rt$value$fit$convergence)
    .out$tmb.pdHess<-isTRUE(.rt$value$sdr$pdHess)
    .out$tmb.message<-
      if(is.null(.rt$value$fit$message)){""}else{as.character(.rt$value$fit$message)}
    .out$n<-as.integer(stats::nobs(.rt$value))
    .rt<-NULL; invisible(gc())
    .bt<-.bt[!is.na(.bt)]                    # rank-dropped terms carry no vcov
    .sel<-if(is.null(keep)){names(.bt)}else{grep(keep,names(.bt),value=TRUE)}
    if(length(.sel)==0||(!is.null(.V)&&!all(.sel %in% rownames(.V)))){
      .out$error<-paste("term(s) absent from glmmTMB fixef / vcov:",
                        if(length(.sel)==0){keep}else{
                          paste(setdiff(.sel,rownames(.V)),collapse=",")})
      return(.out)}
    .out$est<-.bt[.sel]
    .out$V<-if(is.null(.V)){
      matrix(NA_real_,length(.sel),length(.sel),dimnames=list(.sel,.sel))}else{
        .V[.sel,.sel,drop=FALSE]}
    .dv<-diag(.out$V)
    .out$se<-stats::setNames(sqrt(ifelse(is.finite(.dv)&.dv>=0,.dv,NA_real_)),.sel)
    .out}

# Pillar AIS engine: bam ocat, institute random effect, mean-1 sIPW weights
# (d$AISweights). Model SE, as the pillar.
FitBamOcat<-
  function(fstr,d,R){
    .r<-Collect(mgcv::bam(stats::as.formula(fstr),family=mgcv::ocat(R=R),
                          weights=AISweights,data=d,discrete=TRUE))
    if(inherits(.r$value,"fitError")){
      return(list(est=NA_real_,se=NA_real_,converged=FALSE,gradient=NA_real_,
                  error=as.character(.r$value),warnings=.r$warnings))}
    .fit<-.r$value
    list(est=unname(stats::coef(.fit)["CM_StrokeYes"]),
         se=unname(sqrt(stats::vcov(.fit)["CM_StrokeYes","CM_StrokeYes"])),
         converged=isTRUE(.fit$converged),
         gradient=max(abs(.fit$outer.info$grad)),
         error=NA_character_,warnings=.r$warnings)}

# PS through fit_ps_glmm, with the convergence attributes it carries.
FitPS<-
  function(fstr,d){
    .r<-Collect(fit_ps_glmm(data=d,formula=stats::as.formula(fstr)))
    if(inherits(.r$value,"fitError")){
      return(list(PS=NULL,convcode=NA,pdHess=FALSE,
                  error=as.character(.r$value),warnings=.r$warnings))}
    list(PS=.r$value$PS,convcode=attr(.r$value,"convcode"),
         pdHess=attr(.r$value,"pdHess"),error=NA_character_,warnings=.r$warnings)}

# sIPWof() (sIPW exactly as Analysis.R:394-397) is in functions_expl.R.

# One result row (exposure coefficient) from FitPair or FitBamOcat.
Row<-
  function(key,var,scale,r){
    .bam<-!is.null(r$gradient)
    .ok<-length(r$est)==1&&is.finite(r$est)
    data.frame(
      key,var=var,scale=scale,
      est=if(.ok){unname(r$est)}else{NA_real_},
      se =if(.ok){unname(r$se)}else{NA_real_},
      se.source=if(.bam){"bam model"}else{r$se.source},
      n=if(is.null(r$n)){NA_integer_}else{r$n},
      tmb.convcode=if(.bam){NA_integer_}else{r$tmb.convcode},
      tmb.pdHess=if(.bam){NA}else{r$tmb.pdHess},
      bam.converged=if(.bam){r$converged}else{NA},
      error=r$error,
      warnings=paste(r$warnings,collapse=" | "),
      stringsAsFactors=FALSE)}

# ---- Fork queue -------------------------------------------------------------
# tasks: list of small descriptors; FUN(task) runs in a fresh fork that sees
# the master's data copy-on-write. At most Expl.workers children at once.
# A child that errors returns task.error; a child that dies (e.g. OOM) is
# recorded the same way.
RunQueue<-
  function(tasks,FUN,label){
    .n<-length(tasks); .res<-vector("list",.n)
    .act<-list(); .next<-1L; .done<-0L
    while(.done<.n){
      while(length(.act)<Expl.workers&&.next<=.n){
        .i<-.next
        .job<-mcparallel({
          blas_set_num_threads(1); omp_set_num_threads(1)
          .t0<-Sys.time()
          .v<-tryCatch(FUN(tasks[[.i]]),
                       error=function(e){list(task.error=conditionMessage(e))})
          .v$secs<-as.numeric(difftime(Sys.time(),.t0,units="secs"))
          .v$peak.gb<-VmHWM()
          .v},
          name=paste0("t",.i),mc.set.seed=FALSE)
        .act[[paste0("t",.i)]]<-.job
        .next<-.next+1L}
      .got<-mccollect(.act,wait=FALSE,timeout=5)
      if(!is.null(.got)){
        for(.k in names(.got)){
          if(is.null(.act[[.k]]))next
          .i<-as.integer(sub("^t","",.k))
          .v<-.got[[.k]]
          if(is.null(.v)||inherits(.v,"try-error")||!is.list(.v)){
            .v<-list(task.error=paste("child died or returned no value:",
                                      paste(format(.v),collapse=" ")))}
          .res[[.i]]<-.v
          .act[[.k]]<-NULL; .done<-.done+1L
          LogLine(Expl.log,sprintf(
            "  %s task %d/%d done (%s; peak %.2f GB)",label,.i,.n,
            if(!is.null(.v$task.error)){paste("ERROR:",.v$task.error)}else{
              sprintf("%.0f s",.v$secs)},
            if(is.null(.v$peak.gb)){NA_real_}else{.v$peak.gb}))}}}
    invisible(gc())
    .res}

# Per-task statistics (seconds, peak GB) for timing / memory projection.
TaskStats<-
  function(res,section,era){
    data.frame(
      section=section,era=era,task=seq_along(res),
      secs=sapply(res,function(r){if(is.null(r$secs)){NA_real_}else{r$secs}}),
      peak.gb=sapply(res,function(r){if(is.null(r$peak.gb)){NA_real_}else{r$peak.gb}}),
      error=sapply(res,function(r){if(is.null(r$task.error)){NA_character_}else{r$task.error}}),
      stringsAsFactors=FALSE)}

# ---- Pooling helper (master) ------------------------------------------------
# rows: one row per era x imputation x <by>, with columns est, se, log.scale.
# Per era: RubinR across imputations (strict: an era with any failed
# imputation, i.e. a non-finite estimate or model SE, is NA). Across eras:
# MetaPoolIV (common effect, w = 1/se^2 of the Rubin model SEs) on the link
# scale, ONLY when both eras are finite with se > 0; otherwise the pooled row
# is NA and `pool.reason` says which era failed (D3: no single-era
# pass-through). ExpMeta for log-scale measures (ratio columns NA otherwise).
# Empty MetaPoolIV row (its columns, all NA), for a key that is not pooled.
MetaNA<-
  function(k.dropped){
    data.frame(k=NA_integer_,k.dropped=as.integer(k.dropped),method="common",
               estimate=NA_real_,se=NA_real_,ci.lo=NA_real_,ci.hi=NA_real_,
               z=NA_real_,p.value=NA_real_,Q=NA_real_,Q.df=NA_integer_,Q.p=NA_real_,
               I2=NA_real_,H2=NA_real_,tau2=NA_real_,stringsAsFactors=FALSE)}
PoolRubinMeta<-
  function(rows,by){
    stopifnot("log.scale" %in% names(rows))
    .keys<-unique(rows[,c(by,"log.scale"),drop=FALSE])
    stopifnot(!anyDuplicated(.keys[,by,drop=FALSE]))
    .era<-list(); .pool<-list()
    for(.i in seq_len(nrow(.keys))){
      .sel<-Reduce(`&`,lapply(by,function(b){rows[[b]]==.keys[[b]][.i]}))
      .s<-rows[.sel,]
      .lg<-.keys$log.scale[.i]
      .e<-do.call(rbind,lapply(1:2,function(e){
        .x<-.s[.s$era==e,]
        .r<-if(nrow(.x)<N.impute||any(!is.finite(.x$est))||any(!is.finite(.x$se))){
          c(NA_real_,NA_real_)}else{RubinR(.x$est,.x$se)}
        data.frame(.keys[.i,,drop=FALSE],era=e,m=nrow(.x),
                   m.failed=N.impute-sum(is.finite(.x$est)&is.finite(.x$se)),
                   estimate=.r[1],se=.r[2],
                   ci.lo=.r[1]-qnorm(0.975)*.r[2],ci.hi=.r[1]+qnorm(0.975)*.r[2],
                   row.names=NULL)}))
      .e$ratio<-if(.lg){exp(.e$estimate)}else{NA_real_}
      .e$ratio.lo<-if(.lg){exp(.e$ci.lo)}else{NA_real_}
      .e$ratio.hi<-if(.lg){exp(.e$ci.hi)}else{NA_real_}
      .era[[.i]]<-.e
      .fin<-is.finite(.e$estimate)&is.finite(.e$se)&.e$se>0
      .m<-if(all(.fin)){MetaPoolIV(est=.e$estimate,se=.e$se)}else{MetaNA(sum(!.fin))}
      if(.lg){.m<-ExpMeta(.m)}else{.m$ratio<-NA_real_;.m$ratio.lo<-NA_real_;.m$ratio.hi<-NA_real_}
      .m$pool.reason<-
        if(all(.fin)){NA_character_}else if(!any(.fin)){"not pooled: both eras not finite"}else{
          paste0("not pooled: era ",paste(.e$era[!.fin],collapse=",")," not finite")}
      .pool[[.i]]<-data.frame(.keys[.i,,drop=FALSE],.m,row.names=NULL)}
    list(era=do.call(rbind,.era),pooled=do.call(rbind,.pool))}

# Convergence diagnostics, as the pillars record them (glmmTMB convcode /
# pdHess, bam converged) plus fit errors and non-finite model SEs. Listed
# only; a listed fit still enters the pools when its estimate and SE are
# finite (Analysis.R pools every fit).
FitFailures<-
  function(rows){
    rows[(rows$tmb.convcode %in% setdiff(0:99,0))|(rows$tmb.pdHess %in% FALSE)|
           (rows$bam.converged %in% FALSE)|!is.na(rows$error)|
           (is.finite(rows$est)&!is.finite(rows$se)),,drop=FALSE]}
# Distinct warning messages with their counts (diagnostic only).
WarningTable<-
  function(rows){
    .w<-unlist(strsplit(rows$warnings[nzchar(rows$warnings)]," | ",fixed=TRUE))
    if(length(.w)==0){return(data.frame(warning=character(0),n=integer(0)))}
    .t<-sort(table(.w),decreasing=TRUE)
    data.frame(warning=names(.t),n=as.integer(.t),stringsAsFactors=FALSE)}

SectionDone<-function(sec){
  .sz<-file.size(ExplFile(paste0("Expl",sec)))
  !is.na(.sz)&&.sz>0}

Expl.timing<-data.frame()
Expl.tasks<-data.frame()
TimeIt<-function(sec,era,t0,res=NULL){
  .ts<-if(is.null(res)){NULL}else{TaskStats(res,sec,era)}
  if(!is.null(.ts)){Expl.tasks<<-rbind(Expl.tasks,.ts)}
  Expl.timing<<-rbind(Expl.timing,data.frame(
    section=sec,era=era,wall.s=as.numeric(difftime(Sys.time(),t0,units="secs")),
    n.tasks=if(is.null(.ts)){NA_integer_}else{nrow(.ts)},
    task.s.sum=if(is.null(.ts)){NA_real_}else{sum(.ts$secs,na.rm=TRUE)},
    task.s.max=if(is.null(.ts)){NA_real_}else{max(.ts$secs,na.rm=TRUE)},
    task.peak.gb.max=if(is.null(.ts)){NA_real_}else{max(.ts$peak.gb,na.rm=TRUE)},
    master.peak.gb=VmHWM()))}

# Covariate pieces (pillar set; cov.list from the production workspace):
# CovFixc, CovFixn, PSFormula, AdjRhs are in functions_expl.R.

###############################################################################
# E4 indicator construction (needed by E2 and E4)
###############################################################################
# InRange, LECategory, E4.cats, E4.unknown and E4BuildIndicators() are in
# functions_expl.R (code-to-site maps and the raw-file row-identity asserts).
if(any(c("E2","E4") %in% Expl.sections)&&
   !all(sapply(intersect(c("E2","E4"),Expl.sections),SectionDone))){
  .e4<-E4BuildIndicators(ListTIS.0,loader=LoadChecked)
  E4.ind<-.e4$ind; E4.codemap<-.e4$codemap
  rm(.e4); invisible(gc())
  # Attach to every imputation (codes are not imputed; rows map by CanonRow).
  for(N.df in 1:2){
    for(N.id in 1:N.impute){
      ListTIS.3[[N.df]][[N.id]]<-
        left_join(ListTIS.3[[N.df]][[N.id]],E4.ind[[N.df]],by="CanonRow")}
    ListTIS.3.naive[[N.df]]<-
      left_join(ListTIS.3.naive[[N.df]],E4.ind[[N.df]],by="CanonRow")}
}

###############################################################################
# Main PS refit (needed by E0 cross-check, E2, E3, E4)
###############################################################################
# fit_ps_glmm with the Analysis.R PS formula (Analysis.R:336-345), per era x
# imputation over the full Age > 15 population; sIPW with the Analysis.R
# formula. Cached; reused on restart.
NeedPS<-any(sapply(intersect(c("E0","E2","E3","E4"),Expl.sections),
                   function(s){!SectionDone(s)}))
if(NeedPS){
  .f<-ExplFile("ExplPS")
  if(!is.na(file.size(.f))&&file.size(.f)>0){
    LogLine(Expl.log,"PS: cache found, loading",basename(.f))
    LoadChecked(.f,environment())
  }else{
    LogLine(Expl.log,"PS start")
    TaskPS<-
      function(task){
        .d<-ListTIS.3[[task$era]][[task$imp]]
        .r<-FitPS(PSFormula(task$era),.d)
        .r$CanonRow<-.d$CanonRow
        .r}
    Expl.PS<-list(); Expl.PSdiag<-data.frame(); .t0s<-Sys.time()
    for(N.df in 1:2){
      .t0<-Sys.time(); LogLine(Expl.log,"PS era",N.df,"start")
      .res<-RunQueue(lapply(1:N.impute,function(i){list(era=N.df,imp=i)}),
                     TaskPS,paste0("PS.era",N.df))
      if(any(sapply(.res,function(r){!is.null(r$task.error)||is.null(r$PS)})))
        stop("PS refit failed in era ",N.df,"; see ",Expl.log)
      Expl.PS[[N.df]]<-lapply(.res,function(r){data.frame(CanonRow=r$CanonRow,PS=r$PS)})
      Expl.PSdiag<-rbind(Expl.PSdiag,do.call(rbind,lapply(seq_along(.res),function(i){
        data.frame(era=N.df,imp=i,convcode=.res[[i]]$convcode,pdHess=.res[[i]]$pdHess,
                   warnings=paste(.res[[i]]$warnings,collapse=" | "),secs=.res[[i]]$secs)})))
      TimeIt("PS",N.df,.t0,.res)
      LogLine(Expl.log,"PS era",N.df,"end")}
    TimeIt("PS",NA,.t0s)
    save(Expl.PS,Expl.PSdiag,file=.f)
    LogLine(Expl.log,"PS end; saved",basename(.f))}
  for(N.df in 1:2){
    for(N.id in 1:N.impute){
      stopifnot(identical(Expl.PS[[N.df]][[N.id]]$CanonRow,ListTIS.3[[N.df]][[N.id]]$CanonRow))
      ListTIS.3[[N.df]][[N.id]]$PS<-Expl.PS[[N.df]][[N.id]]$PS
      ListTIS.3[[N.df]][[N.id]]$sIPW<-
        sIPWof(ListTIS.3[[N.df]][[N.id]]$PS,ListTIS.3[[N.df]][[N.id]]$CM_Stroke)}}
}

###############################################################################
# E0  Population check
###############################################################################
# N with Age > 15 and N stroke per imputation; the across-imputation mean is
# compared with Results[[1]] of Results20260924.RData. The refitted sIPW is
# cross-checked against Results[[2]] (after-IPW N and Kish ESS, Analysis.R:
# 466-511); both match exactly only on the m30 input that produced Results.
if("E0" %in% Expl.sections&&!SectionDone("E0")){
  .t0<-Sys.time(); LogLine(Expl.log,"E0 start")
  .R<-new.env(); LoadChecked(results.file(),.R)
  .perimp<-do.call(rbind,lapply(1:2,function(N.df){
    do.call(rbind,lapply(1:N.impute,function(N.id){
      .d<-ListTIS.3[[N.df]][[N.id]]
      .A<-.d$CM_Stroke=="Yes"
      data.frame(era=N.df,imp=N.id,N.age16=nrow(.d),N.stroke=sum(.A),
                 sIPW.sum.stroke=sum(.d$sIPW[.A]),sIPW.sum.control=sum(.d$sIPW[!.A]),
                 ESS.stroke=sum(.d$sIPW[.A])^2/sum(.d$sIPW[.A]^2),
                 ESS.control=sum(.d$sIPW[!.A])^2/sum(.d$sIPW[!.A]^2))}))}))
  .cmp<-do.call(rbind,lapply(1:2,function(N.df){
    .ref<-.R$Results[[1]][[N.df]][2,"Included"]   # row 2 = "Aged >=16"
    .x<-.perimp[.perimp$era==N.df,]
    .mine<-mean(.x$N.age16)
    # MIweights exactly as Analysis.R:180-195; Results[[2]] sums over
    # imputations with these weights (Analysis.R:481-511).
    .miw<-mean(.x$N.age16)/.x$N.age16/N.impute
    # Exposure column of Results[[2]]: "History of stroke" after a rebuild of
    # Analysis.R (TIS-MS-LABELS-20261202-A), "Preinjury stroke" in older files.
    .sc<-intersect(c("History of stroke","Preinjury stroke"),colnames(.R$Results[[2]]))[1]
    data.frame(era=N.df,label=EraLabel[N.df],mean.N.age16=.mine,
               Results1.included=.ref,difference=.mine-.ref,
               exact.match=isTRUE(all.equal(.mine,.ref,tolerance=0)),
               mean.N.stroke=mean(.x$N.stroke),
               Results2.before.stroke=.R$Results[[2]][1+N.df,.sc],
               after.IPW.stroke=round(sum(.miw*.x$sIPW.sum.stroke)),
               Results2.after.stroke=.R$Results[[2]][5+N.df,.sc],
               after.IPW.control=round(sum(.miw*.x$sIPW.sum.control)),
               Results2.after.control=.R$Results[[2]][5+N.df,"Control"],
               ESS.stroke=round(sum(.miw*.x$ESS.stroke)),
               Results2.ESS.stroke=.R$Results[[2]][9+N.df,.sc],
               ESS.control=round(sum(.miw*.x$ESS.control)),
               Results2.ESS.control=.R$Results[[2]][9+N.df,"Control"])}))
  ExplE0<-list(per.imputation=.perimp,comparison=.cmp,input=Expl.input,N.impute=N.impute)
  TimeIt("E0",NA,.t0)
  save(ExplE0,file=ExplFile("ExplE0"))
  LogLine(Expl.log,"E0 end"); rm(.R)
}

###############################################################################
# E1  Sex-stratified analyses
###############################################################################
# Per era x imputation x sex: PS refitted with the pillar formula minus Gender,
# sIPW built within the stratum (Analysis.R formula over the stratum). All
# adjusted pillar estimands of Tables 2-4 plus the AIS cOR, covariates minus
# Gender. A covariate constant within a stratum (e.g. a CM_ item with no "Yes"
# in women) cannot enter a model and is dropped from that stratum's PS and
# outcome models; drops are recorded.
# Phase A (stratum PS) is cached in ExplE1PS_<input>_<tag>.RData.
E1.outcomes<-E1BuildOutcomes(VarsMechanism.df,VarsSeverity.df,VarsOutcome.df)
E1.vars<-unique(E1.outcomes[,c("pillar","var")])

# Stratum data as the children see it: rows of one sex, unused factor levels
# dropped, the within-stratum constant covariates identified (E1StratumData,
# functions_expl.R).
E1Stratum<-
  function(N.df,N.id,sex){
    E1StratumData(ListTIS.3[[N.df]][[N.id]],sex,CovFixn(N.df))}

if("E1" %in% Expl.sections&&!SectionDone("E1")){
  .t0s<-Sys.time(); LogLine(Expl.log,"E1 start")
  .grid<-expand.grid(imp=1:N.impute,sex=c("Male","Female"),stringsAsFactors=FALSE)
  # Phase A: stratum PS
  .fps<-ExplFile("ExplE1PS")
  if(!is.na(file.size(.fps))&&file.size(.fps)>0){
    LogLine(Expl.log,"E1 PS: cache found, loading",basename(.fps))
    LoadChecked(.fps,environment())
  }else{
    TaskE1PS<-
      function(task){
        .s<-E1Stratum(task$era,task$imp,task$sex)
        .ps<-FitPS(E1PSFormula(task$era,.s$covs),.s$d)
        list(CanonRow=.s$d$CanonRow,
             sIPW=if(is.null(.ps$PS)){NULL}else{sIPWof(.ps$PS,.s$d$CM_Stroke)},
             diag=data.frame(era=task$era,imp=task$imp,sex=task$sex,n=nrow(.s$d),
                             n.stroke=sum(.s$d$CM_Stroke=="Yes"),
                             convcode=.ps$convcode,pdHess=.ps$pdHess,error=.ps$error,
                             warnings=paste(.ps$warnings,collapse=" | "),
                             dropped=paste(.s$const,collapse=","),
                             sIPW.max=if(is.null(.ps$PS)){NA_real_}else{
                               max(sIPWof(.ps$PS,.s$d$CM_Stroke))}))}
    E1.sIPW<-list(); E1.psdiag<-data.frame()
    for(N.df in 1:2){
      .t0<-Sys.time(); LogLine(Expl.log,"E1 PS era",N.df,"start")
      .res<-RunQueue(lapply(seq_len(nrow(.grid)),function(i){
        list(era=N.df,imp=.grid$imp[i],sex=.grid$sex[i])}),
        TaskE1PS,paste0("E1PS.era",N.df))
      if(any(sapply(.res,function(r){!is.null(r$task.error)||is.null(r$sIPW)})))
        stop("E1 stratum PS failed in era ",N.df,"; see ",Expl.log)
      E1.sIPW[[N.df]]<-lapply(.res,function(r){list(CanonRow=r$CanonRow,sIPW=r$sIPW)})
      E1.psdiag<-rbind(E1.psdiag,do.call(rbind,lapply(.res,`[[`,"diag")))
      TimeIt("E1PS",N.df,.t0,.res)
      LogLine(Expl.log,"E1 PS era",N.df,"end")}
    save(E1.sIPW,E1.psdiag,file=.fps)}
  # Phase B: outcome models, one task per era x imputation x sex x outcome
  TaskE1<-
    function(task){
      .s<-E1Stratum(task$era,task$imp,task$sex)
      .w<-E1.sIPW[[task$era]][[task$g]]
      stopifnot(identical(.w$CanonRow,.s$d$CanonRow))
      .d<-.s$d; .d$sIPW<-.w$sIPW; .d$.W<-.d$sIPW
      .rhs<-E1AdjRhs(task$era,.s$covs)
      .key<-data.frame(era=task$era,imp=task$imp,sex=task$sex)
      .o<-E1.outcomes[E1.outcomes$var==task$var,]
      .rows<-do.call(rbind,lapply(seq_len(nrow(.o)),function(i){
        if(.o$scale[i]=="cOR"){
          .lev<-LevelsAIS.list[[as.integer(sub("MaxAIS","",.o$var[i]))]]
          .d$AISoutcome<-as.integer(factor(.d[[.o$var[i]]],levels=.lev))
          .d$AISweights<-.d$sIPW/mean(.d$sIPW)
          .r<-FitBamOcat(paste0("AISoutcome ~ ",.rhs," + s(InstituteID,bs=\"re\")"),
                         .d,length(.lev))
        }else{
          .r<-FitPair(.o$response[i],.rhs,.d,.o$scale[i])}
        Row(.key,.o$var[i],.o$scale[i],.r)}))
      list(rows=.rows)}
  .rows<-data.frame(); .errs<-character(0)
  for(N.df in 1:2){
    .t0<-Sys.time(); LogLine(Expl.log,"E1 era",N.df,"start")
    .tg<-expand.grid(var=E1.vars$var,g=seq_len(nrow(.grid)),stringsAsFactors=FALSE)
    .res<-RunQueue(lapply(seq_len(nrow(.tg)),function(i){
      list(era=N.df,g=.tg$g[i],imp=.grid$imp[.tg$g[i]],sex=.grid$sex[.tg$g[i]],
           var=.tg$var[i])}),
      TaskE1,paste0("E1.era",N.df))
    for(r in .res){
      if(!is.null(r$task.error)){.errs<-c(.errs,r$task.error);next}
      .rows<-rbind(.rows,r$rows)}
    TimeIt("E1",N.df,.t0,.res)
    LogLine(Expl.log,"E1 era",N.df,"end")}
  .rows<-merge(.rows,unique(E1.outcomes[,c("pillar","var","scale")]),by=c("var","scale"))
  .rows$log.scale<-.rows$scale %in% c("RR","cOR")
  .pool<-lapply(c("Male","Female"),function(s){
    .p<-PoolRubinMeta(.rows[.rows$sex==s,],by=c("pillar","var","scale"))
    .p$era$sex<-s; .p$pooled$sex<-s; .p})
  names(.pool)<-c("Male","Female")
  # Heterogeneity between sexes on the pooled link scale (descriptive only).
  .h<-merge(.pool$Male$pooled[,c("pillar","var","scale","estimate","se")],
            .pool$Female$pooled[,c("pillar","var","scale","estimate","se")],
            by=c("pillar","var","scale"),suffixes=c(".male",".female"))
  .h$diff<-.h$estimate.male-.h$estimate.female
  .h$diff.se<-sqrt(.h$se.male^2+.h$se.female^2)
  .h$z<-.h$diff/.h$diff.se
  .h$p.value<-2*pnorm(-abs(.h$z))
  ExplE1<-list(fits=.rows,ps.diag=E1.psdiag,
               era=rbind(.pool$Male$era,.pool$Female$era),
               pooled=rbind(.pool$Male$pooled,.pool$Female$pooled),
               heterogeneity=.h,failures=FitFailures(.rows),
               warnings=WarningTable(.rows),task.errors=.errs,
               outcomes=E1.outcomes,N.impute=N.impute)
  save(ExplE1,file=ExplFile("ExplE1"))
  TimeIt("E1",NA,.t0s)
  LogLine(Expl.log,"E1 end; failures",nrow(ExplE1$failures),"task errors",length(.errs))
}

###############################################################################
# E2  Continuous-age effect modification (MSM)
###############################################################################
# SW = P(A | ns(Age,3)) / P(A | L), P(A | L) = the main PS (refit above),
# P(A | ns(Age,3)) a logistic glm in the same imputation. Outcome MSM
#   glmmTMB(Y ~ CM_Stroke * ns(Age,3) + (1|InstituteID), binomial, weights SW);
#   the full fixed-effect model vcov of that fit, vcov(fit)$cond, drives the
#   grid delta method and the D1 interaction test (as ClusterBootstrapExt.R).
# One ns basis everywhere: knots fixed from the pooled-era observed Age
# (naive Age > 15 of both eras), ns(df = 3) placement (interior knots at the
# 1/3 and 2/3 quantiles, boundary knots at the range). The basis columns are
# materialised as AgeB1..AgeB3, so every era and imputation uses the identical
# basis and the grid prediction is a plain model-matrix product.
# E2BuildBasis, E2Basis, E2.grid, E2.outcomes, E2.rhs, E2Grid are in
# functions_expl.R.
E2.basis<-
  E2BuildBasis(c(ListTIS.3.naive[[1]]$Age,ListTIS.3.naive[[2]]$Age))
E2.B<-function(age){E2Basis(age,E2.basis)}

# D1 multi-parameter Wald test (Li, Raghunathan & Rubin 1991), as in
# van Buuren, Flexible Imputation of Missing Data, section 5.3.
D1Test<-
  function(Qs,Us){
    m<-length(Qs); k<-length(Qs[[1]])
    Qbar<-Reduce(`+`,Qs)/m; Ubar<-Reduce(`+`,Us)/m
    B<-Reduce(`+`,lapply(Qs,function(q){tcrossprod(q-Qbar)}))/(m-1)
    Ui<-solve(Ubar)
    r<-(1+1/m)*sum(diag(B%*%Ui))/k
    D1<-as.numeric(t(Qbar)%*%Ui%*%Qbar)/(k*(1+r))
    t<-k*(m-1)
    v<-if(r<=0){Inf}else if(t>4){4+(t-4)*(1+(1-2/t)/r)^2}else{t*(1+1/k)*(1+1/r)^2/2}
    data.frame(k=k,m=m,r=r,F=D1,df1=k,df2=v,p.value=pf(D1,k,v,lower.tail=FALSE))}

if("E2" %in% Expl.sections&&!SectionDone("E2")){
  .t0s<-Sys.time(); LogLine(Expl.log,"E2 start")
  # Stabilised MSM weights per era x imputation (master; one small glm each).
  E2.SW<-list(); .sw<-data.frame()
  for(N.df in 1:2){
    E2.SW[[N.df]]<-list()
    for(N.id in 1:N.impute){
      .d<-cbind(ListTIS.3[[N.df]][[N.id]][,c("CM_Stroke","PS")],
                E2.B(ListTIS.3[[N.df]][[N.id]]$Age))
      .num<-Collect(glm(I(CM_Stroke=="Yes") ~ AgeB1 + AgeB2 + AgeB3,
                        data=.d,family=binomial()))
      if(inherits(.num$value,"fitError")){stop("E2 numerator model: ",.num$value)}
      .pn<-fitted(.num$value)
      .A<-.d$CM_Stroke=="Yes"
      E2.SW[[N.df]][[N.id]]<-ifelse(.A,.pn/.d$PS,(1-.pn)/(1-.d$PS))
      .sw<-rbind(.sw,data.frame(era=N.df,imp=N.id,group=c("Yes","No"),
        mean=c(mean(E2.SW[[N.df]][[N.id]][.A]),mean(E2.SW[[N.df]][[N.id]][!.A])),
        max=c(max(E2.SW[[N.df]][[N.id]][.A]),max(E2.SW[[N.df]][[N.id]][!.A])),
        num.converged=isTRUE(.num$value$converged),
        num.warnings=paste(.num$warnings,collapse=" | ")))}}
  rm(.d,.num,.pn,.A)
  TaskE2<-
    function(task){
      .o<-E2.outcomes[E2.outcomes$outcome==task$outcome,]
      .d<-cbind(ListTIS.3[[task$era]][[task$imp]],E2.B(ListTIS.3[[task$era]][[task$imp]]$Age))
      .d$.W<-E2.SW[[task$era]][[task$imp]]
      if(.o$restrict.hascode&&E4.population=="hascode"){.d<-droplevels(.d[.d$HasCode,])}
      .r<-FitPair(.o$response,E2.rhs,.d,"BIN",keep=NULL)
      .key<-data.frame(era=task$era,imp=task$imp,outcome=.o$outcome)
      .diag<-data.frame(.key,n=.r$n,tmb.convcode=.r$tmb.convcode,tmb.pdHess=.r$tmb.pdHess,
                        se.source=.r$se.source,
                        V.finite=!is.null(.r$V)&&all(is.finite(.r$V)),error=.r$error,
                        warnings=paste(.r$warnings,collapse=" | "))
      if(is.null(.r$est)){return(list(diag=.diag,grid=NULL,Q=NULL,U=NULL,coef=NULL))}
      .b<-.r$est; .V<-.r$V
      .grid<-data.frame(.key,E2Grid(.b,.V,levels(.d$CM_Stroke),E2.basis))
      .int<-grep("^CM_StrokeYes:",names(.b))
      list(diag=.diag,grid=.grid,Q=.b[.int],U=.V[.int,.int,drop=FALSE],
           coef=rbind(est=.b,se=.r$se))}
  .grid<-data.frame(); .diag<-data.frame(); .errs<-character(0)
  .QU<-list(); .coefs<-list()
  for(N.df in 1:2){
    .t0<-Sys.time(); LogLine(Expl.log,"E2 era",N.df,"start")
    .tg<-expand.grid(outcome=Expl.E2.outcomes,imp=1:N.impute,stringsAsFactors=FALSE)
    .res<-RunQueue(lapply(seq_len(nrow(.tg)),function(i){
      list(era=N.df,imp=.tg$imp[i],outcome=.tg$outcome[i])}),
      TaskE2,paste0("E2.era",N.df))
    for(r in .res){
      if(!is.null(r$task.error)){.errs<-c(.errs,r$task.error);next}
      .diag<-rbind(.diag,r$diag)
      if(!is.null(r$grid)){
        .grid<-rbind(.grid,r$grid)
        .id<-paste(N.df,r$diag$outcome)
        .QU[[.id]]<-c(.QU[[.id]],list(list(Q=r$Q,U=r$U)))
        .coefs[[paste(.id,r$diag$imp)]]<-r$coef}}
    TimeIt("E2",N.df,.t0,.res)
    LogLine(Expl.log,"E2 era",N.df,"end")}
  .long<-rbind(
    data.frame(.grid[,c("era","imp","outcome","age")],measure="RD",
               est=.grid$RD,se=.grid$RD.se,log.scale=FALSE),
    data.frame(.grid[,c("era","imp","outcome","age")],measure="logRR",
               est=.grid$logRR,se=.grid$logRR.se,log.scale=TRUE))
  .pool<-PoolRubinMeta(.long,by=c("outcome","age","measure"))
  .int<-do.call(rbind,lapply(names(.QU),function(.id){
    .e<-as.integer(sub(" .*","",.id)); .o<-sub("^[0-9]+ ","",.id)
    .x<-.QU[[.id]]
    # An imputation with a non-finite model vcov leaves the era untested,
    # as a non-finite SE leaves the era's Rubin pool NA.
    if(length(.x)<N.impute||
       !all(vapply(.x,function(z){all(is.finite(z$Q))&&all(is.finite(z$U))},logical(1)))){
      return(data.frame(era=.e,outcome=.o,k=NA,m=length(.x),r=NA,
                        F=NA,df1=NA,df2=NA,p.value=NA))}
    data.frame(era=.e,outcome=.o,D1Test(lapply(.x,`[[`,"Q"),lapply(.x,`[[`,"U")))}))
  .fail<-.diag[(.diag$tmb.convcode %in% setdiff(0:99,0))|(.diag$tmb.pdHess %in% FALSE)|
                 (.diag$V.finite %in% FALSE)|!is.na(.diag$error),,drop=FALSE]
  .E2o<-if(setequal(Expl.E2.outcomes,E2.outcomes$outcome)){E2.outcomes}else{
    E2.outcomes[E2.outcomes$outcome %in% Expl.E2.outcomes,]}
  ExplE2<-list(basis=E2.basis,grid.ages=E2.grid,outcomes=.E2o,
               per.imputation=.grid,era=.pool$era,pooled=.pool$pooled,
               interaction.D1=.int,sw.summary=.sw,coefs=.coefs,fit.diag=.diag,
               failures=.fail,warnings=WarningTable(.diag),
               task.errors=.errs,N.impute=N.impute,population=E4.population)
  save(ExplE2,file=ExplFile("ExplE2"))
  TimeIt("E2",NA,.t0s)
  LogLine(Expl.log,"E2 end; failures",nrow(.fail),"task errors",length(.errs))
  rm(E2.SW)
}

###############################################################################
# E3  Cutpoint-specific binary outcomes, MaxAISk >= c
###############################################################################
# Registry-based MaxAIS (imputed values). A cell is fitted only if the stroke
# group of that era's NAIVE (observed, Age > 15) data has >= 20 events;
# otherwise it is stored as NE with the event count. RD / RR exactly as the
# in-hospital binary outcomes (existing sIPW, full pillar covariate set).
E3.min.events<-20
E3.cells<-E3BuildCells(ListTIS.3.naive,E3.min.events)

if("E3" %in% Expl.sections&&!SectionDone("E3")){
  .t0s<-Sys.time(); LogLine(Expl.log,"E3 start")
  TaskE3<-
    function(task){
      .d<-ListTIS.3[[task$era]][[task$imp]]; .d$.W<-.d$sIPW
      .resp<-E3Response(task$region,task$cut)
      .key<-data.frame(era=task$era,imp=task$imp,region=task$region,cut=task$cut)
      .rhs<-AdjRhs(task$era)
      list(rows=rbind(
        Row(.key,"MaxAIS","RD",FitPair(.resp,.rhs,.d,"RD")),
        Row(.key,"MaxAIS","RR",FitPair(.resp,.rhs,.d,"RR"))))}
  .rows<-data.frame(); .errs<-character(0)
  for(N.df in 1:2){
    .t0<-Sys.time(); LogLine(Expl.log,"E3 era",N.df,"start")
    .cells<-E3.cells[E3.cells$era==N.df&E3.cells$fit,]
    .tg<-expand.grid(cell=seq_len(nrow(.cells)),imp=1:N.impute)
    .res<-RunQueue(lapply(seq_len(nrow(.tg)),function(i){
      list(era=N.df,imp=.tg$imp[i],region=.cells$region[.tg$cell[i]],
           cut=.cells$cut[.tg$cell[i]])}),
      TaskE3,paste0("E3.era",N.df))
    for(r in .res){
      if(!is.null(r$task.error)){.errs<-c(.errs,r$task.error);next}
      .rows<-rbind(.rows,r$rows)}
    TimeIt("E3",N.df,.t0,.res)
    LogLine(Expl.log,"E3 era",N.df,"end")}
  .rows$log.scale<-.rows$scale=="RR"
  .pool<-PoolRubinMeta(.rows,by=c("region","cut","scale"))
  ExplE3<-list(cells=E3.cells,NE=E3.cells[!E3.cells$fit,],fits=.rows,
               era=.pool$era,pooled=.pool$pooled,
               failures=FitFailures(.rows),warnings=WarningTable(.rows),
               task.errors=.errs,min.events=E3.min.events,N.impute=N.impute)
  save(ExplE3,file=ExplFile("ExplE3"))
  TimeIt("E3",NA,.t0s)
  LogLine(Expl.log,"E3 end; failures",nrow(ExplE3$failures),"task errors",length(.errs))
}

###############################################################################
# E4  Lower-extremity injury-site breakdown
###############################################################################
# Population (E4.population): "all" = every Age > 15 patient; a patient with
# no code rows (NoCode) is 0 for every site and 1 for "unknown". "hascode" =
# Age > 15 patients with >= 1 AIS code row (any chapter); NoCode patients are
# excluded (count reported). Existing sIPW (main PS, not re-estimated, not
# renormalised to the restricted population). RD / RR as the in-hospital
# binary outcomes (full pillar covariate set).
if("E4" %in% Expl.sections&&!SectionDone("E4")){
  .t0s<-Sys.time(); LogLine(Expl.log,"E4 start")
  TaskE4<-
    function(task){
      .d<-ListTIS.3[[task$era]][[task$imp]]
      if(E4.population=="hascode"){.d<-droplevels(.d[.d$HasCode,])}
      .d$.W<-.d$sIPW
      .key<-data.frame(era=task$era,imp=task$imp)
      .resp<-paste0("as.numeric(",task$cat,")")
      .rhs<-AdjRhs(task$era)
      list(rows=rbind(
        Row(.key,task$cat,"RD",FitPair(.resp,.rhs,.d,"RD")),
        Row(.key,task$cat,"RR",FitPair(.resp,.rhs,.d,"RR"))))}
  .rows<-data.frame(); .errs<-character(0)
  for(N.df in 1:2){
    .t0<-Sys.time(); LogLine(Expl.log,"E4 era",N.df,"start")
    .tg<-expand.grid(cat=E4.fit.cats,imp=1:N.impute,stringsAsFactors=FALSE)
    .res<-RunQueue(lapply(seq_len(nrow(.tg)),function(i){
      list(era=N.df,imp=.tg$imp[i],cat=.tg$cat[i])}),
      TaskE4,paste0("E4.era",N.df))
    for(r in .res){
      if(!is.null(r$task.error)){.errs<-c(.errs,r$task.error);next}
      .rows<-rbind(.rows,r$rows)}
    TimeIt("E4",N.df,.t0,.res)
    LogLine(Expl.log,"E4 era",N.df,"end")}
  .rows$log.scale<-.rows$scale=="RR"
  .pool<-PoolRubinMeta(.rows,by=c("var","scale"))
  # Excluded (no code rows; 0 under "all") and weighted/unweighted proportions
  # over the E4 population, per era x exposure x imputation, then the mean over
  # imputations.
  .desc<-do.call(rbind,lapply(1:2,function(N.df){
    do.call(rbind,lapply(1:N.impute,function(N.id){
      .d<-ListTIS.3[[N.df]][[N.id]]
      do.call(rbind,lapply(c("Yes","No"),function(g){
        .a<-.d[.d$CM_Stroke==g,]
        .h<-if(E4.population=="hascode"){.a[.a$HasCode,]}else{.a}
        data.frame(era=N.df,imp=N.id,CM_Stroke=g,N=nrow(.a),N.excluded=nrow(.a)-nrow(.h),
                   N.included=nrow(.h),cat=E4.fit.cats,
                   n.unweighted=sapply(E4.fit.cats,function(k){sum(.h[[k]])}),
                   prop.unweighted=sapply(E4.fit.cats,function(k){mean(.h[[k]])}),
                   prop.weighted=sapply(E4.fit.cats,function(k){sum(.h$sIPW*.h[[k]])/sum(.h$sIPW)}),
                   NFS.share.unweighted=sum(.h$femur_NFS)/sum(.h$femur_any),
                   NFS.share.weighted=sum(.h$sIPW*.h$femur_NFS)/sum(.h$sIPW*.h$femur_any),
                   row.names=NULL)}))}))}))
  .descm<-aggregate(cbind(N,N.excluded,N.included,n.unweighted,prop.unweighted,
                          prop.weighted,NFS.share.unweighted,NFS.share.weighted)~
                      era+CM_Stroke+cat,data=.desc,FUN=mean)
  # Naive (observed, unweighted) patient counts for the audit: whole era (all
  # registered patients) and the naive Age > 15 population.
  .ac<-c("HasCode",E4.fit.cats,"femur_any.no851818")
  .naive<-do.call(rbind,lapply(1:2,function(N.df){
    rbind(
      data.frame(era=N.df,population="whole era (registered)",cat=.ac,
                 n=colSums(E4.ind[[N.df]][,.ac]),row.names=NULL),
      data.frame(era=N.df,population="naive Age > 15",cat=.ac,
                 n=colSums(ListTIS.3.naive[[N.df]][,.ac]),row.names=NULL))}))
  ExplE4<-list(codemap=E4.codemap,fits=.rows,era=.pool$era,pooled=.pool$pooled,
               descriptive.per.imp=.desc,descriptive=.descm,naive.counts=.naive,
               failures=FitFailures(.rows),warnings=WarningTable(.rows),
               task.errors=.errs,N.impute=N.impute,population=E4.population)
  save(ExplE4,file=ExplFile("ExplE4"))
  TimeIt("E4",NA,.t0s)
  LogLine(Expl.log,"E4 end; failures",nrow(ExplE4$failures),"task errors",length(.errs))
}

# Timing / memory record of THIS invocation (a restart writes its own; earlier
# invocations' records are kept under a numbered suffix).
Expl.timing$input<-Expl.input
.ft<-ExplFile("ExplTiming")
if(!is.na(file.size(.ft))){
  .ft<-sub("\\.RData$",paste0("_",format(Sys.time(),"%Y%m%d%H%M%S"),".RData"),.ft)}
save(Expl.timing,Expl.tasks,file=.ft)
print(Expl.timing)
LogLine(Expl.log,"==== run end")
