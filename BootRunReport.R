# BootRunReport.R (TraumaInStroke)
# Completion hook for the ClusterBootstrap.R production run: writes the
# run RECORD to report.md (overwriting, per the repo report convention)
# and commits it, so the outcome of a ~6.6-day detached run is visible
# from any machine via git. It records facts only — timing, coverage,
# convergence, memory, percentile tables — and does NOT interpret them.
#
# NAME / LOCATION. Tracked at the project root alongside
# ClusterBootstrap.R: the hook is a production pipeline step (the
# guarded alternative is a silent six-day failure), not an experiment,
# so it does not belong in scratch/. The Boot* prefix keeps the
# bootstrap family together; Analysis* is avoided because that prefix
# now signals deprecated variants.
#
# INVOCATION (by scratch/prod_b1000_launch.sh, on BOTH driver exits):
#   Rscript BootRunReport.R <tag> [driver.log] [report.path] [cells.file]
# Success vs abort is detected from the on-disk artifacts (combined
# cells file present or not), never from the caller, so the hook also
# works standalone after a crash or from a later session.
# report.path (default "report.md"): any OTHER value is a DRY RUN —
# the report is written there and the git step is skipped entirely.
# cells.file (optional): a PRE-COMBINED cells file, i.e. CombineBootRuns()
# output saved as BootCells/BootIterMeta. It overrides the by-tag search,
# because such a run spans two tags and neither tag's wave files are its
# provenance; <tag> then only names the report.
#
# GIT (constraints fixed at launch): stage report.md ONLY, by explicit
# path (never `git add -A`); if anything is already staged, write the
# report but SKIP the commit and say so in the report; a failed push is
# recorded in this script's log (stdout) and NOT retried.

# DeepOcean's project root; on other hosts (the MacBook) the working
# directory is already the project root, so the setwd is skipped.
if(dir.exists("/home/wstonemd/RProjects/TraumaInStroke")){
  setwd("/home/wstonemd/RProjects/TraumaInStroke")}
.args<-commandArgs(trailingOnly=TRUE)
RunTag   <-if(length(.args)>=1){.args[1]}else{"prod1000"}
DriverLog<-if(length(.args)>=2){.args[2]}else{NA_character_}
ReportPath<-if(length(.args)>=3){.args[3]}else{"report.md"}
CellsFile <-if(length(.args)>=4){.args[4]}else{NA_character_}
DryRun<-!identical(ReportPath,"report.md")

# BootPercentileTable + path helpers come from the harness itself (no
# restated logic); source() only defines functions.
source("ClusterBootstrap.R")

PredictedSecsPerIter<-567.0   # BOOT-HARNESS-7a15 PART C1
SuccessThreshold<-0.80        # pre-specified per-cell replicate success

###############################################################################
# Load artifacts (success: combined cells file; abort: wave files)
###############################################################################
.boot.dir<-paste0(data.loc(),"boot/")
.cells.f<-sort(list.files(.boot.dir,
  pattern=sprintf("^boot_%s_cells_.*\\.RData$",RunTag),full.names=TRUE))
.wave.f<-sort(list.files(.boot.dir,
  pattern=sprintf("^boot_%s_wave[0-9]+\\.RData$",RunTag),full.names=TRUE))
if(!is.na(CellsFile)){
  if(!file.exists(CellsFile)){stop("cells file not found: ",CellsFile)}
  .cells.f<-CellsFile
  .wave.f<-character(0)}   # a combined run has no wave files of its own
Completed<-length(.cells.f)>0
BootCells<-NULL;BootIterMeta<-NULL
if(Completed){
  load(.cells.f[length(.cells.f)])  # BootCells,BootIterMeta,BootDetails,seed,tag
}else if(length(.wave.f)>0){
  .payloads<-list()
  for(.f in .wave.f){
    .e<-new.env();load(.f,envir=.e)
    .payloads<-c(.payloads,get(".res",envir=.e))}
  BootCells<-do.call(rbind,lapply(.payloads,function(.r){.r$cells}))
  BootIterMeta<-
    do.call(rbind,lapply(.payloads,function(.r){
      data.frame(iteration=.r$iteration,imp=.r$imp,secs=.r$secs,
                 vmhwm.kb=.r$vmhwm.kb,stringsAsFactors=FALSE)}))}

###############################################################################
# Progress log: start/end/target-B; local log timestamps -> UTC
###############################################################################
.prog<-tryCatch(readLines(paste0(logs.loc(),"boot_progress.txt")),
                error=function(e){character(0)})
.l.start<-grep(sprintf("run start tag=%s ",RunTag),.prog,value=TRUE)
.l.end  <-grep(sprintf("run end tag=%s ",RunTag),.prog,value=TRUE)
ParseTS<-function(.line){as.POSIXct(substr(.line,1,19),tz=Sys.timezone())}
ToUTC<-function(.t){format(.t,"%Y-%m-%dT%H:%M:%SZ",tz="UTC")}
T.start<-if(length(.l.start)>0){ParseTS(.l.start[1])}else{NA}
T.end<-
  if(length(.l.end)>0){ParseTS(.l.end[length(.l.end)])
  }else if(length(.wave.f)>0){          # abort: last persisted evidence
    as.POSIXct(max(file.mtime(.wave.f)))
  }else if(length(.prog)>0){ParseTS(.prog[length(.prog)])}else{NA}
B.target<-
  if(length(.l.start)>0){
    as.integer(sub(".* B=([0-9]+) .*","\\1",.l.start[1]))}else{NA_integer_}
B.done<-if(!is.null(BootCells)){length(unique(BootCells$iteration))}else{0L}
Waves.expected<-if(is.na(B.target)){NA_integer_}else{ceiling(B.target/20)}
Wall.secs<-
  if(inherits(T.start,"POSIXct")&&inherits(T.end,"POSIXct")){
    as.numeric(difftime(T.end,T.start,units="secs"))}else{NA_real_}

###############################################################################
# Host / git facts
###############################################################################
GitOut<-function(...){
  .o<-suppressWarnings(system2("git",c(...),stdout=TRUE,stderr=TRUE))
  paste(.o,collapse="\n")}
Hostname<-as.character(Sys.info()["nodename"])
Branch<-GitOut("rev-parse","--abbrev-ref","HEAD")
HeadSHA<-GitOut("rev-parse","--short","HEAD")
StagedFiles<-
  suppressWarnings(system2("git",c("diff","--cached","--name-only"),stdout=TRUE))
CommitAllowed<-(length(StagedFiles)==0)&&!DryRun

###############################################################################
# Summaries (all guarded: BootCells may be NULL after an early abort)
###############################################################################
Num<-function(x,d=4){formatC(x,format="f",digits=d)}
.conv<-NULL;.below<-NULL;.pct<-NULL;.pool<-NULL;.ps<-NULL
if(!is.null(BootCells)){
  .conv<-BootCells %>%
    dplyr::filter(pillar!="ps") %>%
    group_by(era,pillar,variable,rung) %>%
    summarise(n.ok=sum(status=="ok"),.groups="drop") %>%
    mutate(rate=n.ok/B.done)
  .below<-dplyr::filter(.conv,rate<SuccessThreshold)
  .ps<-BootCells %>% dplyr::filter(pillar=="ps") %>%
    group_by(era) %>% summarise(n.ok=sum(status=="ok"),.groups="drop")
  .pct<-BootPercentileTable(BootCells)
  # POOLING (pre-specified rules): an era-cell QUALIFIES when its
  # replicate success rate is >= 80%; a cell is pooled only when BOTH
  # eras qualify. Pooled per replicate on the link scale with the
  # common-effect inverse-variance weights of MetaPoolIV
  # (BeforeAnalysis.R), over replicates where both eras' fits are ok
  # with finite positive SEs; the interval is the percentile over the
  # pooled replicates.
  .qual.both<-.conv %>%
    dplyr::filter(rate>=SuccessThreshold) %>%
    group_by(pillar,variable,rung) %>% dplyr::filter(dplyr::n()==2) %>%
    ungroup() %>% distinct(pillar,variable,rung)
  .ok<-BootCells %>%
    dplyr::filter(pillar!="ps",status=="ok",
                  is.finite(estimate),is.finite(std.error),std.error>0)
  .j<-inner_join(
    dplyr::filter(.ok,era==1),dplyr::filter(.ok,era==2),
    by=c("iteration","pillar","variable","rung"),suffix=c(".1",".2")) %>%
    semi_join(.qual.both,by=c("pillar","variable","rung")) %>%
    mutate(.w1=1/std.error.1^2,.w2=1/std.error.2^2,
           est.pool=(.w1*estimate.1+.w2*estimate.2)/(.w1+.w2))
  .pool<-.j %>% group_by(pillar,variable,rung) %>%
    summarise(
      B.ok=dplyr::n(),
      est.median=median(est.pool),
      ci.lo=quantile(est.pool,.025,names=FALSE),
      ci.hi=quantile(est.pool,.975,names=FALSE),.groups="drop")}

###############################################################################
# Compose report.md
###############################################################################
L<-character(0)
Add<-function(...){L<<-c(L,sprintf(...))}
Add("# Cluster Bootstrap Production Run — B=%s (tag `%s`)",
    ifelse(is.na(B.target),"?",B.target),RunTag)
Add("")
Add("- AUDIT-TOKEN: `BOOT-PROD-%s`",RunTag)
Add("- STATUS: **%s**",
    if(Completed){"COMPLETED"}else{"ABORTED (see Abort section)"})
Add("- UTC: start %s, end %s",
    if(inherits(T.start,"POSIXct")){ToUTC(T.start)}else{"UNKNOWN"},
    if(inherits(T.end,"POSIXct")){ToUTC(T.end)}else{"UNKNOWN"})
Add("- hostname: `%s`",Hostname)
Add("- branch: `%s` (HEAD `%s` at report time)",Branch,HeadSHA)
Add("- seed 20260818; 20 workers, BLAS/OMP pinned to 1; wave.size 20;")
Add("  percentile intervals; failures recorded, not retried.")
Add("- This file is a RUN RECORD written by `BootRunReport.R`; it does")
Add("  not interpret the findings.")
Add("")
Add("## Timing")
Add("")
if(is.finite(Wall.secs)){
  Add("- wall: %.1f s (%.2f h; %.2f days)",
      Wall.secs,Wall.secs/3600,Wall.secs/86400)
  if(B.done>0){
    .spi<-Wall.secs/B.done
    Add("- effective: %.1f s/iter over %d iterations",.spi,B.done)
    Add("- vs predicted %.1f s/iter (BOOT-HARNESS-7a15): %+.1f%%",
        PredictedSecsPerIter,100*(.spi-PredictedSecsPerIter)/PredictedSecsPerIter)}
}else{Add("- wall time UNKNOWN (progress log incomplete)")}
Add("- waves completed: %d of %s; iterations with payloads: %d of %s",
    length(.wave.f),ifelse(is.na(Waves.expected),"?",Waves.expected),
    B.done,ifelse(is.na(B.target),"?",B.target))
Add("")
Add("## Memory")
Add("")
if(!is.null(BootIterMeta)&&any(is.finite(BootIterMeta$vmhwm.kb))){
  Add("- worker peak RSS (VmHWM): min %s MB, median %s MB, max %s MB",
      Num(min(BootIterMeta$vmhwm.kb,na.rm=TRUE)/1024,0),
      Num(median(BootIterMeta$vmhwm.kb,na.rm=TRUE)/1024,0),
      Num(max(BootIterMeta$vmhwm.kb,na.rm=TRUE)/1024,0))
}else{Add("- no memory telemetry recovered")}
Add("")
Add("## Convergence")
Add("")
if(!is.null(BootCells)){
  Add("- fits total: %d; ok: %d (replicate success rate %.2f%%)",
      nrow(dplyr::filter(BootCells,pillar!="ps")),
      sum(BootCells$status[BootCells$pillar!="ps"]=="ok"),
      100*mean(BootCells$status[BootCells$pillar!="ps"]=="ok"))
  for(.e in seq_len(nrow(.ps))){
    Add("- PS refits era %d: %d/%d ok",.ps$era[.e],.ps$n.ok[.e],B.done)}
  Add("- era-cells at 100%% (%d/%d ok): %d of %d",B.done,B.done,
      sum(.conv$n.ok==B.done),nrow(.conv))
  .imperf<-dplyr::filter(.conv,n.ok<B.done)
  if(nrow(.imperf)>0){
    Add("- era-cells with any failure:")
    for(.i in seq_len(nrow(.imperf))){
      Add("  - era %d %s `%s` k=%d: n.ok=%d/%d (%.1f%%)",
          .imperf$era[.i],.imperf$pillar[.i],.imperf$variable[.i],
          .imperf$rung[.i],.imperf$n.ok[.i],B.done,100*.imperf$rate[.i])}
  }else{Add("- era-cells with any failure: none")}
  if(nrow(.below)>0){
    Add("- era-cells BELOW the pre-specified %.0f%% threshold:",
        100*SuccessThreshold)
    for(.i in seq_len(nrow(.below))){
      Add("  - era %d %s `%s` k=%d: n.ok=%d/%d (%.1f%%)",
          .below$era[.i],.below$pillar[.i],.below$variable[.i],
          .below$rung[.i],.below$n.ok[.i],B.done,100*.below$rate[.i])}
  }else{
    Add("- era-cells below the pre-specified %.0f%% threshold: none",
        100*SuccessThreshold)}
}else{Add("- no cell payloads recovered")}
PctRows<-function(.d,.pooled=FALSE){
  for(.i in seq_len(nrow(.d))){
    Add("| %s | `%s` | %d | %d | %s | %s | %s |",
        if(.pooled){"pooled"}else{as.character(.d$era[.i])},
        .d$variable[.i],.d$rung[.i],.d$B.ok[.i],
        Num(.d$est.median[.i]),Num(.d$ci.lo[.i]),Num(.d$ci.hi[.i]))}}
if(!is.null(.pct)){
  Add("")
  Add("## Percentile intervals (2.5%% / 97.5%% over converged replicates)")
  Add("")
  Add("Estimates on the MODEL scale (log scale for ratio rungs);")
  Add("exponentiation stays downstream (MetaPoolIV/ExpMeta idiom).")
  Add("Pooled rows: both eras >= %.0f%% success; per-replicate",
      100*SuccessThreshold)
  Add("common-effect inverse-variance pooling (MetaPoolIV weights) over")
  Add("replicates where both eras converged; percentile over the pooled")
  Add("replicates.")
  for(.p in c("mechanism","severity","ais","outcome")){
    Add("")
    Add("### %s",.p)
    Add("")
    Add("| era | variable | k | B.ok | median | 2.5%% | 97.5%% |")
    Add("|---|---|---|---|---|---|---|")
    PctRows(dplyr::filter(.pct,pillar==.p) %>% arrange(era,variable,rung))
    .pp<-dplyr::filter(.pool,pillar==.p) %>% arrange(variable,rung)
    if(nrow(.pp)>0){PctRows(.pp,.pooled=TRUE)}}}
if(!Completed){
  Add("")
  Add("## Abort")
  Add("")
  Add("- the run ended WITHOUT a combined cells file; figures above are")
  Add("  reconstructed from the %d persisted wave file(s)",length(.wave.f))
  Add("- last completed iteration: %s",
      if(B.done>0){max(unique(BootCells$iteration))}else{"none"})
  Add("- last progress line: `%s`",
      if(length(.prog)>0){.prog[length(.prog)]}else{"(no progress file)"})
  if(!is.na(DriverLog)&&file.exists(DriverLog)){
    Add("- driver log tail (`%s`):",DriverLog)
    Add("")
    Add("```")
    L<<-c(L,tail(readLines(DriverLog,warn=FALSE),15))
    Add("```")}
  Add("- resume: `bash scratch/prod_b1000_resume.sh` (recomputes")
  Add("  start.wave from the persisted wave files)")}
Add("")
Add("## Provenance of this report")
Add("")
Add("- written by `BootRunReport.R` (completion hook) at %s UTC",
    ToUTC(Sys.time()))
if(!CommitAllowed&&!DryRun){
  Add("- COMMIT SKIPPED: the git index already had staged entries at")
  Add("  hook time (%s); report written, nothing committed.",
      paste(StagedFiles,collapse=", "))
}else if(DryRun){
  Add("- DRY RUN: written to `%s`; git step skipped.",ReportPath)
}else{
  Add("- staged and committed by the hook: `git add report.md` +")
  Add("  `git commit -m \"docs: record the B=1000 cluster bootstrap run\"`")
  Add("  + `git push origin mice-futuremice-migration` (push outcome in")
  Add("  the hook log, scratch/prod_b1000_hook.log).")}
writeLines(L,ReportPath)
cat(sprintf("report written: %s (%d lines)\n",ReportPath,length(L)))

###############################################################################
# Git: stage report.md ONLY, commit, push (skipped on dry run / dirty index)
###############################################################################
if(DryRun){
  cat("dry run: git step skipped\n")
}else if(!CommitAllowed){
  cat("commit SKIPPED, staged entries present:",
      paste(StagedFiles,collapse=", "),"\n")
}else{
  RunGit<-function(...){
    .o<-suppressWarnings(system2("git",c(...),stdout=TRUE,stderr=TRUE))
    .s<-attr(.o,"status");if(is.null(.s)){.s<-0L}
    cat(sprintf("$ git %s -> exit %d\n%s\n",
                paste(c(...),collapse=" "),.s,paste(.o,collapse="\n")))
    .s}
  if(RunGit("add","report.md")==0L&&
     RunGit("commit","-m",
            "docs: record the B=1000 cluster bootstrap run")==0L){
    if(RunGit("push","origin","mice-futuremice-migration")!=0L){
      cat("PUSH FAILED (recorded, not retried); the commit stands locally\n")}
  }else{
    cat("COMMIT FAILED; report.md is written but not committed\n")}}
cat("hook done\n")
