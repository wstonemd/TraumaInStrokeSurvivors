# MiceDiagRun.R -- MICE-DIAG-4b71 overnight convergence diagnostic.
# m=10, maxit=20, n.core=10, per-imputation seeds 20260821+m-1, per-iteration
# chain persistence. Runs the shared chain engine (functions_mi.R) over
# ListTIS.1 from the 20260817 checkpoint -- identical input to the recorded
# futuremice timings. Diagnostic driver: NOT part of the analysis pipeline,
# saves mids only (no DatasetPrep checkpoint is written).
source("BeforePrepareDataset.R")
options(encoding="UTF-8")
suppressPackageStartupMessages({
  library(mice)
  library(parallel)
  library(RhpcBLASctl)
})
blas_set_num_threads(1)
omp_set_num_threads(1)
Sys.setenv(R_RANGER_NUM_THREADS = "2")
source("functions_mi.R")

MI.tag       <- "MICE-EXT-3d84"   # extension 20 -> 30 of MICE-DIAG-4b71
N.impute     <- 10L
N.iteration  <- 30L
N.cores      <- 10L
MI.min_donors<- 5
MI.seed.base <- 20260821L
MI.checkpoint<- "TraumaInStroke_DatasetPrep20260817_m2i2.RData"
MI.log.file  <- paste0(logs.loc(), "mice_20260821.log")
MI.state.dir <- "scratch/mice_diag/state"
MI.hb.dir    <- "scratch/mice_diag/hb"
MI.wave.dir  <- paste0(data.loc(), "mice_diag_20260821/")

LogLine(MI.log.file, sprintf(
  "%s launch: host=%s pid=%d n.workers=%d m=%d maxit=%d seed.base=%d ranger_threads=%s input=%s",
  MI.tag, Sys.info()[["nodename"]], Sys.getpid(), N.cores, N.impute,
  N.iteration, MI.seed.base, Sys.getenv("R_RANGER_NUM_THREADS"),
  MI.checkpoint))

load(paste0(data.loc(), MI.checkpoint))   # ListTIS.0/1/2 + N.impute etc.
N.impute <- 10L                           # checkpoint overwrote it; restore
rm(ListTIS.0, ListTIS.2); invisible(gc())

t.setup <- system.time({
  MI.setups <- lapply(
    seq_along(ListTIS.1),
    function(N.df) BuildMiSetup(
      ListTIS.1[[N.df]], era.name = names(ListTIS.1)[N.df],
      min_donors = MI.min_donors))
})
for (N.df in seq_along(MI.setups)) {
  fb <- MI.setups[[N.df]]$fallback_log
  LogLine(MI.log.file, sprintf(
    "[%s] fallback: %d facilities < %d donors%s",
    MI.setups[[N.df]]$era.name, nrow(fb), MI.min_donors,
    if (nrow(fb) > 0) paste0(" -- ", paste0(
      fb$InstituteID, "(donors=", fb$n_obs, ")", collapse = ", ")) else ""))
}
LogLine(MI.log.file, sprintf("setups built: %.1fs", t.setup[["elapsed"]]))
rm(ListTIS.1); invisible(gc())

t.run <- system.time({
  List.imp.mids <- RunMiChains(
    setups    = MI.setups,
    m         = N.impute,
    maxit     = N.iteration,
    n.workers = N.cores,
    seed.base = MI.seed.base,
    wave.every= 5,
    state.dir = MI.state.dir,
    hb.dir    = MI.hb.dir,
    wave.dir  = MI.wave.dir,
    log.file  = MI.log.file)
})
LogLine(MI.log.file, sprintf(
  "chain engine end: elapsed=%.1fs (user=%.1fs, system=%.1fs)",
  t.run[["elapsed"]], t.run[["user.self"]], t.run[["sys.self"]]))

# Raw per-era mids to data.loc(): the object mice.mids() extends, and the
# object convergence is re-examined from.
for (N.df in seq_along(List.imp.mids)) {
  mids_object <- List.imp.mids[[N.df]]
  if (is.null(mids_object)) {
    LogLine(MI.log.file, sprintf(
      "era%d: chains incomplete, per-era mids NOT saved (recombine from %s)",
      N.df, MI.state.dir))
    next
  }
  f <- paste0(data.loc(), sprintf(
    "TraumaInStroke_MIDS20260821_era%d_m%di%d.RData",
    N.df, N.impute, N.iteration))
  save(mids_object, file = f)
  LogLine(MI.log.file, sprintf(
    "era%d mids saved: %s (%.1f MB, m=%d iter=%d)",
    N.df, basename(f), file.info(f)$size / 2^20,
    mids_object$m, mids_object$iteration))
}
LogLine(MI.log.file, sprintf("%s run complete", MI.tag))
