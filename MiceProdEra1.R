# MiceProdEra1.R -- MICE-PROD-ERA1-6b19: production MI for Era1
# (JTDB 2004-2019) ONLY. m=30, maxit=30, n.core=10, ranger threads 2.
#
# Chain reuse: the 10 diagnostic chains (seeds 20260821..20260830, at
# iteration 30, MICE-EXT-3d84) are PRE-SEEDED into the engine's state
# directory as imputations 1..10; RunMiChains(m=30) then skips them (their
# state is already at maxit) and runs imputations 11..30 fresh, which under
# the engine's seed arithmetic (seed.base + m - 1) receive seeds
# 20260831..20260850 -- the same arithmetic, extended, as designed.
# The engine's final Reduce(ibind, ...) combines all 30 chains.
#
# Era2 is NOT touched: it waits for the updated core (extra year + the
# zero-Yes NA recode), after which the standard two-era DatasetPrep
# checkpoint is assembled from both eras' production mids.
#
# This file is the PRODUCTION driver; MiceDiagRun.R remains unmodified as
# the record of the diagnostic/extension runs.
source("BeforePrepareDataset.R")
options(encoding = "UTF-8")
suppressPackageStartupMessages({
  library(mice)
  library(parallel)
  library(RhpcBLASctl)
})
blas_set_num_threads(1)
omp_set_num_threads(1)
Sys.setenv(R_RANGER_NUM_THREADS = "2")
source("functions_mi.R")

MI.tag        <- "MICE-PROD-ERA1-6b19"
N.impute      <- 30L
N.iteration   <- 30L
N.cores       <- 10L
MI.min_donors <- 5
MI.seed.base  <- 20260821L
MI.checkpoint <- "TraumaInStroke_DatasetPrep20260817_m2i2.RData"
MI.log.file   <- paste0(logs.loc(), "mice_20260827.log")
MI.state.dir  <- "scratch/mice_prod_era1/state"
MI.hb.dir     <- "scratch/mice_prod_era1/hb"
MI.wave.dir   <- paste0(data.loc(), "mice_prod_era1_20260827/")
MI.diag.wave  <- paste0(data.loc(), "mice_diag_20260821/")

LogLine(MI.log.file, sprintf(
  "%s launch: host=%s pid=%d era1-only n.workers=%d m=%d maxit=%d seed.base=%d ranger_threads=%s input=%s",
  MI.tag, Sys.info()[["nodename"]], Sys.getpid(), N.cores, N.impute,
  N.iteration, MI.seed.base, Sys.getenv("R_RANGER_NUM_THREADS"),
  MI.checkpoint))

load(paste0(data.loc(), MI.checkpoint))
N.impute <- 30L                          # checkpoint overwrote it; restore
rm(ListTIS.0, ListTIS.2); invisible(gc())

t.setup <- system.time({
  MI.setups <- list(BuildMiSetup(
    ListTIS.1[[1]], era.name = names(ListTIS.1)[1],
    min_donors = MI.min_donors))
})
fb <- MI.setups[[1]]$fallback_log
LogLine(MI.log.file, sprintf(
  "[%s] fallback: %d facilities < %d donors%s",
  MI.setups[[1]]$era.name, nrow(fb), MI.min_donors,
  if (nrow(fb) > 0) paste0(" -- ", paste0(
    fb$InstituteID, "(donors=", fb$n_obs, ")", collapse = ", ")) else ""))
LogLine(MI.log.file, sprintf("setups built: %.1fs", t.setup[["elapsed"]]))
rm(ListTIS.1); invisible(gc())

# Pre-seed imputations 1..10 with the diagnostic chains' iteration-30 state.
dir.create(MI.state.dir, showWarnings = FALSE, recursive = TRUE)
for (m in 1:10) {
  dst <- file.path(MI.state.dir, sprintf("mids_era1_imp%02d.rds", m))
  if (!file.exists(dst)) {
    src <- paste0(MI.diag.wave, sprintf("mids_era1_imp%02d_iter030.rds", m))
    stopifnot(file.exists(src))
    stopifnot(file.copy(src, dst))
  }
}
LogLine(MI.log.file,
        "pre-seeded imps 01-10 from diagnostic iter030 checkpoints (reused, not refit)")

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

mids_object <- List.imp.mids[[1]]
if (is.null(mids_object)) {
  LogLine(MI.log.file, sprintf(
    "%s: chains incomplete, combined mids NOT saved (resume: relaunch this script; state in %s)",
    MI.tag, MI.state.dir))
} else {
  stopifnot(mids_object$m == N.impute, mids_object$iteration == N.iteration)
  f <- paste0(data.loc(), sprintf(
    "TraumaInStroke_MIDS20260827_era1_m%di%d.RData", N.impute, N.iteration))
  save(mids_object, file = f)
  LogLine(MI.log.file, sprintf(
    "ibind complete: era1 mids saved: %s (%.1f MB, m=%d iter=%d, seeds %d..%d)",
    basename(f), file.info(f)$size / 2^20, mids_object$m,
    mids_object$iteration, MI.seed.base, MI.seed.base + N.impute - 1L))
  # Era1-only completed datasets, held until Era2's updated core exists;
  # the standard two-era DatasetPrep checkpoint (ListTIS.2 over both eras,
  # single N.impute) is assembled then. Analysis.R is NOT pointed at this
  # file -- it is a holding container, structured as ListTIS.2[[1]] will be.
  ListTIS2.era1 <- lapply(seq_len(N.impute),
                          function(i) mice::complete(mids_object, i))
  f2 <- paste0(data.loc(), sprintf(
    "TraumaInStroke_Era1Completed20260827_m%di%d.RData", N.impute, N.iteration))
  save(ListTIS2.era1, file = f2)
  LogLine(MI.log.file, sprintf(
    "era1 completed datasets saved: %s (%.1f MB, %d imputations)",
    basename(f2), file.info(f2)$size / 2^20, length(ListTIS2.era1)))
}
LogLine(MI.log.file, sprintf("%s run complete", MI.tag))
