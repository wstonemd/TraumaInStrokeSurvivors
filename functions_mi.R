# functions_mi.R
# Helper functions for the multiple-imputation step of PrepareDataset.R.
#
# Provides a facility-year-constrained random-forest imputation method for
# OnsetYear (rules B/D of the "Design (post-2026-05 update)" section in
# CLAUDE.md). The imputed OnsetYear for a case is restricted to the set of
# years that the case's InstituteID actually registered at least one case in
# (donor-pool restriction, NOT post-prediction rounding).
#
# Two functions:
#   build_facility_year_lookup() - build the InstituteID -> observed-year
#       lookup ONCE, outside mice, from observed (non-missing) OnsetYear only.
#   make_rf_year_constrained()   - factory returning a closure that conforms to
#       the mice imputation-function contract (y, ry, x, wy, ...). The closure
#       captures the lookup + row->facility map so a single global export
#       carries the table to futuremice() multisession workers.

# -----------------------------------------------------------------------------
# build_facility_year_lookup()
#
# data       : the facility-level dataset (one JTDB release) BEFORE imputation.
# id         : facility identifier column name.
# year       : year column name to be imputed under the constraint.
# min_donors : facilities with fewer than this many OBSERVED year donors fall
#              back to the year-constrained global pool (see make_rf_year_
#              constrained). NOTE: 5 is a PROVISIONAL threshold, not yet
#              validated; revisit once the production MI setting is fixed.
#
# Returns a list with:
#   years_by_fac : named list, facility -> vector of observed years (kept with
#                  multiplicity so a fallback can resample by empirical freq).
#   n_obs_by_fac : named integer, facility -> number of observed year donors.
#   fallback_fac : character vector of facilities below min_donors.
#   fallback_log : data.frame(InstituteID, n_obs) for the fallback facilities.
#   min_donors   : the threshold used (echoed for downstream verification).
# -----------------------------------------------------------------------------
build_facility_year_lookup <- function(data,
                                       id = "InstituteID",
                                       year = "OnsetYear",
                                       min_donors = 5) {
  fac <- as.character(data[[id]])
  yr  <- data[[year]]
  obs <- !is.na(yr)

  # Observed years grouped by facility (multiplicity preserved).
  years_by_fac <- split(yr[obs], fac[obs])
  n_obs_by_fac <- lengths(years_by_fac)

  fallback_fac <- names(n_obs_by_fac)[n_obs_by_fac < min_donors]
  fallback_log <- data.frame(
    InstituteID = fallback_fac,
    n_obs       = as.integer(n_obs_by_fac[fallback_fac]),
    row.names   = NULL,
    stringsAsFactors = FALSE)

  list(
    years_by_fac = years_by_fac,
    n_obs_by_fac = n_obs_by_fac,
    fallback_fac = fallback_fac,
    fallback_log = fallback_log,
    min_donors   = min_donors)
}

# -----------------------------------------------------------------------------
# make_rf_year_constrained()
#
# instByRow : character/integer facility code for EVERY row of the dataset,
#             positionally aligned to the column that mice passes to the
#             imputation function as `y` (mice does not reorder rows and passes
#             the full-length column). This assumption is asserted at runtime
#             (length check) and independently verified after MI in
#             PrepareDataset.R using the InstituteID column of the completed
#             datasets.
# lookup    : output of build_facility_year_lookup().
# min_donors: provisional fallback threshold (see note above).
# ntree     : trees per RF, forwarded to mice::mice.impute.rf.
#
# Returns a closure with signature function(y, ry, x, wy = NULL, ...) suitable
# for use as mice method "rf.year.constrained".
#
# Donor logic (decision point 1, case A - approved):
#   1. Primary: RF donor pool = the SAME facility's observed cases. Imputed
#      years are then necessarily within that facility's observed year set.
#   2. Fallback (facility has < min_donors observed donors, or the primary RF
#      errors/degenerates): year-constrained GLOBAL pool - RF over observed
#      cases from ALL facilities whose year lies in this facility's observed
#      year set. Still guarantees in-set imputations; honours the "global pool"
#      intent while keeping the year constraint (no post-prediction rounding).
#   3. Last resort (even the year-constrained global pool is < min_donors):
#      resample from this facility's own observed years by empirical frequency.
# -----------------------------------------------------------------------------
make_rf_year_constrained <- function(instByRow, lookup,
                                      min_donors = 5, ntree = 10) {
  force(instByRow); force(lookup); force(min_donors); force(ntree)

  function(y, ry, x, wy = NULL, ...) {
    # ---- worker-side defensive checks (spec 5) ----
    # If futuremice fails to export the closure's captured objects, fail loudly
    # instead of silently imputing without the constraint.
    if (is.null(instByRow))
      stop("mice.impute.rf.year.constrained: `instByRow` unavailable in worker ",
           "(globals export failed).")
    if (is.null(lookup) || is.null(lookup$years_by_fac))
      stop("mice.impute.rf.year.constrained: `lookup` unavailable in worker ",
           "(globals export failed).")
    if (length(instByRow) != length(y))
      stop(sprintf(
        paste0("mice.impute.rf.year.constrained: length(instByRow)=%d != ",
               "length(y)=%d; row/instByRow correspondence assumption violated."),
        length(instByRow), length(y)))

    if (is.null(wy)) wy <- !ry

    inst   <- as.character(instByRow)
    wy_idx <- which(wy)
    imp    <- rep(NA_real_, length(wy_idx))   # aligned to wy_idx order
    if (length(wy_idx) == 0L) return(imp)

    for (f in unique(inst[wy_idx])) {
      rows_f  <- which(inst == f)             # all rows of facility f
      sub_wy  <- wy[rows_f]                    # to-impute mask within facility
      sub_ry  <- ry[rows_f]
      n_obs_f <- sum(sub_ry)
      m_f     <- sum(sub_wy)
      if (m_f == 0L) next
      target  <- match(rows_f[sub_wy], wy_idx) # positions in `imp`

      out <- NULL

      # ---- (1) primary: RF donor pool = same-facility observed cases ----
      if (n_obs_f >= min_donors) {
        out <- tryCatch(
          mice::mice.impute.rf(
            y = y[rows_f], ry = sub_ry,
            x = x[rows_f, , drop = FALSE], wy = sub_wy, ntree = ntree,
            # Pin the ranger backend and cap its thread pool so that
            # n.core x num.threads stays within the machine's cores.
            rfPackage = "ranger", num.threads = 2),
          error = function(e) NULL)
        if (!is.null(out) && any(is.na(out))) out <- NULL
      }

      # ---- (2) fallback: year-constrained global pool ----
      if (is.null(out)) {
        allowed <- lookup$years_by_fac[[f]]     # observed years of facility f
        gd <- ry & (y %in% allowed)             # donors from all facilities
        gd[rows_f] <- FALSE                     # exclude own rows from donors
        pool <- which(gd)
        if (length(pool) >= min_donors) {
          idx  <- c(pool, rows_f[sub_wy])       # donors + this facility's rows
          ry_i <- c(rep(TRUE,  length(pool)), rep(FALSE, m_f))
          wy_i <- c(rep(FALSE, length(pool)), rep(TRUE,  m_f))
          out <- tryCatch(
            mice::mice.impute.rf(
              y = y[idx], ry = ry_i,
              x = x[idx, , drop = FALSE], wy = wy_i, ntree = ntree,
              rfPackage = "ranger", num.threads = 2),
            error = function(e) NULL)
          if (!is.null(out) && any(is.na(out))) out <- NULL
        }
      }

      # ---- (3) last resort: empirical resample of facility's observed years --
      if (is.null(out)) {
        obs_years_f <- y[rows_f][sub_ry]
        if (length(obs_years_f) == 0L) {
          # TIS policy: facilities are never dropped for OnsetYear. A facility
          # with no observed OnsetYear at all (no same-facility donors, no
          # facility-year set to constrain a global pool) falls back to a
          # normal era-wide RF imputation with the facility/year constraint
          # dropped: OnsetYear is low-importance in TIS and the exposure is
          # year-independent.
          message(sprintf(
            paste0("mice.impute.rf.year.constrained: facility %s has no ",
                   "observed OnsetYear; era-wide RF fallback for %d row(s)."),
            f, m_f))
          pool <- which(ry)
          idx  <- c(pool, rows_f[sub_wy])
          ry_i <- c(rep(TRUE,  length(pool)), rep(FALSE, m_f))
          wy_i <- c(rep(FALSE, length(pool)), rep(TRUE,  m_f))
          out <- tryCatch(
            mice::mice.impute.rf(
              y = y[idx], ry = ry_i,
              x = x[idx, , drop = FALSE], wy = wy_i, ntree = ntree,
              rfPackage = "ranger", num.threads = 2),
            error = function(e) NULL)
          if (is.null(out) || any(is.na(out)))
            out <- sample(y[ry], size = m_f, replace = TRUE)
        } else {
          out <- sample(obs_years_f, size = m_f, replace = TRUE)
        }
      }

      imp[target] <- out
    }

    imp
  }
}

# =============================================================================
# Per-imputation chain engine (mice-futuremice-migration, 2026-08-21).
#
# Replaces the single futuremice() call. Each imputation m is its own
# mice(m = 1, seed = seed.base + m - 1) chain, advanced ONE ITERATION AT A
# TIME in lockstep barriers across a PSOCK pool, with the chain state
# (a mids object) saved to disk after every iteration. Rationale:
#   - per-imputation seeds: a chain's whole RNG stream is a function of its
#     own seed only (mice() calls set.seed(seed) in the process running the
#     chain; ranger draws its seeds from R's RNG), so results are independent
#     of worker assignment and scheduling order, and imputations 11+ later
#     extend the arithmetic (seed.base + m - 1) for ibind() waves.
#   - resumability: mice.mids() restores .Random.seed from mids$lastSeedValue,
#     so a chain reloaded from its iteration-t file continues exactly as if
#     it had never stopped. A killed run loses at most one iteration/chain.
#   - lockstep barriers keep every chain of both eras at the same iteration
#     depth, so convergence can be judged at any interruption point.
# =============================================================================

# -----------------------------------------------------------------------------
# BuildMiSetup() - the per-era mice configuration formerly inlined in
# PrepareDataset.R (predictor matrix, methods, facility-year lookup, the
# OnsetYear closure). Returns everything RunMiChains() needs for one era.
# -----------------------------------------------------------------------------
BuildMiSetup <- function(targetData, era.name,
                         min_donors = 5, ignore_vars = character(0)) {
  initial_run <- mice::mice(targetData, maxit = 0, printFlag = FALSE)
  predM <- initial_run$predictorMatrix
  predM[, ignore_vars] <- 0
  predM[ignore_vars, ] <- 0
  meth <- initial_run$method
  meth[initial_run$visitSequence] <- "rf"
  meth[ignore_vars] <- ""
  # OnsetYear uses the facility-year-constrained RF donor imputation so
  # imputed years stay within each facility's observed year set.
  meth["OnsetYear"] <- "rf.year.constrained"
  # Facility is handled inside the closure via instByRow; drop it from x.
  predM["OnsetYear", "InstituteID"] <- 0
  yearLookup <- build_facility_year_lookup(
    targetData, id = "InstituteID", year = "OnsetYear",
    min_donors = min_donors)
  instByRow <- as.character(targetData$InstituteID)
  method.fun <- make_rf_year_constrained(
    instByRow = instByRow, lookup = yearLookup, min_donors = min_donors)
  list(era.name     = era.name,
       data         = targetData,
       predM        = predM,
       meth         = meth,
       fallback_log = yearLookup$fallback_log,
       method.fun   = method.fun)
}

# -----------------------------------------------------------------------------
# MiChainStep() - one barrier step for one chain, executed on a worker.
# Top-level on purpose: its enclosing environment is the global env, so
# clusterApplyLB() serializes only the function, not captured data. All
# configuration is read from worker globals exported by RunMiChains():
#   MI.setups, MI.seed.base, MI.state.dir, MI.hb.dir, MI.wave.dir,
#   MI.wave.every, MI.maxit.total, LogLine.
# task: list(era, imp, target). Never throws; errors are returned as data.
# -----------------------------------------------------------------------------
MiChainStep <- function(task) {
  era <- task$era; imp <- task$imp; target <- task$target
  tag <- sprintf("era%d_imp%02d", era, imp)
  t0  <- proc.time()[["elapsed"]]
  sfile <- file.path(MI.state.dir, paste0("mids_", tag, ".rds"))
  hb    <- file.path(MI.hb.dir,    paste0("hb_",  tag, ".log"))
  rss_mb <- function() {
    # /proc/self/status is Linux-only: off Linux the heartbeat records NA
    # rather than throwing (a throw here aborts the whole chain step).
    if (!file.exists("/proc/self/status")) return(NA_real_)
    v <- grep("^VmRSS", readLines("/proc/self/status"), value = TRUE)
    if (length(v)) round(as.numeric(strsplit(v, "[[:space:]]+")[[1]][2]) / 1024)
    else NA_real_
  }
  res <- tryCatch({
    setup <- MI.setups[[era]]
    # mice resolves method "rf.year.constrained" by name in the worker's
    # global env; each task installs its own era's closure first.
    assign("mice.impute.rf.year.constrained", setup$method.fun,
           envir = globalenv())
    cur <- 0L; mids <- NULL
    if (file.exists(sfile)) {
      mids <- readRDS(sfile)
      cur  <- mids$iteration
    }
    if (cur >= target) {
      list(tag = tag, era = era, imp = imp, iter = cur,
           secs = 0, skipped = TRUE, error = NA_character_)
    } else {
      while (cur < target) {
        t1 <- proc.time()[["elapsed"]]
        if (cur == 0L) {
          mids <- mice::mice(
            setup$data, predictorMatrix = setup$predM, method = setup$meth,
            m = 1L, maxit = 1L, seed = MI.seed.base + imp - 1L,
            printFlag = FALSE)
        } else {
          mids <- mice::mice.mids(mids, maxit = 1L, printFlag = FALSE)
        }
        cur <- mids$iteration
        # Atomic rolling state: crash mid-write leaves the previous state.
        tmp <- paste0(sfile, ".tmp")
        saveRDS(mids, tmp, compress = FALSE)
        file.rename(tmp, sfile)
        LogLine(hb, sprintf("iter=%d secs=%.1f rss_mb=%.0f",
                            cur, proc.time()[["elapsed"]] - t1, rss_mb()))
        # Durable wave checkpoint (compressed) every MI.wave.every iterations
        # and at the final iteration.
        if (cur %% MI.wave.every == 0L || cur == MI.maxit.total) {
          wfile <- file.path(
            MI.wave.dir, sprintf("mids_%s_iter%03d.rds", tag, cur))
          if (!file.exists(wfile)) {
            wt <- paste0(wfile, ".tmp")
            saveRDS(mids, wt)
            file.rename(wt, wfile)
          }
        }
      }
      out <- list(tag = tag, era = era, imp = imp, iter = cur,
                  secs = proc.time()[["elapsed"]] - t0, skipped = FALSE,
                  error = NA_character_)
      rm(mids); gc(FALSE)
      out
    }
  }, error = function(e) {
    list(tag = tag, era = era, imp = imp, iter = NA_integer_,
         secs = proc.time()[["elapsed"]] - t0, skipped = FALSE,
         error = conditionMessage(e))
  })
  res
}

# -----------------------------------------------------------------------------
# RunMiChains() - master orchestration.
# setups     : list of BuildMiSetup() results (one per era).
# m, maxit   : imputations per era, total iterations per chain.
# n.workers  : PSOCK pool size (n.workers x ranger threads <= logical CPUs).
# seed.base  : imputation m gets seed seed.base + m - 1 (both eras; chains
#              of different eras share seeds but run on different data).
# wave.every : durable-checkpoint period (iterations).
# state.dir  : LOCAL rolling per-chain state (uncompressed, latest only).
# hb.dir     : per-chain heartbeat logs (one file per chain: LogLine-safe).
# wave.dir   : durable per-chain checkpoints (on data.loc(); compressed).
# log.file   : the main run log (single writer: this master process).
# Returns a list of per-era combined mids (Reduce(ibind, chains)), or NULL
# for an era whose chains did not all reach maxit.
# -----------------------------------------------------------------------------
RunMiChains <- function(setups, m, maxit, n.workers,
                        seed.base, wave.every = 5,
                        state.dir, hb.dir, wave.dir, log.file) {
  for (d in c(state.dir, hb.dir, wave.dir))
    dir.create(d, showWarnings = FALSE, recursive = TRUE)
  # Era 1 first within each barrier: longest-processing-time-first keeps the
  # 2-eras-x-m chains packed tight on n.workers (era1 chains are the slow ones).
  chains <- expand.grid(imp = seq_len(m), era = seq_along(setups))
  chains <- chains[order(chains$era, chains$imp), c("era", "imp")]

  make_pool <- function() {
    cl <- parallel::makeCluster(n.workers, type = "PSOCK")
    parallel::clusterEvalQ(cl, {
      suppressPackageStartupMessages({library(mice); library(ranger)})
      RhpcBLASctl::blas_set_num_threads(1)
      RhpcBLASctl::omp_set_num_threads(1)
      Sys.setenv(R_RANGER_NUM_THREADS = "2")
      NULL})
    .exp <- new.env(parent = emptyenv())
    assign("MI.setups",      setups,     envir = .exp)
    assign("MI.seed.base",   seed.base,  envir = .exp)
    assign("MI.state.dir",   state.dir,  envir = .exp)
    assign("MI.hb.dir",      hb.dir,     envir = .exp)
    assign("MI.wave.dir",    wave.dir,   envir = .exp)
    assign("MI.wave.every",  wave.every, envir = .exp)
    assign("MI.maxit.total", maxit,      envir = .exp)
    parallel::clusterExport(
      cl, c("MI.setups", "MI.seed.base", "MI.state.dir", "MI.hb.dir",
            "MI.wave.dir", "MI.wave.every", "MI.maxit.total"), envir = .exp)
    parallel::clusterExport(cl, c("LogLine", "MiChainStep",
                                  "build_facility_year_lookup",
                                  "make_rf_year_constrained"),
                            envir = globalenv())
    cl
  }
  cl <- make_pool()
  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)

  for (target in seq_len(maxit)) {
    tasks <- lapply(seq_len(nrow(chains)), function(i)
      list(era = chains$era[i], imp = chains$imp[i], target = target))
    tb <- proc.time()[["elapsed"]]
    res <- NULL
    for (attempt in 1:2) {
      res <- tryCatch(
        parallel::clusterApplyLB(cl, tasks, MiChainStep),
        error = function(e) e)
      if (!inherits(res, "error")) break
      # A dead worker (e.g. OOM kill) aborts the whole barrier; chains are
      # safe on disk. Rebuild the pool and retry the barrier once.
      LogLine(log.file, sprintf(
        "barrier iter=%d attempt=%d FAILED: %s -- rebuilding pool",
        target, attempt, conditionMessage(res)))
      try(parallel::stopCluster(cl), silent = TRUE)
      cl <- make_pool()
    }
    if (inherits(res, "error"))
      stop(sprintf("barrier iter=%d failed twice: %s",
                   target, conditionMessage(res)))
    err <- Filter(function(r) !is.na(r$error), res)
    for (r in err)
      LogLine(log.file, sprintf("CHAIN ERROR %s iter->%d: %s",
                                r$tag, target, r$error))
    secs_era <- vapply(seq_along(setups), function(e) {
      s <- vapply(Filter(function(r) r$era == e && is.na(r$error) &&
                           !isTRUE(r$skipped), res),
                  function(r) r$secs, numeric(1))
      if (length(s)) mean(s) else NA_real_}, numeric(1))
    LogLine(log.file, sprintf(
      "barrier done iter=%d elapsed=%.0fs mean_chain_secs=%s errors=%d",
      target, proc.time()[["elapsed"]] - tb,
      paste(sprintf("era%d=%.0f", seq_along(secs_era), secs_era),
            collapse = " "), length(err)))
  }

  # Recombine chains per era at full depth; NULL if any chain fell short.
  lapply(seq_along(setups), function(e) {
    files <- file.path(state.dir, sprintf("mids_era%d_imp%02d.rds",
                                          e, seq_len(m)))
    if (!all(file.exists(files))) return(NULL)
    parts <- lapply(files, readRDS)
    if (!all(vapply(parts, function(x) x$iteration, numeric(1)) == maxit))
      return(NULL)
    Reduce(mice::ibind, parts)
  })
}
