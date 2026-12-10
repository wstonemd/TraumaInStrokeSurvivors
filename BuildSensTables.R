# BuildSensTables.R (TraumaInStroke)
# EDIT-TOKEN: TIS-POOL-BOOTW-20261203-A (previous: TIS-FINALPREP-20261117-F1,
#             TIS-SENS-TRUNC-20261006-F)
#
# PURPOSE. Assemble the weight-truncation SENSITIVITY results beside the
# primary ones, for the single supplementary table built by
# TablesResults.R::MakeSensTable(). Data only; no formatting decisions here.
#
# INPUTS
#   data.loc()AnalysisWorkspaceSensTrunc<date>.RData
#     the sensitivity run (Analysis.R with IPW.truncate = c(0.01,0.99)); the
#     NEWEST matching file is used unless `ws.file` is given, because the run
#     finishes on the day AFTER it is launched and the date in the name is the
#     save date. It must carry IPW.truncate and IPW.truncate.cuts.
#   data.loc()ResultTables20261203.RData
#     the primary results (layout and rung vocabulary only).
#   boot/: the truncation bootstrap runs of decision D1 (2026-11-14), paired
#     by iteration with CombineBootRuns: Era1 cells of trunc_e1_20261022
#     (boot_trunc_e1_20261022_cells_20261106), Era2 cells of trunc_e2_20261103
#     (boot_trunc_e2_20261103_cells_20261110). Each replicate clips its own
#     sIPW at its own 1st/99th percentiles (ClusterBootstrapExt.R "trunc").
#
# OUTPUT
#   data.loc()SensTruncTables<build date>.RData (out.file overrides; an
#   existing file is never overwritten; the workspace it was built from is in
#   SensTruncMeta$workspace). Contains `SensTrunc` (one row per era x pillar x
#   variable x rung) and `SensTruncMeta` (provenance plus the mean cut values
#   per era x group).
#
# INTERVALS. The truncated estimates now carry facility-cluster bootstrap
# percentile intervals (b.med / b.lo / b.hi, b.lo.exp / b.hi.exp) with
# `estimable` / `status` under the same D2 rule as the primary table
# (functions_results.R::BootTableD2). The MODEL-BASED 95% CIs of the earlier
# build are kept as lo / hi (lo.exp / hi.exp; ci.type) for diagnostics only:
# per era the mice::pool conf.low/conf.high of Analysis.R's own tidy fits,
# pooled MetaPoolIV(method="common") over the two eras' (estimate, model SE).
# The pooled POINT estimate is the PoolBootW one (fixed weights 1/Var_boot
# from the era replicates; functions_results.R::BootTableD2), as in the
# primary table (TIS-POOL-BOOTW-20261203-A); the model-SE pooled point is kept
# as estimate.modelIV, diagnostic only.

suppressPackageStartupMessages(
  source("ClusterBootstrap.R"))  # defines only; BeforeAnalysis.R (data.loc(),
                                 # MetaPoolIV(), foround()), CombineBootRuns(),
                                 # BootPercentileTable()
source("functions_results.R")    # BootTableD2(), CombineBootRunsChecked()
suppressMessages(library(dplyr))

# Bootstrap inputs (D1): tag and the exact cells file of each era.
SensBoot.runs<-
  list(era1=c(tag="trunc_e1_20261022",file="boot_trunc_e1_20261022_cells_20261106.RData"),
       era2=c(tag="trunc_e2_20261103",file="boot_trunc_e2_20261103_cells_20261110.RData"))

# English ordinal suffix, so the truncation rule reads "1st and 99th
# percentile" rather than "1th and 99th". Handles the 11/12/13 exceptions,
# which a bare last-digit rule gets wrong.
Ordinal<-
  function(.n){
    .n<-as.integer(round(.n))
    .suffix<-
      ifelse(.n %% 100 %in% 11:13, "th",
      ifelse(.n %% 10 == 1, "st",
      ifelse(.n %% 10 == 2, "nd",
      ifelse(.n %% 10 == 3, "rd", "th"))))
    paste0(.n, .suffix)}

BuildSensTables<-
  function(ws.file=NULL,
           primary.file=paste0(data.loc(),"ResultTables20261203.RData"),
           out.file=NULL,boot.runs=SensBoot.runs){

    ## ---- locate the sensitivity workspace --------------------------------
    if(is.null(ws.file)){
      .cand<-
        sort(list.files(data.loc(),
                        pattern="^AnalysisWorkspaceSensTrunc[0-9]{8}\\.RData$",
                        full.names=TRUE))
      if(length(.cand)==0){
        stop("no AnalysisWorkspaceSensTrunc<date>.RData under ", data.loc(),
             " -- has the sensitivity run finished?")}
      ws.file<-.cand[length(.cand)]}
    if(!file.exists(ws.file)){stop("workspace not found: ", ws.file)}
    .date<-sub("^AnalysisWorkspaceSensTrunc([0-9]{8})\\.RData$","\\1",
               basename(ws.file))
    if(is.null(out.file)){
      out.file<-paste0(data.loc(),"SensTruncTables",format(Sys.Date(),"%Y%m%d"),".RData")}
    if(file.exists(out.file)){stop("refusing to overwrite ",out.file)}

    SW<-new.env(); load(ws.file, envir=SW)
    PR<-new.env(); load(primary.file, envir=PR)
    # The workspace must be a TRUNCATED run, not the primary one reloaded.
    stopifnot(
      !is.null(SW$IPW.truncate), length(SW$IPW.truncate)==2,
      !is.null(SW$IPW.truncate.cuts), nrow(SW$IPW.truncate.cuts)>0,
      identical(SW$Analysis.tag,"SensTrunc"))
    message(sprintf("sensitivity workspace: %s | IPW.truncate = c(%s) | cuts rows %d",
                    basename(ws.file), paste(SW$IPW.truncate,collapse=","),
                    nrow(SW$IPW.truncate.cuts)))

    ## ---- pillar metadata, reused from the primary build ------------------
    # Taking the layout and rung labels from ResultTablesMeta keeps the two
    # tables on one vocabulary; nothing is restated.
    .spec<-PR$ResultTablesMeta$pillar.spec
    .layout<-PR$ResultTablesMeta$pillar.layout
    .estimand<-
      c(mechanism="Estimand.TraumaMechanism",
        severity ="Estimand.TraumaSeverity",
        ais      ="Estimand.TraumaAIS",
        outcome  ="Estimand.TraumaOutcome")

    StrokeRow<-
      function(.df){
        if(is.null(.df)||!is.data.frame(.df)){
          return(c(est=NA_real_,se=NA_real_,lo=NA_real_,hi=NA_real_))}
        .i<-grep("CM_Stroke", as.character(.df$term))
        if(length(.i)!=1){
          return(c(est=NA_real_,se=NA_real_,lo=NA_real_,hi=NA_real_))}
        .g<-function(.cn)
          if(.cn %in% names(.df)) as.numeric(.df[.i,.cn]) else NA_real_
        c(est=.g("estimate"), se=.g("std.error"),
          lo=.g("conf.low"), hi=.g("conf.high"))}

    ## ---- per era ---------------------------------------------------------
    .era<-
      do.call(
        rbind,
        lapply(names(.estimand), function(.p){
          .o<-SW[[.estimand[[.p]]]]
          if(is.null(.o)){
            warning("missing from the workspace: ", .estimand[[.p]])
            return(NULL)}
          .lay<-.layout[[.p]]
          .vars<-.lay$variable[!.lay$is.heading]
          .labs<-.lay$label[!.lay$is.heading]
          do.call(rbind, lapply(seq_along(.vars), function(.k){
            .nr<-length(.o[[1]][[.k]])
            do.call(rbind, lapply(seq_len(.nr), function(.r){
              do.call(rbind, lapply(1:2, function(.e){
                .v<-StrokeRow(.o[[.e]][[.k]][[.r]])
                data.frame(
                  era=as.character(.e), pillar=.p, variable=.vars[.k],
                  label=.labs[.k], rung=.r,
                  estimate=.v[["est"]], se=.v[["se"]],
                  lo=.v[["lo"]], hi=.v[["hi"]],
                  ci.type="model (mice::pool)", stringsAsFactors=FALSE)}))}))}))}))

    ## ---- pooled rows: point from BootTableD2 (PoolBootW); model-SE pooling
    ## kept as a diagnostic (estimate.modelIV, se, lo, hi) ---------------------
    .pool<-
      do.call(
        rbind,
        lapply(unique(.era$pillar), function(.p){
          .d0<-dplyr::filter(.era, pillar==.p)
          do.call(rbind, lapply(unique(.d0$variable), function(.v){
            .d1<-dplyr::filter(.d0, variable==.v)
            do.call(rbind, lapply(sort(unique(.d1$rung)), function(.r){
              .d<-dplyr::filter(.d1, rung==.r)
              .est<-.se<-.lo<-.hi<-NA_real_
              if(nrow(.d)==2&&all(is.finite(.d$estimate))&&
                 all(is.finite(.d$se))&&all(.d$se>0)){
                .m<-MetaPoolIV(.d$estimate, .d$se, method="common")
                .est<-.m$estimate; .se<-.m$se; .lo<-.m$ci.lo; .hi<-.m$ci.hi}
              data.frame(
                era="pooled", pillar=.p, variable=.v, label=.d$label[1],
                rung=.r, estimate=NA_real_, estimate.modelIV=.est,
                se=.se, lo=.lo, hi=.hi,
                ci.type="model (MetaPoolIV common)",
                stringsAsFactors=FALSE)}))}))}))

    ## ---- rung labels, scales, response types, exponentiation -------------
    SensTrunc<-
      dplyr::bind_rows(.era, .pool) %>%
      dplyr::mutate(
        rung.label=
          vapply(seq_len(dplyr::n()),
                 function(.i) .spec[[pillar[.i]]]$rung.label[rung[.i]], ""),
        scale=
          vapply(seq_len(dplyr::n()),
                 function(.i) .spec[[pillar[.i]]]$scale[rung[.i]], ""),
        vartype=
          dplyr::case_when(
            pillar=="mechanism" ~ "binary",
            pillar=="severity"  ~ "continuous",
            pillar=="ais"       ~ "ordinal",
            variable %in% c("HospitalFreeDays28","HospitalFreeDays90") ~
              "continuous",
            TRUE ~ "binary"),
        est.exp=ifelse(scale=="log-ratio", exp(estimate), NA_real_),
        lo.exp =ifelse(scale=="log-ratio", exp(lo),       NA_real_),
        hi.exp =ifelse(scale=="log-ratio", exp(hi),       NA_real_),
        # The fit produced a finite estimate (the earlier, model-CI build's
        # reportability flag; kept for comparison).
        fitted=is.finite(ifelse(era=="pooled", estimate.modelIV, estimate)))

    ## ---- bootstrap intervals and D2 estimable ------------------------------
    BootRuns<-
      CombineBootRunsChecked(boot.runs$era1[["tag"]],boot.runs$era2[["tag"]],
                             boot.runs$era1[["file"]],boot.runs$era2[["file"]])
    SensTrunc<-
      BootTableD2(BootRuns$BootCells, SensTrunc) %>%
      dplyr::arrange(match(pillar, names(.estimand)),
                     match(era, c("pooled","1","2")), variable, rung)
    message(sprintf("bootstrap: %s + %s, B=%d; estimable %d of %d rows",
                    boot.runs$era1[["file"]], boot.runs$era2[["file"]],
                    BootRuns$sources$iterations, sum(SensTrunc$estimable),
                    nrow(SensTrunc)))

    ## ---- cross-check against the workspace's own Meta.*, where it exists --
    # Analysis.R saves Meta.TraumaAIS / Meta.TraumaOutcome built with the same
    # MetaPoolIV(common) rule, so the DIAGNOSTIC model-SE pooled values
    # (estimate.modelIV) recomputed above must match. The reported pooled
    # estimate is the PoolBootW one and is not compared here.
    .check<-list()
    for(.p in c("ais","outcome")){
      .mo<-SW[[c(ais="Meta.TraumaAIS", outcome="Meta.TraumaOutcome")[[.p]]]]
      if(is.null(.mo)) next
      .lay<-.layout[[.p]]; .vars<-.lay$variable[!.lay$is.heading]
      for(.r in seq_along(.mo)){
        .m<-.mo[[.r]]
        if(is.null(.m)||nrow(.m)!=length(.vars)) next
        .mine<-
          dplyr::filter(SensTrunc, era=="pooled", pillar==.p, rung==.r)
        .mine<-.mine[match(.vars, .mine$variable),]
        # `estimate` is on the LINK scale in every Meta.* block. ExpMeta()
        # (BeforeAnalysis.R) ADDS ratio/ratio.lo/ratio.hi for the ratio rungs
        # and leaves `estimate` alone, so the comparison is link-scale
        # throughout, with the exponentiated columns checked separately where
        # they exist.
        .d<-abs(as.numeric(.m$estimate)-.mine$estimate.modelIV)
        .dr<-
          if("ratio" %in% names(.m)){
            abs(as.numeric(.m$ratio)-exp(.mine$estimate.modelIV))
          }else{NA_real_}
        .check[[sprintf("%s_rung%d",.p,.r)]]<-
          data.frame(pillar=.p, rung=.r, n=sum(is.finite(.d)),
                     max.abs.diff=suppressWarnings(max(.d,na.rm=TRUE)),
                     max.abs.diff.ratio=
                       if(all(is.na(.dr))){NA_real_
                       }else{suppressWarnings(max(.dr,na.rm=TRUE))},
                     stringsAsFactors=FALSE)}}
    .check<-if(length(.check)) do.call(rbind,.check) else NULL
    if(!is.null(.check)){
      message("pooled cross-check vs saved Meta.* (max |diff| per block):")
      print(.check, row.names=FALSE)}

    ## ---- mean cut values, per era x group --------------------------------
    CutSummary<-
      SW$IPW.truncate.cuts %>%
      dplyr::group_by(era, group) %>%
      dplyr::summarise(
        n.strata=dplyr::n(),
        n.mean=mean(n),
        lo.mean=mean(lo), hi.mean=mean(hi),
        lo.min=min(lo), hi.max=max(hi),
        max.before.mean=mean(max.before),
        n.clipped.lo.mean=mean(n.clipped.lo),
        n.clipped.hi.mean=mean(n.clipped.hi),
        .groups="drop") %>%
      as.data.frame()
    message("mean truncation cuts per era x group:")
    print(CutSummary, row.names=FALSE, digits=5)

    SensTruncMeta<-
      list(
        edit.token="TIS-POOL-BOOTW-20261203-A",
        pooling=paste("cross-era: fixed weights 1/Var_boot per era (PoolBootW,",
                      "functions_results.R), the same for the point and every",
                      "paired replicate"),
        built=format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
        workspace=basename(ws.file), primary=basename(primary.file),
        run.date=.date,
        IPW.truncate=SW$IPW.truncate,
        truncation.rule=
          sprintf(paste("sIPW clipped at the %s and %s percentile",
                        "within exposure group, within era and within",
                        "imputation"),
                  Ordinal(100*SW$IPW.truncate[1]),
                  Ordinal(100*SW$IPW.truncate[2])),
        cut.summary=CutSummary,
        cuts=SW$IPW.truncate.cuts,
        pooled.crosscheck=.check,
        boot.cells=c(era1=boot.runs$era1[["file"]], era2=boot.runs$era2[["file"]]),
        boot.sources=BootRuns$sources,
        B=BootRuns$sources$iterations,
        success.threshold=BootSuccessThreshold,
        estimable.rule=
          paste("D2: per era, point estimate present and B.ok/B >= 0.80;",
                "pooled, both eras estimable and pooled replicates",
                "(both eras ok with a finite estimate) >= 0.80 of B"),
        ci.note=
          paste("b.lo/b.hi: facility-cluster bootstrap percentile intervals",
                "(each replicate truncates its own weights); lo/hi: the",
                "earlier MODEL-BASED intervals (mice::pool per era, model-SE",
                "inverse variance pooled), diagnostics only"),
        n.impute=SW$N.impute)

    save(SensTrunc, SensTruncMeta, file=out.file)
    message(sprintf("saved %s (%.1f KB) | SensTrunc %d rows",
                    basename(out.file), file.size(out.file)/1024,
                    nrow(SensTrunc)))
    invisible(list(SensTrunc=SensTrunc, SensTruncMeta=SensTruncMeta,
                   out.file=out.file))}

# Run it when this file is executed directly (Rscript BuildSensTables.R
# [workspace]); sourcing it from another script only defines the function, so
# TablesResults.R and FiguresTables.qmd can pick up the saved object without
# triggering a rebuild.
if(any(grepl("^--file=.*BuildSensTables\\.R$",
             commandArgs(trailingOnly=FALSE)))){
  .argv<-commandArgs(trailingOnly=TRUE)
  BuildSensTables(ws.file=if(length(.argv)>=1){.argv[1]}else{NULL})}
