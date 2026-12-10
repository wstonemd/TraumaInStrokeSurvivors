# BuildResultTables.R (TraumaInStroke)
# EDIT-TOKEN: TIS-POOL-BOOTW-20261203-A (previous: TIS-FINALPREP-20261117-F1,
#             TIS-RESULTS-TABLES-20261006-C)
#
# PURPOSE. Assemble the publishable results data for Tables 2-4 and their
# per-era supplements: one row per (era x pillar x variable x rung), carrying
# the per-era point estimate from Analysis.R (mean of the m imputation
# estimates, mice::pool), the cross-era combined estimate (PoolBootW, fixed
# weights 1/Var_boot; functions_results.R) and the facility-cluster bootstrap
# percentile interval from ClusterBootstrap.R, plus the unadjusted
# descriptives by exposure. Formatting lives in TablesResults.R; this file
# produces data only.
#
# WHY A SEPARATE FILE. Analysis.R's `Estimand.*`/`Meta.*` carry MODEL SEs and
# are flagged PROVISIONAL in-file; the publishable intervals come from the
# bootstrap. Joining the two is neither script's job, so it happens here.
#
# INPUTS (both under data.loc()):
#   AnalysisWorkspace20261002.RData
#     Estimand.TraumaMechanism / .TraumaSeverity / .TraumaAIS / .TraumaOutcome
#     Vars*.df (Meta.* is no longer read: TIS-POOL-BOOTW-20261203-A)
#   boot/: the bootstrap runs of decision D1 (2026-11-14), paired by
#     iteration with CombineBootRuns: Era1 cells of prod1000m30
#     (boot_prod1000m30_cells_20260928), Era2 cells of main_e2_20261103
#     (boot_main_e2_20261103_cells_20261107; independent Era2 stream on the
#     rebuilt data). The earlier table paired prod1000m30 with prod1000m30e2.
# plus, for the descriptives only, the MI checkpoint named by Analysis.R's
# first top-level load(), reached through ExtractAnalysisState().
#
# OUTPUT: data.loc()ResultTables20261203.RData  (ResultTables,
#         ResultDescriptives, ResultTablesMeta). An existing file is never
#         overwritten. ResultTables20261117.RData (model-SE pooling) is kept.
#
# DESCRIPTIVES. The unadjusted descriptives do not depend on any estimate or
# on the pooling rule. With Desc.reuse.file set (the default), they -- and
# the group sizes and their validation -- are copied from that earlier build
# instead of re-extracting the 30 imputed datasets; set it to NULL to
# recompute them from the MI checkpoint.
#
# ESTIMABLE (decision D2, functions_results.R): per era, the point estimate
# exists AND B.ok/B >= 0.80; pooled, both eras estimable AND the pooled
# replicates (both eras ok with a finite estimate) >= 0.80 of B.
#
# SCALES. Everything in ResultTables is on the MODEL scale, as Analysis.R and
# ClusterBootstrap.R leave it: ratio and ordinal rungs are on the LOG scale.
# The exponentiated columns (est.exp / b.lo.exp / b.hi.exp) are provided for
# those rungs only; difference rungs leave them NA.

source("ClusterBootstrap.R")   # defines only; brings in BeforeAnalysis.R,
                               # ExtractAnalysisState(), BootPercentileTable(),
                               # MetaPoolIV(), BuildDescTable(), data.loc()
source("functions_results.R")  # BootTableD2(), CombineBootRunsChecked()
library(survey)
library(gtsummary)

AW.file   <-paste0(data.loc(),"AnalysisWorkspace20261002.RData")
# Bootstrap inputs (D1): tag and the exact cells file of each era.
Boot.runs <-list(era1=c(tag="prod1000m30",file="boot_prod1000m30_cells_20260928.RData"),
                 era2=c(tag="main_e2_20261103",
                        file="boot_main_e2_20261103_cells_20261107.RData"))
Out.file  <-paste0(data.loc(),"ResultTables20261203.RData")
Desc.reuse.file<-paste0(data.loc(),"ResultTables20261117.RData")
SuccessThreshold<-BootSuccessThreshold   # pre-specified per-cell replicate success (0.80)
if(file.exists(Out.file)){stop("refusing to overwrite ",Out.file)}

###############################################################################
# Pillar metadata
###############################################################################
# rung semantics, read off ClusterBootstrap.R's engine dispatch and confirmed
# against the stored cells (rung 1 = lm, 2/3 = glmmTMB, AIS = bam-ocat):
#   mechanism / outcome  1 unadjusted difference, 2 adjusted difference,
#                        3 adjusted log rate ratio
#   severity             1 unadjusted mean difference, 2 adjusted
#   ais                  1 unadjusted log common OR, 2 adjusted (ocat)
PillarSpec<-
  list(
    mechanism=
      list(estimand="Estimand.TraumaMechanism", vars="VarsMechanism.df",
           meta=NA_character_, n.rung=3L,
           rung.label=c("Unadjusted","Adjusted RD","Adjusted RR"),
           scale=c("difference","difference","log-ratio"),
           vartype="binary"),
    severity=
      list(estimand="Estimand.TraumaSeverity", vars="VarsSeverity.df",
           meta=NA_character_, n.rung=2L,
           rung.label=c("Unadjusted","Adjusted MD"),
           scale=c("difference","difference"),
           vartype="continuous"),
    ais=
      list(estimand="Estimand.TraumaAIS", vars="VarsAIS.df",
           meta="Meta.TraumaAIS", n.rung=2L,
           rung.label=c("Unadjusted","Adjusted cOR"),
           scale=c("log-ratio","log-ratio"),
           vartype="ordinal"),
    outcome=
      list(estimand="Estimand.TraumaOutcome", vars="VarsOutcome.df",
           meta="Meta.TraumaOutcome", n.rung=3L,
           rung.label=c("Unadjusted","Adjusted RD","Adjusted RR"),
           scale=c("difference","difference","log-ratio"),
           vartype=NA_character_))   # mixed; resolved per variable below

# Variables whose response is continuous even inside an otherwise binary
# pillar. Taken from VarsOutcome.df$RRsupported being FALSE, which is the same
# fact Analysis.R uses to skip the RR rung for them.
ContinuousOutcomes<-c("HospitalFreeDays28","HospitalFreeDays90")

###############################################################################
# Load inputs
###############################################################################
AW<-new.env(); load(AW.file, envir=AW)
BootRuns<-CombineBootRunsChecked(Boot.runs$era1[["tag"]], Boot.runs$era2[["tag"]],
                                 Boot.runs$era1[["file"]], Boot.runs$era2[["file"]])
BootCells<-BootRuns$BootCells
B.done<-length(unique(BootCells$iteration))
message(sprintf("combined %s + %s (%d cells rows, B=%d) and %s",
                Boot.runs$era1[["file"]], Boot.runs$era2[["file"]],
                nrow(BootCells), B.done, basename(AW.file)))

PillarVars<-
  lapply(PillarSpec, function(.s){
    .v<-AW[[.s$vars]]
    .keep<-.v[["Characteristics"]]!="Blanc_00"     # layout spacer row
    data.frame(variable=.v[["Characteristics"]][.keep],
               label=.v[["Labels"]][.keep], stringsAsFactors=FALSE)})

# Row layout per pillar, in Vars*.df order, with the "Blanc_00" spacer rows
# kept and flagged as section headings. Carried into the saved object so
# TablesResults.R reproduces the manuscript's block structure without having
# to reach back into the Analysis.R workspace.
PillarLayout<-
  lapply(PillarSpec, function(.s){
    .v<-AW[[.s$vars]]
    data.frame(variable=.v[["Characteristics"]],
               label=.v[["Labels"]],
               is.heading=.v[["Characteristics"]]=="Blanc_00",
               stringsAsFactors=FALSE)})

###############################################################################
# 1. Point estimates, per era (mean over the m imputations, mice::pool)
###############################################################################
# The exposure coefficient is the CM_Stroke row of each tidy fit table.
StrokeRow<-
  function(.df){
    if(is.null(.df)||!is.data.frame(.df)){
      return(c(est=NA_real_,se=NA_real_,lo=NA_real_,hi=NA_real_))}
    .i<-grep("CM_Stroke", as.character(.df$term))
    if(length(.i)!=1){
      return(c(est=NA_real_,se=NA_real_,lo=NA_real_,hi=NA_real_))}
    .g<-function(.cn) if(.cn %in% names(.df)) as.numeric(.df[.i,.cn]) else NA_real_
    c(est=.g("estimate"), se=.g("std.error"),
      lo=.g("conf.low"), hi=.g("conf.high"))}

EraEstimates<-
  do.call(
    rbind,
    lapply(names(PillarSpec), function(.p){
      .s<-PillarSpec[[.p]]; .o<-AW[[.s$estimand]]; .pv<-PillarVars[[.p]]
      do.call(rbind, lapply(seq_len(nrow(.pv)), function(.k){
        do.call(rbind, lapply(seq_len(.s$n.rung), function(.r){
          do.call(rbind, lapply(1:2, function(.e){
            .v<-StrokeRow(.o[[.e]][[.k]][[.r]])
            data.frame(era=as.character(.e), pillar=.p,
                       variable=.pv$variable[.k], label=.pv$label[.k],
                       rung=.r, estimate=.v[["est"]], model.se=.v[["se"]],
                       model.lo=.v[["lo"]], model.hi=.v[["hi"]],
                       est.source="Estimand (mean over imputations)",
                       stringsAsFactors=FALSE)}))}))}))}))

###############################################################################
# 2. Pooled rows
###############################################################################
# The pooled POINT estimate is computed in BootTableD2 (functions_results.R,
# PoolBootW: fixed weights 1/Var_boot from the era replicates) from the two
# era point estimates; `estimate` is left NA here. The model.* columns of the
# pooled rows keep, as a DIAGNOSTIC ONLY, the earlier model-based pooling
# (MetaPoolIV common effect over the era estimates and model SEs); no
# reported number uses them.
PooledEstimates<-
  do.call(
    rbind,
    lapply(names(PillarSpec), function(.p){
      .s<-PillarSpec[[.p]]; .pv<-PillarVars[[.p]]
      do.call(rbind, lapply(seq_len(nrow(.pv)), function(.k){
        do.call(rbind, lapply(seq_len(.s$n.rung), function(.r){
          .se<-.lo<-.hi<-NA_real_
          .d<-dplyr::filter(EraEstimates, pillar==.p,
                            variable==.pv$variable[.k], rung==.r)
          if(nrow(.d)==2&&all(is.finite(.d$estimate))&&
             all(is.finite(.d$model.se))&&all(.d$model.se>0)){
            .mp<-MetaPoolIV(.d$estimate, .d$model.se, method="common")
            .se<-.mp$se; .lo<-.mp$ci.lo; .hi<-.mp$ci.hi}
          data.frame(era="pooled", pillar=.p, variable=.pv$variable[.k],
                     label=.pv$label[.k], rung=.r, estimate=NA_real_,
                     model.se=.se, model.lo=.lo, model.hi=.hi,
                     est.source=NA_character_, stringsAsFactors=FALSE)}))}))}))

###############################################################################
# 3-4. Bootstrap intervals, replicate success, estimable (D2)
###############################################################################
# functions_results.R::BootTableD2 holds the percentile rule, the cross-era
# combination (PoolBootW) and the D2 estimable rule, shared with
# BuildSensTables.R and (PoolBootW) BootExtPost.R. rung labels, scales and response types are
# attached first, since BootTableD2 exponentiates the log-ratio rungs.
ResultTables<-
  dplyr::bind_rows(EraEstimates, PooledEstimates) %>%
  dplyr::mutate(
    rung.label=
      vapply(seq_len(dplyr::n()),
             function(.i) PillarSpec[[pillar[.i]]]$rung.label[rung[.i]], ""),
    scale=
      vapply(seq_len(dplyr::n()),
             function(.i) PillarSpec[[pillar[.i]]]$scale[rung[.i]], ""),
    vartype=
      dplyr::case_when(
        pillar=="mechanism" ~ "binary",
        pillar=="severity"  ~ "continuous",
        pillar=="ais"       ~ "ordinal",
        variable %in% ContinuousOutcomes ~ "continuous",
        TRUE ~ "binary"))
ResultTables<-
  BootTableD2(BootCells, ResultTables, success=SuccessThreshold) %>%
  dplyr::arrange(match(pillar, names(PillarSpec)),
                 match(era, c("pooled","1","2")), variable, rung) %>%
  dplyr::select(era, pillar, variable, label, vartype, rung, rung.label, scale,
                estimate, model.se, model.lo, model.hi,
                b.med, b.lo, b.hi, B.ok, ok.share, estimable, status,
                est.exp, b.lo.exp, b.hi.exp, est.source,
                w.1, w.2, var.boot.1, var.boot.2)

###############################################################################
# 5. Unadjusted descriptives by exposure
###############################################################################
# CONVENTION, taken from Table 1 of Manuscript_TraumaInStroke.qmd and the
# block that builds it (Analysis.R Results[[3]], and the mechanism block that
# adds the combined-era column):
#   - IMPUTED data, not complete cases. All N.impute completed datasets are
#     stacked and each row carries MIweights = mean(n)/n_i/m, so the summary
#     is the average over the imputations and the weighted total returns the
#     mean dataset size. This is the "averaging across multiply imputed
#     datasets" the manuscript footnotes describe.
#   - UNADJUSTED means MIweights only: no IPW. (Table 1's right half uses
#     MIweights*sIPW; that is the weighted half and is not wanted here.)
#   - Binary variables: "{n} ({p})", n to 0 and p to 1 decimal.
#   - Continuous variables: "{mean} ({sd})", both to 0 decimals.
#   - Exposure groups are relabelled "History of stroke" / "Control", the same
#     factor flip Analysis.R applies.
# The summaries are produced by the project's own BuildDescTable() (a
# tbl_svysummary wrapper), so the statistic, digits and survey handling are
# not reimplemented here. Era scope 3 ("pooled") stacks both eras, exactly as
# Analysis.R's mechanism block does with list(1,2,c(1,2)).
if(!is.null(Desc.reuse.file)){
  # The descriptives, group sizes and their validation are independent of the
  # estimates and the pooling rule; copied unchanged from the earlier build.
  .D<-new.env(); load(Desc.reuse.file, envir=.D)
  ResultDescriptives<-.D$ResultDescriptives
  ResultGroupN<-.D$ResultTablesMeta$group.n
  DescValidation<-.D$ResultTablesMeta$descriptive.validation
  N.impute<-as.integer(sub("^.*all ([0-9]+) completed.*$","\\1",
                           .D$ResultTablesMeta$descriptive.convention))
  stopifnot(is.data.frame(ResultDescriptives), is.data.frame(ResultGroupN),
            is.finite(N.impute))
  message(sprintf("descriptives copied from %s (%d rows)",
                  basename(Desc.reuse.file), nrow(ResultDescriptives)))
}else{
message("extracting MI state for the descriptives ...")
ExtractAnalysisState(c("ListTIS.2","ListTIS.3"))
message(sprintf("state extracted | N.impute %d | rows imp1 %s",
                N.impute,
                paste(sapply(ListTIS.3, function(.e) nrow(.e[[1]])),
                      collapse="/")))
rm(list=intersect(c("ListTIS.0","ListTIS.1","ListTIS.2"), ls()))
invisible(gc())

# MIweights. ExtractAnalysisState takes only the FIRST top-level assignment to
# ListTIS.3, so Analysis.R's later reassignment that adds MIweights is skipped
# by design. The formula is restated from Analysis.R lines 143-158 -- the one
# expression this file restates, cited the way ClusterBootstrap.R cites its
# engine calls.
for(.df in seq_along(ListTIS.3)){
  .n<-sapply(seq_len(N.impute), function(.i) nrow(ListTIS.3[[.df]][[.i]]))
  .w<-mean(.n)/.n/N.impute
  for(.i in seq_len(N.impute)){
    ListTIS.3[[.df]][[.i]]$MIweights<-.w[.i]}}

# One slim stacked frame per era: exposure, every pillar variable, MIweights.
.allvars<-unique(unlist(lapply(PillarVars, function(.d) .d$variable)))
DescData<-
  lapply(seq_along(ListTIS.3), function(.df){
    dplyr::bind_rows(lapply(seq_len(N.impute), function(.i){
      ListTIS.3[[.df]][[.i]] %>%
        dplyr::select(dplyr::all_of(c("CM_Stroke", .allvars, "MIweights"))) %>%
        dplyr::mutate(
          CM_Stroke=factor(!(CM_Stroke=="Yes"),
                           labels=c("History of stroke","Control")))}))})
message(sprintf("descriptive frames stacked: %s rows",
                paste(sapply(DescData, nrow), collapse="/")))

# Binary responses are converted to the same indicator the models use
# (I(var=="Yes") for the mechanism pillar, the Response column for the outcome
# pillar), so a "n (%)" cell counts exactly the events the estimand is about.
# Continuous and ordinal variables pass through as numerics.
.BinaryEventExpr<-
  stats::setNames(
    as.list(AW$VarsOutcome.df[["Response"]]),
    AW$VarsOutcome.df[["Characteristics"]])
MakeIndicators<-
  function(.d, .vars, .types){
    for(.k in seq_along(.vars)){
      .v<-.vars[.k]
      if(.types[.k]=="binary"){
        .e<-.BinaryEventExpr[[.v]]
        .d[[.v]]<-
          if(is.null(.e)){ .d[[.v]]=="Yes"            # mechanism: SI_* Yes/No
          }else{ as.logical(eval(parse(text=.e), envir=.d)) }
      }else{
        .d[[.v]]<-as.numeric(.d[[.v]])}}
    .d}

# WHY NOT BuildDescTable() HERE. BuildDescTable() wraps tbl_svysummary, which
# builds a survey design over the whole stacked frame; on the 9.5M- and 6.6M-row
# stacks (16.2M for the pooled scope) that does not finish in reasonable time.
# The three statistics Table 1 uses are therefore computed directly below. They
# are not a new convention -- the formulas were read off tbl_svysummary and are
# re-checked against BuildDescTable() by ValidateAgainstBuildDescTable() before
# anything is saved:
#     binary      n = sum(w*ind),  p = 100*sum(w*ind)/sum(w)
#     continuous  mean = sum(w*x)/sum(w),
#                 sd   = sqrt(sum(w*(x-mean)^2)/(sum(w)-1))
# and the group header N = round(sum(w)). Digits are Table 1's: n to 0 and p to
# 1 decimal; mean and sd to 0.
WStat<-
  function(.x, .w, .type){
    .keep<-!is.na(.x)&!is.na(.w)
    .x<-.x[.keep]; .w<-.w[.keep]
    .sw<-sum(.w)
    if(.type=="binary"){
      .n<-sum(.w*as.numeric(.x))
      sprintf("%s (%s)",
              format(round(.n), big.mark=",", trim=TRUE), foround(100*.n/.sw, 1))
    }else{
      .m<-sum(.w*.x)/.sw
      .sd<-sqrt(sum(.w*(.x-.m)^2)/(.sw-1))
      sprintf("%s (%s)", foround(.m, 0), foround(.sd, 0))}}

DescribeFrame<-
  function(.d, .vars, .labels, .types){
    do.call(
      rbind,
      lapply(seq_along(.vars), function(.k){
        .s<-dplyr::filter(.d, CM_Stroke=="History of stroke")
        .c<-dplyr::filter(.d, CM_Stroke=="Control")
        data.frame(
          variable=.vars[.k], label=.labels[.k], vartype=.types[.k],
          stat.stroke =WStat(.s[[.vars[.k]]], .s$MIweights, .types[.k]),
          stat.control=WStat(.c[[.vars[.k]]], .c$MIweights, .types[.k]),
          stringsAsFactors=FALSE)}))}

PillarTypes<-
  function(.p, .vars){
    dplyr::case_when(
      .p=="mechanism" ~ "binary",
      .p=="severity"  ~ "continuous",
      .p=="ais"       ~ "ordinal",
      .vars %in% ContinuousOutcomes ~ "continuous",
      TRUE ~ "binary")}

# Cross-check: on a SMALL stack (3 imputations of one era, so both the
# statistic and the stacking-with-MIweights are exercised) the direct
# computation must reproduce BuildDescTable() cell for cell. A mismatch stops
# the build rather than writing numbers that do not match Table 1.
ValidateAgainstBuildDescTable<-
  function(.df=2L, .imps=1:3, .pillar="severity"){
    .pv<-PillarVars[[.pillar]]
    .types<-PillarTypes(.pillar, .pv$variable)
    .d<-
      dplyr::bind_rows(lapply(.imps, function(.i){
        ListTIS.3[[.df]][[.i]] %>%
          dplyr::select(dplyr::all_of(c("CM_Stroke", .pv$variable,
                                        "MIweights"))) %>%
          dplyr::mutate(
            CM_Stroke=factor(!(CM_Stroke=="Yes"),
                             labels=c("History of stroke","Control")))})) %>%
      MakeIndicators(.pv$variable, .types)
    .mine<-DescribeFrame(.d, .pv$variable, .pv$label, .types)
    .ref<-
      suppressWarnings(
        BuildDescTable(data=.d, exposure="CM_Stroke", varlist=.pv$variable,
                       LabVars=.pv$label, weights="MIweights") %>%
          dplyr::as_tibble() %>% as.data.frame(stringsAsFactors=FALSE))
    names(.ref)[1]<-"label.out"
    .ref<-.ref[match(.pv$label, .ref$label.out), , drop=FALSE]
    .cmp<-
      data.frame(
        variable=.pv$variable,
        mine.stroke=.mine$stat.stroke,  ref.stroke=as.character(.ref[[2]]),
        mine.control=.mine$stat.control, ref.control=as.character(.ref[[3]]),
        stringsAsFactors=FALSE)
    .cmp$agree<-
      .cmp$mine.stroke==.cmp$ref.stroke&.cmp$mine.control==.cmp$ref.control
    message(sprintf("validation vs BuildDescTable (era %d, imputations %s, %s): %d/%d cells agree",
                    .df, paste(range(.imps), collapse="-"), .pillar,
                    sum(.cmp$agree), nrow(.cmp)))
    if(!all(.cmp$agree)){
      print(.cmp[!.cmp$agree, , drop=FALSE])
      stop("direct descriptive computation does not reproduce BuildDescTable")}
    .cmp}

# ListTIS.3 is still needed for the validation, so it is dropped after it.
DescValidation<-
  c(list(severity=ValidateAgainstBuildDescTable(.pillar="severity")),
    list(mechanism=ValidateAgainstBuildDescTable(.pillar="mechanism")),
    list(outcome=ValidateAgainstBuildDescTable(.pillar="outcome")))

rm(ListTIS.3); invisible(gc())

EraScope<-list(`1`=1L, `2`=2L, pooled=c(1L,2L))
ResultDescriptives<-
  do.call(
    rbind,
    lapply(names(PillarSpec), function(.p){
      .pv<-PillarVars[[.p]]
      .types<-PillarTypes(.p, .pv$variable)
      do.call(rbind, lapply(names(EraScope), function(.sc){
        .d<-
          dplyr::bind_rows(DescData[EraScope[[.sc]]]) %>%
          dplyr::select(dplyr::all_of(c("CM_Stroke", .pv$variable,
                                        "MIweights"))) %>%
          MakeIndicators(.pv$variable, .types)
        cbind(era=.sc, pillar=.p,
              DescribeFrame(.d, .pv$variable, .pv$label, .types))}))}))

# Weighted group sizes, for the column headers.
ResultGroupN<-
  do.call(
    rbind,
    lapply(names(EraScope), function(.sc){
      .d<-dplyr::bind_rows(DescData[EraScope[[.sc]]])
      .s<-.d %>% dplyr::group_by(CM_Stroke) %>%
        dplyr::summarise(n=sum(MIweights), .groups="drop")
      data.frame(era=.sc,
                 n.stroke =.s$n[.s$CM_Stroke=="History of stroke"],
                 n.control=.s$n[.s$CM_Stroke=="Control"],
                 stringsAsFactors=FALSE)}))

}

ResultTablesMeta<-
  list(
    edit.token="TIS-POOL-BOOTW-20261203-A",
    built=format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    workspace=basename(AW.file),
    pooling=paste("cross-era: common-effect inverse-variance with FIXED weights",
                  "w_e = 1/Var_boot,e (variance of the era-e replicate estimates",
                  "over the usable replicates, analysis scale, log for ratios);",
                  "the same weights for the point and every paired replicate",
                  "(PoolBootW, functions_results.R). model.* of pooled rows:",
                  "earlier model-SE pooling, diagnostic only."),
    descriptives.from=if(is.null(Desc.reuse.file)) "recomputed" else basename(Desc.reuse.file),
    boot.cells=c(era1=Boot.runs$era1[["file"]], era2=Boot.runs$era2[["file"]]),
    boot.sources=BootRuns$sources,
    B=B.done, success.threshold=SuccessThreshold,
    estimable.rule=
      paste("D2: per era, point estimate present and B.ok/B >= 0.80;",
            "pooled, both eras estimable and pooled replicates",
            "(both eras ok with a finite estimate) >= 0.80 of B"),
    group.n=ResultGroupN,
    pillar.layout=PillarLayout,
    descriptive.validation=DescValidation,
    descriptive.convention=
      paste("imputed data, all", N.impute,
            "completed datasets stacked with MIweights = mean(n)/n_i/m;",
            "unadjusted = MIweights only, no IPW;",
            "binary {n} ({p}) 0/1 decimals; continuous {mean} ({sd}) 0/0;",
            "statistics computed directly and cross-checked against",
            "BuildDescTable() on a 3-imputation stack"),
    pillar.spec=PillarSpec)

save(ResultTables, ResultDescriptives, ResultTablesMeta, file=Out.file)
message(sprintf("saved %s (%.1f KB) | ResultTables %d rows | ResultDescriptives %d rows",
                basename(Out.file), file.size(Out.file)/1024,
                nrow(ResultTables), nrow(ResultDescriptives)))
