# TablesResults.R (TraumaInStroke)
# EDIT-TOKEN: TIS-RESULTS-TABLES-20261006-C
# EDIT-TOKEN: TIS-REPORTING-PIPELINE-20261124-R1 (file names from ResultsConfig.R)
# EDIT-TOKEN: TIS-MS-REVISE3-20261205-A (digits map and signs, short footnotes,
#             Table 1 and its after-weighting supplement)
#
# Formatting layer for Tables 2-4 and their per-era supplements. Consumes the
# data built by BuildResultTables.R (the `main` file of ResultsConfig.R) and
# returns huxtable objects. Sourced by the qmd files; it computes nothing
# and decides nothing about the estimates. The exploratory supplement tables
# (E1-E4) live in TablesExploratory.R, sourced at the end of this file.
#
# TABLE SHAPE
#   Variables | History of stroke | Control | Risk difference (or Mean
#   difference, or Difference) | Risk ratio
#   (column names are written in full; no abbreviation heads a column)
#   - the two middle columns are UNADJUSTED descriptives for the SAME era as
#     the table (pooled = both datasets stacked), from ResultDescriptives
#   - RD is rung 2 (adjusted difference), RR is rung 3 (adjusted log risk
#     ratio, exponentiated). Both carry the facility-cluster bootstrap
#     percentile interval, never the model SE.
#
# AIS is excluded from every table: it is the ordinal (proportional-odds)
# pillar and is presented as a figure, not a table. HasOrdinal() re-checks
# that nothing ordinal survives the exclusion, and the RR column is headed
# "Risk ratio or common odds ratio" if anything does.

library(huxtable)
if(!exists("data.loc")) source("BeforeAnalysis.R")
if(!exists("LoadResults")) source("ResultsConfig.R")

# ResultTables, ResultDescriptives, ResultTablesMeta: always (re)taken from
# the configured file, so a stale object in the session can never be used.
LoadResults("main")

# Era labels for the column headers. The era keys are the ones
# BuildResultTables.R writes: "1", "2", "pooled".
EraLabel<-
  c(`1`="JTDB2004 dataset (2004\u20132019)",
    `2`="JTDB2019 dataset (2019\u20132024)",
    pooled="Both datasets combined")
PillarTitle<-
  c(mechanism="Mechanisms of injury",
    severity ="Trauma severity",
    outcome  ="Outcomes")
# Rung numbers carrying the difference and the ratio estimand.
RUNG.RD<-2L
RUNG.RR<-3L
AIS.PILLAR<-"ais"

# Number of imputations, for the footnote. BuildResultTables.R does not expose
# it as its own field, and this file must not change that data, so it is read
# out of the convention string the builder DOES record ("... all 30 completed
# datasets stacked ..."). Failing loudly beats printing a wrong count.
NImpute<-
  function(){
    .s<-ResultTablesMeta$descriptive.convention
    .m<-regmatches(.s, regexpr("all [0-9]+ completed", .s))
    if(length(.m)!=1){
      stop("cannot read the imputation count from ",
           "ResultTablesMeta$descriptive.convention")}
    as.integer(gsub("[^0-9]", "", .m))}

###############################################################################
# Digits and signs (TIS-MS-REVISE3-20261205-A, F15)
###############################################################################
# ONE digits map per continuous variable, used by every table builder (main,
# dataset-specific, truncation, exploratory) and by the inline helpers, so the
# text and the tables agree. The same digits apply to the unadjusted mean (SD)
# and to the mean difference and its CI limits. Risk differences (percentage
# points) keep 1 decimal and ratios 2. A continuous variable not in the map
# stops the build rather than printing at a guessed resolution.
DIGITS.CONT<-
  c(SBP=0,                  # systolic blood pressure, mmHg
    RR=0,                   # respiratory rate, /min
    Temp=1,                 # body temperature, deg C
    GCS=0,                  # Glasgow Coma Scale
    TRIAGES.score=0,
    ISS=0,
    HospitalFreeDays28=0,
    HospitalFreeDays90=0)
DIGITS.RD<-1L
DIGITS.RATIO<-2L
DigitsCont<-
  function(variable){
    .v<-sub("^.*:","",variable)        # E1 keys are "<Sex>:<pillar>:<var>"
    if(!.v %in% names(DIGITS.CONT)){
      stop("no entry in DIGITS.CONT (TablesResults.R) for continuous variable ",.v)}
    DIGITS.CONT[[.v]]}
# Signed difference: "+" for a positive value, the true minus sign (U+2212)
# for a negative one, no sign for a value that rounds to 0.
SignedNum<-
  function(x,digits){
    vapply(x,function(.x){
      if(!is.finite(.x)) return(NA_character_)
      .r<-round(.x,digits)
      .s<-formatC(abs(.r),format="f",digits=digits,big.mark=",")
      if(.r>0) paste0("+",.s) else if(.r<0) paste0("\u2212",.s) else .s},"",
      USE.NAMES=FALSE)}
CellDiff<-
  function(est,lo,hi,digits){
    sprintf("%s [%s, %s]",SignedNum(est,digits),SignedNum(lo,digits),
            SignedNum(hi,digits))}
# Unadjusted mean (SD) of a continuous response at its digits, from the
# numeric means/SDs of the `descnum` file (BuildDescDigits.R; checked there to
# reproduce the stored 0-decimal strings). era "1", "2" or "pooled"; group
# "stroke" or "control".
DescContStat<-
  function(variable,era,group){
    .d<-get("DescContinuous",envir=LoadResultFile("descnum"))
    .r<-.d[.d$variable==variable&.d$era==era&.d$group==group,,drop=FALSE]
    if(nrow(.r)!=1){stop("descnum: no row for ",variable," / ",era," / ",group)}
    .k<-DigitsCont(variable)
    sprintf("%s (%s)",formatC(.r$mean,format="f",digits=.k,big.mark=","),
            formatC(.r$sd,format="f",digits=.k,big.mark=","))}

###############################################################################
# UpgradeHux - make a stored huxtable printable under the installed huxtable
###############################################################################
# Results[[3]] (Table 1) was saved under an older huxtable and lacks attributes
# that newer versions require (cell_note, breakable, table_notes, ...), so
# width<- and printing fail. Missing attributes are taken from a fresh
# huxtable of the same dimensions; attributes `ht` already has are untouched.
UpgradeHux<-
  function(ht){
    .fresh<-huxtable::as_hux(as.matrix(as.data.frame(ht)), add_colnames=FALSE)
    stopifnot(identical(dim(.fresh), dim(ht)))
    for(.a in setdiff(names(attributes(.fresh)), names(attributes(ht)))){
      attr(ht, .a)<-attr(.fresh, .a)}
    ht}

###############################################################################
# Exposure-group label (TIS-MS-LABELS-20261202-A)
###############################################################################
# The group label is "History of stroke". Tables built here write it directly;
# Results[[3]] (Table 1) was saved with "Preinjury Stroke" and is relabelled at
# display time (no rebuild). Only cells whose whole text is the old label, or
# that start with it before "\n" or " (", are changed; "Preinjury
# comorbidities" and every number are untouched.
STROKE.GROUP.LABEL<-"History of stroke"
RelabelStrokeGroup<-
  function(ht){
    for(.j in seq_len(ncol(ht))){
      .v<-ht[[.j]]
      if(!is.character(.v)) next
      .new<-sub("^Preinjury [Ss]troke(?=$|\n| \\()",STROKE.GROUP.LABEL,.v,perl=TRUE)
      if(!identical(.new,.v)) ht[[.j]]<-.new}
    ht}

###############################################################################
# Helpers
###############################################################################
# foround() from BeforeAnalysis.R gives fixed-decimal formatting; Cell.b()
# gives "est [lo, hi]". Both are reused rather than restated.
NEstring<-"NE"

# A cell: "est [lo, hi]" at `digits`, after multiplying by `mult`. Returns NE
# for a cell the harness declared not estimable, and "" for a cell that does
# not apply to this variable (e.g. the ratio column of a continuous row).
# Differences (not .exp) are signed (F15); ratios are not.
Cell.res<-
  function(.row, .digits=1, .mult=1, .exp=FALSE, .blank=FALSE){
    if(isTRUE(.blank)||nrow(.row)==0){return("")}
    if(!isTRUE(.row$estimable[1])){return(NEstring)}
    .e<-if(.exp){.row$est.exp[1]}else{.row$estimate[1]*.mult}
    .l<-if(.exp){.row$b.lo.exp[1]}else{.row$b.lo[1]*.mult}
    .h<-if(.exp){.row$b.hi.exp[1]}else{.row$b.hi[1]*.mult}
    if(!is.finite(.e)||!is.finite(.l)||!is.finite(.h)){return(NEstring)}
    if(.exp) Cell.b(.e, .l, .h, xdigits=.digits, yzdigits=.digits) else
      CellDiff(.e, .l, .h, .digits)}

# Does any variable in this set use the ordinal (proportional-odds) model?
HasOrdinal<-
  function(.d){any(.d$vartype=="ordinal", na.rm=TRUE)}

# Variables with no display label, reported rather than silently blanked.
UnlabelledVars<-
  function(.d){
    .u<-unique(.d$variable[is.na(.d$label)|trimws(.d$label)==""])
    .u[order(.u)]}

# DISPLAY-LABEL MAP. Applied here only -- the labels in the saved
# ResultTables/ResultDescriptives and in Analysis.R's VarsBaseline.df are left
# alone, so Table 1 (Results[[3]]) is unaffected and nothing upstream moves.
#   - "Celcius" -> "Celsius" (misspelling in VarsSeverity.df)
#   - "ER mortality" -> "ED mortality", matching the manuscript, which uses
#     "emergency department (ED)" throughout
#   - a leading "The " is dropped, so "The Glasgow coma scale" prints as
#     "Glasgow coma scale"
# LabelsFixedHere() reports which labels the map actually changed, so the same
# strings can be located in Table 1 and corrected at source separately.
DisplayLabel<-
  function(.l){
    .l<-gsub("Celcius", "Celsius", .l, fixed=TRUE)
    .l<-gsub("ER mortality", "ED mortality", .l, fixed=TRUE)
    .l<-sub("^The ", "", .l)
    # F15-3 (TIS-MS-REVISE3-20261205-A): units and capitalisation.
    .l<-gsub("Body temperature, Celsius", "Body temperature, \u00b0C", .l, fixed=TRUE)
    .l<-gsub("Respiratory rate, /minute", "Respiratory rate, /min", .l, fixed=TRUE)
    .l<-gsub("Glasgow coma scale", "Glasgow Coma Scale", .l, fixed=TRUE)
    # TIS-MS-POLISH-20261215-B: the row is the score ("Glasgow Coma Scale score").
    .l<-sub("Glasgow Coma Scale$", "Glasgow Coma Scale score", .l)
    .l<-gsub("hospital free days", "hospital-free days", .l, fixed=TRUE)
    # J4-6 (TIS-MS-PROOF1-20261209-B): one term, "in-hospital mortality".
    .l<-sub("^Hospital mortality", "In-hospital mortality", .l)
    .l}
# Column names of the estimate columns, written in full (no abbreviation
# heads a column), and the footnote sentences that go with them.
HEAD.RD<-"Risk difference"
HEAD.MD<-"Mean difference"
HEAD.DIFF<-"Difference"
HEAD.RR<-"Risk ratio"
HEAD.COR<-"Common odds ratio"
HEAD.RATIO.OR<-"Risk ratio or common odds ratio"
NOTE.DIFF<-paste("Differences are risk differences in percentage points for",
                 "binary outcomes and mean differences for continuous outcomes.")
NOTE.RD<-"Risk differences are in percentage points."
# "A, a; B, b." from the abbreviations a table still uses; NULL when none.
AbbrevLine<-
  function(.ab){
    if(length(.ab)==0){return(NULL)}
    paste0(paste(.ab,collapse="; "),".")}
# Body-region row label of the tables that list the AIS regions.
RegionLabel<-function(.l) sub("^Surface$","Body surface",.l)
LabelsFixedHere<-
  function(.labels){
    .in<-unique(.labels[!is.na(.labels)])
    .out<-DisplayLabel(.in)
    .k<-.in!=.out
    if(!any(.k)) return(data.frame(from=character(0), to=character(0)))
    data.frame(from=.in[.k], to=.out[.k], stringsAsFactors=FALSE)}

###############################################################################
# MakeResultTable
###############################################################################
# pillars: one or more of "mechanism", "severity", "outcome" (AIS is dropped
#          with a message if passed).
# era    : "pooled" (default), "1" or "2".
# Returns a huxtable. attr(x,"notes") carries the unlabelled-variable and
# ordinal-model findings so a caller can report them.
MakeResultTable<-
  function(pillars, era=c("pooled","1","2")){
    era<-match.arg(era)
    if(AIS.PILLAR %in% pillars){
      message("MakeResultTable: dropping the ordinal AIS pillar (presented as a figure)")
      pillars<-setdiff(pillars, AIS.PILLAR)}
    .rt<-dplyr::filter(ResultTables, era==!!era, pillar %in% pillars,
                       pillar!=AIS.PILLAR)
    .ds<-dplyr::filter(ResultDescriptives, era==!!era, pillar %in% pillars,
                       pillar!=AIS.PILLAR)
    if(nrow(.rt)==0){stop("no ResultTables rows for era ",era)}
    .ordinal<-HasOrdinal(.rt)
    .ratio.head<-if(.ordinal){HEAD.RATIO.OR}else{HEAD.RR}
    .has.cont<-any(.rt$vartype=="continuous", na.rm=TRUE)
    # A table whose every row is continuous has no ratio estimand at all
    # (Analysis.R fits none), so the column would be entirely blank: drop it.
    # Table 3 and its two supplements are the all-continuous case.
    .all.cont<-all(.rt$vartype=="continuous", na.rm=TRUE)
    .has.bin<-any(.rt$vartype=="binary", na.rm=TRUE)
    # "Mean difference" alone when nothing in the table is a risk difference;
    # "Difference" only where the two genuinely coexist (Table 4).
    .diff.head<-
      if(.all.cont){HEAD.MD}else if(.has.cont){HEAD.DIFF}else{HEAD.RD}
    .unlab<-UnlabelledVars(.rt)
    .ncol<-if(.all.cont){4L}else{5L}
    .fixed<-LabelsFixedHere(.rt$label)

    # Body rows follow the ORDER of the Vars*.df the pillar came from, with
    # the layout spacer rows (Characteristics == "Blanc_00") reinstated as
    # section headings -- the same block structure as the manuscript tables.
    .body<-list()
    for(.p in pillars){
      .vdf<-ResultTablesMeta$pillar.layout[[.p]]
      if(is.null(.vdf)){stop("no saved layout for pillar: ",.p)}
      for(.i in seq_len(nrow(.vdf))){
        .v<-.vdf$variable[.i]
        .l<-.vdf$label[.i]
        if(isTRUE(.vdf$is.heading[.i])){
          .body[[length(.body)+1]]<-
            c(DisplayLabel(.l), rep("", .ncol-1L), heading="1")
          next}
        .rd<-dplyr::filter(.rt, variable==.v, rung==RUNG.RD)
        .rr<-dplyr::filter(.rt, variable==.v, rung==RUNG.RR)
        if(nrow(.rd)==0){next}            # not analysed in this era
        .d<-dplyr::filter(.ds, variable==.v)
        .cont<-identical(.rd$vartype[1],"continuous")
        # Continuous descriptives at the digits of the map (F15), from the
        # numeric means/SDs; binary ones as stored.
        .body[[length(.body)+1]]<-
          c(DisplayLabel(.l),
            if(.cont) DescContStat(.v,era,"stroke") else
              if(nrow(.d)) .d$stat.stroke[1]  else "",
            if(.cont) DescContStat(.v,era,"control") else
              if(nrow(.d)) .d$stat.control[1] else "",
            # Binary differences are reported in PERCENTAGE POINTS, so the
            # risk difference is multiplied by 100; a continuous row's
            # difference is a mean difference in the variable's own units and
            # is not rescaled.
            Cell.res(.rd, .digits=if(.cont){DigitsCont(.v)}else{DIGITS.RD},
                     .mult=if(.cont){1}else{100}),
            # The ratio column is blank for a continuous response: no risk
            # ratio is defined, and Analysis.R fits none. In an all-continuous
            # table the column itself is gone, so nothing is emitted.
            if(.all.cont){NULL}else{
              Cell.res(.rr, .digits=DIGITS.RATIO, .exp=TRUE, .blank=.cont)},
            heading="0")}}
    .m<-do.call(rbind, lapply(.body, function(.r) unname(.r[seq_len(.ncol)])))
    .is.head<-
      vapply(.body, function(.r) unname(.r[[.ncol+1L]])=="1", TRUE)
    # Whether NE is actually printed, read off the rendered cells rather than
    # inferred from the data, so the footnote can never promise an
    # abbreviation the table does not contain.
    .has.ne<-any(.m==NEstring, na.rm=TRUE)

    .n<-ResultTablesMeta$group.n
    .n<-.n[.n$era==era, , drop=FALSE]
    .hdr2<-
      c("Variables",
        sprintf("History of stroke\n(N = %s)", format(round(.n$n.stroke), big.mark=",")),
        sprintf("Control\n(N = %s)",          format(round(.n$n.control), big.mark=",")),
        .diff.head,
        if(.all.cont){NULL}else{.ratio.head})
    .hdr1<-
      c(EraLabel[[era]],"Unadjusted","Unadjusted","Adjusted",
        if(.all.cont){NULL}else{"Adjusted"})

    .ht<-huxtable::as_hux(rbind(.hdr1, .hdr2, .m), add_colnames=FALSE)
    huxtable::number_format(.ht)<-NA          # every cell is already a string
    huxtable::align(.ht)[,1]<-"left"
    huxtable::align(.ht)[,2:.ncol]<-"right"
    huxtable::align(.ht)[1:2,]<-"center"
    huxtable::align(.ht)[1:2,1]<-"left"
    huxtable::bold(.ht)[1:2,]<-TRUE
    huxtable::top_border(.ht)[1,]<-1
    huxtable::bottom_border(.ht)[2,]<-1
    huxtable::bottom_border(.ht)[nrow(.ht),]<-1
    huxtable::colspan(.ht)[1,2]<-2
    # The adjusted span covers one column when the ratio column is dropped.
    huxtable::colspan(.ht)[1,4]<-if(.all.cont){1L}else{2L}
    if(any(.is.head)){
      huxtable::italic(.ht)[which(.is.head)+2,1]<-TRUE}
    huxtable::valign(.ht)<-"bottom"
    huxtable::width(.ht)<-1
    # No caption: the qmd heading above each chunk carries the table title,
    # and a huxtable caption would repeat it.

    # Footnotes (TIS-MS-REVISE3-20261205-A, F13): the short set common to
    # every result table. Methods are not repeated here (no model, weighting,
    # bootstrap or pooling description); the qmd adds only what is specific
    # to one table. Every claim is a property of the pipeline.
    .notes<-
      c(sprintf(paste("Unadjusted columns show %s before weighting, averaged",
                      "across the multiply-imputed datasets."),
                if(.has.bin&&.has.cont){"n (%) or mean (SD)"}else if(.has.bin){
                  "n (%)"}else{"mean (SD)"}),
        if(identical(era,"pooled")){
          paste("Adjusted columns show doubly robust estimates combined across",
                "the two datasets, with 95% confidence intervals from the",
                "facility-cluster bootstrap in brackets.")
        }else{
          paste("Adjusted columns show doubly robust estimates, with 95%",
                "confidence intervals from the facility-cluster bootstrap in",
                "brackets.")},
        if(.all.cont){NULL}else{
          "Ratio estimates are conditional on the covariates and the treating hospital."},
        # What the difference column holds (the column names are not
        # abbreviated, so the units are stated in a sentence).
        if(.has.bin&&.has.cont){NOTE.DIFF}else if(.has.bin){NOTE.RD}else{NULL},
        # NE. In a combined table whose NE cells all come from one dataset
        # that failed (status "not estimable (era k not estimable)"), ONE
        # sentence names the variable, the rule and the dataset
        # (TIS-MS-POLISH-20261215-A; it replaces a sentence on the cell plus
        # the abbreviation line). Otherwise the abbreviation line alone.
        if(.has.ne){
          .nr<-if(identical(era,"pooled")){
            .rt[grepl("^not estimable \\(era [12] not estimable\\)$",.rt$status),]
          }else{.rt[0,]}
          if(nrow(.nr)>0&&nrow(.nr)==sum(!.rt$estimable,na.rm=TRUE)){
            sprintf(paste("NE, not estimable: for %s, fewer than %.0f%% of the",
                          "bootstrap replicates converged in the %s dataset, so",
                          "no combined %s is given."),
                    tolower(DisplayLabel(.nr$label)),
                    100*ResultTablesMeta$success.threshold,
                    c("1"="JTDB2004","2"="JTDB2019")[
                      sub("^not estimable \\(era ([12]).*$","\\1",.nr$status)],
                    ifelse(.nr$rung==RUNG.RR,"risk ratio","risk difference"))
          }else{
            AbbrevLine(sprintf("NE, not estimable (fewer than %.0f%% of bootstrap replicates converged)",
                               100*ResultTablesMeta$success.threshold))}
        }else{NULL})
    for(.s in .notes){
      .ht<-huxtable::add_footnote(.ht, .s, border=0)}
    attr(.ht,"notes")<-
      list(unlabelled=.unlab, has.ordinal=.ordinal,
           ratio.header=if(.all.cont){NA_character_}else{.ratio.head},
           diff.header=.diff.head, ratio.column.dropped=.all.cont,
           labels.fixed=.fixed)
    # The footnote STRINGS are kept as an attribute as well as being appended
    # as rows, so a caller rendering to something other than huxtable's own
    # output (markdown, for instance) can place them itself.
    attr(.ht,"footnotes")<-.notes
    attr(.ht,"body")<-
      list(header1=.hdr1, header2=.hdr2, cells=.m, is.heading=.is.head)
    .ht}

# Convenience wrappers for the numbered tables.
MakeTable2<-function(era="pooled") MakeResultTable("mechanism", era=era)
MakeTable3<-function(era="pooled") MakeResultTable("severity",  era=era)
MakeTable4<-function(era="pooled") MakeResultTable("outcome",   era=era)

###############################################################################
# MakeSensTable - weight-truncation sensitivity, POOLED ONLY
###############################################################################
# One supplementary table putting the primary estimates next to the
# truncated-weight ones for every estimand in the study: mechanism, severity,
# the AIS regions and the outcomes, under section headings.
#
#   Variables | Difference: primary, truncated | Risk ratio or common odds
#   ratio: primary, truncated
#
# Both column pairs carry facility-cluster bootstrap percentile intervals and
# honour `estimable` (BuildSensTables.R, TIS-FINALPREP-20261117-F1): the
# truncated columns come from the truncation bootstrap, in which every
# replicate clips its own weights. SensTrunc's model-based lo/hi are kept in
# the data for diagnostics and are not shown.
#
# Per-era sensitivity values are deliberately NOT shown; they stay in the
# SensTrunc data for anyone who wants them.
# Section headings for the combined sensitivity table.
PillarTitle.sens<-
  c(mechanism="Mechanisms of injury",
    severity ="Trauma severity",
    ais      ="Maximum Abbreviated Injury Scale by body region",
    outcome  ="Outcomes")

SENS.PILLARS<-c("mechanism","severity","ais","outcome")

# SensTrunc / SensTruncMeta come from the `trunc` file of ResultsConfig.R
# (no directory search, no newest-file rule: the configured file only).
# Loaded lazily so sourcing this file does not need the sensitivity file.
LoadSensTrunc<-
  function(){
    LoadResults("trunc")
    invisible(TRUE)}

MakeSensTable<-
  function(){
    LoadSensTrunc()
    .pr<-dplyr::filter(ResultTables, era=="pooled", pillar %in% SENS.PILLARS)
    .se<-dplyr::filter(SensTrunc,    era=="pooled", pillar %in% SENS.PILLARS)
    if(nrow(.se)==0){stop("no pooled rows in SensTrunc")}

    # Both cells use the bootstrap interval and honour `estimable`.
    .cell.pr<-
      function(.v,.rung,.digits,.mult,.exp){
        .r<-dplyr::filter(.pr, variable==.v, rung==.rung)
        if(nrow(.r)==0){return("")}
        if(!isTRUE(.r$estimable[1])){return(NEstring)}
        .e<-if(.exp){.r$est.exp[1]}else{.r$estimate[1]*.mult}
        .l<-if(.exp){.r$b.lo.exp[1]}else{.r$b.lo[1]*.mult}
        .h<-if(.exp){.r$b.hi.exp[1]}else{.r$b.hi[1]*.mult}
        if(!all(is.finite(c(.e,.l,.h)))){return(NEstring)}
        if(.exp) Cell.b(.e,.l,.h,xdigits=.digits,yzdigits=.digits) else
          CellDiff(.e,.l,.h,.digits)}
    .cell.se<-
      function(.v,.rung,.digits,.mult,.exp){
        .r<-dplyr::filter(.se, variable==.v, rung==.rung)
        if(nrow(.r)==0){return("")}
        if(!isTRUE(.r$estimable[1])){return(NEstring)}
        .e<-if(.exp){.r$est.exp[1]}else{.r$estimate[1]*.mult}
        .l<-if(.exp){.r$b.lo.exp[1]}else{.r$b.lo[1]*.mult}
        .h<-if(.exp){.r$b.hi.exp[1]}else{.r$b.hi[1]*.mult}
        if(!all(is.finite(c(.e,.l,.h)))){return(NEstring)}
        if(.exp) Cell.b(.e,.l,.h,xdigits=.digits,yzdigits=.digits) else
          CellDiff(.e,.l,.h,.digits)}

    .body<-list()
    for(.p in SENS.PILLARS){
      .lay<-ResultTablesMeta$pillar.layout[[.p]]
      if(is.null(.lay)){stop("no saved layout for pillar: ",.p)}
      # Section heading per pillar, so the four blocks are readable in one
      # table. The pillar's own spacer row supplies a sub-heading where it has
      # one (mechanism "Motor vehicle accident", severity "Physiological
      # status"). The AIS pillar's own sub-heading ("Abbreviated injury
      # scale") only repeats the section heading and is not shown.
      .body[[length(.body)+1]]<-
        c(PillarTitle.sens[[.p]],"","","","", heading="1")
      for(.i in seq_len(nrow(.lay))){
        .v<-.lay$variable[.i]; .l<-DisplayLabel(.lay$label[.i])
        if(identical(.p,"ais")){.l<-RegionLabel(.l)}
        if(isTRUE(.lay$is.heading[.i])){
          if(identical(.p,"ais")){next}
          .body[[length(.body)+1]]<-c(paste0("  ",.l),"","","","", heading="1")
          next}
        .row<-dplyr::filter(.se, variable==.v)
        if(nrow(.row)==0){next}
        .vt<-.row$vartype[1]
        .cont<-identical(.vt,"continuous")
        .ord <-identical(.vt,"ordinal")
        # Difference column: the adjusted difference rung, in percentage
        # points for a binary response and in the variable's own units for a
        # continuous one. The ordinal (AIS) pillar has no difference estimand
        # at all, so the two difference cells stay empty.
        .dd<-if(.cont){DigitsCont(.v)}else{DIGITS.RD}   # F15 digits map
        .d.pr<-if(.ord){""}else{
          .cell.pr(.v,RUNG.RD,.dd,if(.cont){1}else{100},FALSE)}
        .d.se<-if(.ord){""}else{
          .cell.se(.v,RUNG.RD,.dd,if(.cont){1}else{100},FALSE)}
        # Ratio column: the adjusted risk ratio for binary responses, the
        # adjusted common odds ratio for the AIS regions (which live on rung
        # 2, the adjusted ordinal rung), blank for continuous responses.
        .r.rung<-if(.ord){RUNG.RD}else{RUNG.RR}
        .r.pr<-if(.cont){""}else{.cell.pr(.v,.r.rung,DIGITS.RATIO,1,TRUE)}
        .r.se<-if(.cont){""}else{.cell.se(.v,.r.rung,DIGITS.RATIO,1,TRUE)}
        .body[[length(.body)+1]]<-
          c(paste0("  ",.l), .d.pr, .d.se, .r.pr, .r.se, heading="0")}}
    .m<-do.call(rbind, lapply(.body, function(.r) unname(.r[1:5])))
    .is.head<-vapply(.body, function(.r) unname(.r[[6]])=="1", TRUE)
    .has.ne<-any(.m==NEstring, na.rm=TRUE)

    .hdr1<-c("",HEAD.DIFF,HEAD.DIFF,HEAD.RATIO.OR,HEAD.RATIO.OR)
    .hdr2<-c("Variables","Primary","Truncated","Primary","Truncated")
    .ht<-huxtable::as_hux(rbind(.hdr1,.hdr2,.m), add_colnames=FALSE)
    huxtable::number_format(.ht)<-NA
    huxtable::align(.ht)[,1]<-"left"
    huxtable::align(.ht)[,2:5]<-"right"
    huxtable::align(.ht)[1:2,]<-"center"
    huxtable::align(.ht)[1:2,1]<-"left"
    huxtable::bold(.ht)[1:2,]<-TRUE
    huxtable::top_border(.ht)[1,]<-1
    huxtable::bottom_border(.ht)[2,]<-1
    huxtable::bottom_border(.ht)[nrow(.ht),]<-1
    huxtable::colspan(.ht)[1,2]<-2
    huxtable::colspan(.ht)[1,4]<-2
    if(any(.is.head)){
      huxtable::italic(.ht)[which(.is.head)+2,1]<-TRUE}
    huxtable::valign(.ht)<-"bottom"
    huxtable::width(.ht)<-1

    # Short footnotes (TIS-MS-REVISE3-20261205-A, F13-3/F16): what the two
    # columns are; the methods are in the (Supplemental) Methods.
    .notes<-
      c(paste("Adjusted doubly robust estimates combined across the two",
              "datasets, with 95% confidence intervals from the facility-cluster",
              "bootstrap in brackets. Dataset-specific estimates are not shown."),
        paste("Primary, the main analysis. Truncated, the same analysis with the",
              "stabilized weights truncated at the 1st and 99th percentiles",
              "within each exposure group."),
        "Ratio estimates are conditional on the covariates and the treating hospital.",
        NOTE.DIFF,
        AbbrevLine(c(
          if(.has.ne) sprintf("NE, not estimable (fewer than %.0f%% of bootstrap replicates converged)",
                              100*ResultTablesMeta$success.threshold))))
    # The truncation sentence restates SensTruncMeta$truncation.rule; stop if
    # the rule in the file is not the one described.
    stopifnot(grepl("1st and 99th percentile within exposure group",
                    SensTruncMeta$truncation.rule,fixed=TRUE))
    for(.s in .notes){
      .ht<-huxtable::add_footnote(.ht, .s, border=0)}
    attr(.ht,"footnotes")<-.notes
    attr(.ht,"body")<-
      list(header1=.hdr1, header2=.hdr2, cells=.m, is.heading=.is.head)
    attr(.ht,"notes")<-
      list(has.ne=.has.ne, truncation=SensTruncMeta$truncation.rule,
           cut.summary=SensTruncMeta$cut.summary)
    .ht}


###############################################################################
# Table 1 and its after-weighting supplement (TIS-MS-REVISE3-20261205-A, F9)
###############################################################################
# Both are the huxtables Analysis.R stored in Results[[3]] (no rebuild):
#   [[1]] before weighting: per dataset History of stroke | Control |
#         SMD before IPW | SMD after IPW (Table 1, unchanged columns);
#   [[2]] after weighting (sIPW): the same layout; the supplemental table
#         drops its "before IPW" column.
# Display-only relabelling: "SMD" -> "ASMD", row labels (typo and wording),
# the exposure-group label, and the hospital row. Numbers are untouched.
TABLE1.ROW.LABELS<-
  c("Age, year old"="Age, y",
    "Liver chirrhosis"="Liver cirrhosis",
    "Year of suffering injury"="Year of injury",
    # Comorbidity rows named as the items of Supplemental Table S2
    # (2026-12-10). Rows that hold an item of each dataset under different
    # item names keep their label: "Coronary heart disease", "Peptic ulcer",
    # "Solid malignancy", and the immunodeficiency row.
    "Peripheral arterial disease"="Peripheral vascular disease",
    "Psychotic disorder"="Psychiatric disorder",
    "Chronic obstructive lung disease"="Chronic obstructive pulmonary disease",
    "Chronic lung disease"="Chronic pulmonary disease",
    "Moderate to severe liver disease"="Moderate or severe liver disease",
    "Uncomplicated diabetes mellitus"="Diabetes without end-organ damage",
    "Advanced diabetes mellitus"="Diabetes with end-organ damage",
    "Moderate to severe kidney disease"="Moderate or severe chronic kidney disease",
    "Metastatic malignancy"="Metastatic solid tumor",
    "Hematologic disorders"="Hematological disease",
    "Lymphoma and multiple myeloma"="Lymphoma or multiple myeloma",
    "Adult immunodeficiency syndrome"="Acquired immunodeficiency syndrome",
    "Institutes"="Treating hospital")
# The "Other" row of a comorbidity block, by the block heading above it (the
# item names of Table S2). The "Other" of "Other conditions" stays "Other".
TABLE1.OTHER.LABELS<-
  c("Cardiovascular diseases"="Other cardiovascular disease",
    "Neuropsychological diseases"="Other neurological disease",
    "Respiratory diseases"="Other lung disease",
    "Digestive system diseases"="Other digestive disease",
    "Endocrine system diseases"="Other endocrine or metabolic disease")
Table1Relabel<-
  function(ht){
    ht<-RelabelStrokeGroup(UpgradeHux(ht))
    for(.j in seq_len(ncol(ht))){
      .v<-ht[[.j]]
      if(!is.character(.v)) next
      .n<-.v
      if(.j==1){
        .k<-!is.na(.n)&.n %in% names(TABLE1.ROW.LABELS)
        .n[.k]<-unname(TABLE1.ROW.LABELS[.n[.k]])
        .blk<-""
        for(.i in seq_along(.n)){
          if(is.na(.n[.i])) next
          if(.n[.i] %in% TABLE1.BLOCKS){.blk<-.n[.i]; next}
          if(.n[.i]=="Other"&&.blk %in% names(TABLE1.OTHER.LABELS)){
            .n[.i]<-TABLE1.OTHER.LABELS[[.blk]]}}
        stopifnot(sum(.n %in% TABLE1.OTHER.LABELS)==length(TABLE1.OTHER.LABELS),
                  sum(.n=="Other",na.rm=TRUE)==1)}
      .n<-sub("^SMD$","ASMD",.n)
      .n<-sub("^before IPW$","Before IPW",.n)
      .n<-sub("^after IPW$","After IPW",.n)
      .n<-sub("^N =  +","N = ",.n)
      .n<-sub("^\\(([0-9,]+) institutes\\)$","(\\1 hospitals)",.n)
      # K4 (TIS-MS-PROOF1-20261209-B): one name for each dataset.
      .n<-sub("^JTDB (2004)\u2013(2019)$","JTDB2004 dataset (\\1\u2013\\2)",.n)
      .n<-sub("^JTDB (2019)\u2013(2024)$","JTDB2019 dataset (\\1\u2013\\2)",.n)
      if(!identical(.n,.v)) ht[[.j]]<-.n}
    stopifnot(!any(as.matrix(as.data.frame(ht))[,1] %in% names(TABLE1.ROW.LABELS)))
    ht}
MakeTable1<-
  function(){
    if(!exists("Results")) LoadResults("results")
    .ht<-Table1Relabel(Results[[3]][[1]])
    huxtable::width(.ht)<-1
    .ht}
# After weighting: drop the two "before IPW" columns, then re-span the header.
MakeTable1Weighted<-
  function(){
    if(!exists("Results")) LoadResults("results")
    .ht<-Table1Relabel(Results[[3]][[2]])
    .m<-as.matrix(as.data.frame(.ht))
    .drop<-which(.m[3,]=="Before IPW")
    stopifnot(length(.drop)==2)
    .ht<-.ht[,-.drop]
    .m<-as.matrix(as.data.frame(.ht))
    huxtable::colspan(.ht)[1:3,]<-1
    huxtable::rowspan(.ht)[1:3,]<-1
    .era<-which(.m[2,] %in% STROKE.GROUP.LABEL)     # first column of each dataset
    stopifnot(length(.era)==2)
    for(.c in .era) huxtable::colspan(.ht)[1,.c]<-3
    huxtable::rowspan(.ht)[1,1]<-3
    stopifnot(all(.m[3,.era+2]=="After IPW"))
    huxtable::width(.ht)<-1
    .ht}

# F11 check: the characteristics whose ASMD after IPW exceeds `threshold`, as
# (row label, block heading, dataset, value), read from Table 1. Block
# headings are the comorbidity groups and the other variable blocks.
TABLE1.BLOCKS<-
  c("Sex","Preinjury comorbidities","Cardiovascular diseases",
    "Neuropsychological diseases","Respiratory diseases",
    "Digestive system diseases","Endocrine system diseases","Renal diseases",
    "Neoplasms","Other conditions","Year of injury",
    "Treating hospital")
Table1ASMDAbove<-
  function(threshold=0.1){
    .m<-as.matrix(as.data.frame(MakeTable1()))
    .after<-which(.m[3,]=="After IPW")
    stopifnot(length(.after)==2)
    .lab<-.m[,1]
    .block<-Reduce(function(a,b) if(b %in% TABLE1.BLOCKS) b else a,
                   .lab,accumulate=TRUE)
    .out<-do.call(rbind,lapply(seq_along(.after),function(.k){
      .x<-suppressWarnings(as.numeric(.m[-(1:3),.after[.k]]))
      .i<-which(.x>threshold)+3
      data.frame(label=.lab[.i],block=.block[.i],
                 dataset=c("JTDB2004","JTDB2019")[.k],asmd=.m[.i,.after[.k]])}))
    .out}

###############################################################################
# Exploratory supplement tables (E1-E4)
###############################################################################
# Defined in their own file; sourcing defines functions only, and the E files
# are loaded (and checked) the first time a table or helper uses them.
source("TablesExploratory.R")
# Word (docx) appearance of every table: ShowTable(), DocxTable(), DocxNote().
source("TablesDocx.R")
