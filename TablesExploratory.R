# TablesExploratory.R (TraumaInStroke)
# EDIT-TOKEN: TIS-REPORTING-PIPELINE-20261124-R1
# EDIT-TOKEN: TIS-MS-REVISE3-20261205-A (five site categories, digits and signs,
#             short footnotes)
#
# Formatting layer for the exploratory supplement tables E1-E4. Sourced by
# TablesResults.R (which supplies EraLabel, DisplayLabel, NEstring,
# ResultTablesMeta and the huxtable style); defines functions only. It
# computes nothing and decides nothing about the estimates: every number is
# read from the files named in ResultsConfig.R.
#
# SOURCES (ResultsConfig.R keys)
#   E1..E4     bootpost E<k>_tables: BootExtResultTable() rows (BootExtPost.R)
#              -- m30 point estimate `pe` on the reporting scale (ratios
#              exponentiated), bootstrap percentile interval b.lo/b.hi, B,
#              B.ok, status (D2 rule).
#   pe.E2      outcomes (labels), basis knots
#   pe.E3      cells/NE (fitted and unfitted cutpoints), min.events
#   pe.E4      descriptive (sIPW-weighted proportions per era and group)
#
# KEYS IN THE E TABLES (BootExtPointEstimates)
#   E1  variable "<Sex>:<pillar>:<var>", stratum = Sex; scales RD MD RR cOR
#   E2  variable "<outcome>:<measure>:<age>", measure RD or logRR (the RR,
#       already exponentiated); "coef" rows are model coefficients (no pe)
#   E3  variable "MaxAIS<region>>=<cut>"; scale RD
#   E4  variable = site; scales RD RR
#
# NOT ESTIMABLE: a cell is reported only if status == "ok" (and d2.pass where
# the column exists) with a finite estimate and interval; otherwise "NE",
# exactly as the main tables. An E3 cutpoint that was never fitted (fewer
# than min.events stroke events) is "not fitted (<20 stroke events)".

EXPL.VARIANTS<-c("E1","E2","E3","E4")
EXPL.RATIO.SCALES<-c("RR","cOR","logRR")
# E4 sites in the order of the Methods text, with display labels: the ONE
# site classification of the manuscript (TIS-MS-REVISE3-20261205-A, F3/F4),
# identical to Figure 3 (MakeFigure3.R takes its labels from here). The E4
# file also holds the finer femur sub-sites of the original analysis
# (proximal_femur, other_femur, femur_NFS); they are not reported.
E4SiteLabel<-
  c(femur_any  ="Femur (any site)",
    pelvis_acet="Pelvis and acetabulum",
    lower_leg  ="Lower leg (tibia and fibula)",
    other      ="Other lower-extremity injuries",
    unknown    ="Unknown site")
# E2 outcome labels for the tables, as the main tables and Figure S4 name
# them (the labels stored in the E2 file are analysis labels).
E2OutcomeLabel<-
  c(SI_Fall             ="Ground-level fall",
    HeadAIS3            ="Head injury, AIS \u22653",
    LowerExtAIS3        ="Lower-extremity injury, AIS \u22653",
    femur_any           ="Femur injury",
    OP_AnyCranialSurgery="Cranial surgery",
    HospitalMortality   ="In-hospital mortality")
E2Ages<-seq(50,85,by=5)

###############################################################################
# Cell lookup (shared with InlineHelpers.R)
###############################################################################
# Map a user-facing scale to the scale stored in the E table.
ExplScaleKey<-
  function(variant,scale){
    if(variant=="E2"&&identical(scale,"RR")) "logRR" else scale}

# Is an E3 cutpoint unfitted (fewer than min.events stroke events) in `era`?
# Pooled is unfitted if either dataset is.
ExplE3Unfitted<-
  function(variable,era="pooled"){
    .m<-regmatches(variable,regexec("^MaxAIS([0-9])>=([0-9])$",variable))[[1]]
    if(length(.m)!=3){stop("E3 variable must look like \"MaxAIS1>=3\": ",variable)}
    .c<-ExplPE("E3")$cells
    .c<-.c[.c$region==as.integer(.m[2])&.c$cut==as.integer(.m[3]),,drop=FALSE]
    if(nrow(.c)==0){stop("E3: no such region/cutpoint in the cells table: ",variable)}
    .eras<-if(identical(as.character(era),"pooled")) c(1,2) else as.integer(era)
    any(!.c$fit[.c$era %in% .eras])}

# One row of an E table, or NULL for an unfitted E3 cutpoint. Stops on a key
# that does not exist (a typo must not print as "NE").
#   E1: variable = outcome/variable name, stratum = "Female"/"Male"
#   E2: variable = outcome, scale "RD"/"RR", age
#   E3: variable = "MaxAIS<r>>=<c>", scale "RD"
#   E4: variable = site, scale "RD"/"RR"
ExplCell<-
  function(variant,variable,scale,era="pooled",stratum=NA,age=NA){
    variant<-match.arg(variant,EXPL.VARIANTS)
    era<-as.character(era)
    if(!era %in% c("1","2","pooled")){stop("era must be \"1\", \"2\" or \"pooled\"")}
    .t<-ExplTable(variant)
    .s<-ExplScaleKey(variant,scale)
    .key<-switch(variant,
      E1={
        if(is.na(stratum)){stop("E1 needs stratum = \"Female\" or \"Male\"")}
        .v<-unique(.t$variable[.t$stratum %in% stratum&
                                 sub("^[^:]+:[^:]+:","",.t$variable)==variable])
        if(length(.v)!=1){stop("E1: no unique cell for ",stratum," / ",variable)}
        .v},
      E2={
        if(is.na(age)){stop("E2 needs age (e.g. age = 60)")}
        sprintf("%s:%s:%g",variable,.s,age)},
      variable)
    .r<-.t[.t$era==era&.t$variable==.key&.t$scale==.s,,drop=FALSE]
    if(nrow(.r)==0){
      if(variant=="E3"&&ExplE3Unfitted(variable,era)){return(NULL)}
      stop(variant,": no cell for variable \"",.key,"\", scale ",.s,", era ",era)}
    if(nrow(.r)>1){stop(variant,": more than one cell for ",.key," / ",.s," / ",era)}
    .r}

ExplEstimable<-
  function(.r){
    !is.null(.r)&&nrow(.r)==1&&identical(.r$status[1],"ok")&&
      (is.null(.r$d2.pass)||isTRUE(.r$d2.pass[1]))&&
      all(is.finite(c(.r$pe[1],.r$b.lo[1],.r$b.hi[1])))}

# Table cell: "est [lo, hi]" with the main-table conventions -- RD in
# percentage points (x100, 1 decimal) and MD on their own scale at the digits
# of DIGITS.CONT, both signed; ratios with 2 decimals; NE for not estimable;
# "" for a cell that does not apply.
ExplUnfittedString<-function(){
  sprintf("not fitted (<%d stroke events)",as.integer(ExplPE("E3")$min.events))}
ExplCellText<-
  function(.r,.blank=FALSE){
    if(isTRUE(.blank)){return("")}
    if(is.null(.r)){return(ExplUnfittedString())}
    if(!ExplEstimable(.r)){return(NEstring)}
    if(.r$scale %in% EXPL.RATIO.SCALES){
      return(Cell.b(.r$pe,.r$b.lo,.r$b.hi,xdigits=DIGITS.RATIO,yzdigits=DIGITS.RATIO))}
    if(.r$scale=="RD"){
      return(CellDiff(100*.r$pe,100*.r$b.lo,100*.r$b.hi,DIGITS.RD))}
    CellDiff(.r$pe,.r$b.lo,.r$b.hi,DigitsCont(.r$variable))}

###############################################################################
# Shared huxtable style (the MakeResultTable conventions)
###############################################################################
# hdr1/hdr2: header rows; .m body matrix; .is.head logical per body row;
# .spans: list of c(col, span) for header row 1.
.ExplHux<-
  function(.hdr1,.hdr2,.m,.is.head,.spans=list(),.notes=character(0)){
    .ncol<-length(.hdr2)
    .ht<-huxtable::as_hux(rbind(.hdr1,.hdr2,.m),add_colnames=FALSE)
    huxtable::number_format(.ht)<-NA
    huxtable::align(.ht)[,1]<-"left"
    huxtable::align(.ht)[,2:.ncol]<-"right"
    huxtable::align(.ht)[1:2,]<-"center"
    huxtable::align(.ht)[1:2,1]<-"left"
    huxtable::bold(.ht)[1:2,]<-TRUE
    huxtable::top_border(.ht)[1,]<-1
    huxtable::bottom_border(.ht)[2,]<-1
    huxtable::bottom_border(.ht)[nrow(.ht),]<-1
    for(.s in .spans){huxtable::colspan(.ht)[1,.s[1]]<-.s[2]}
    if(any(.is.head)){huxtable::italic(.ht)[which(.is.head)+2,1]<-TRUE}
    huxtable::valign(.ht)<-"bottom"
    huxtable::width(.ht)<-1
    for(.s in .notes){.ht<-huxtable::add_footnote(.ht,.s,border=0)}
    attr(.ht,"footnotes")<-.notes
    attr(.ht,"body")<-list(header1=.hdr1,header2=.hdr2,cells=.m,is.heading=.is.head)
    .ht}

# Footnotes common to all exploratory tables (TIS-MS-REVISE3-20261205-A,
# F13/F16/F19-R7): what is shown, the exploratory flag and the abbreviations;
# the methods are in the Supplemental Methods (section 12). B and the
# not-estimable threshold are read from the files.
ExplNotes<-
  function(variant,.m,pooled=TRUE,abbrev=c("RD","RR"),msm=FALSE){
    .t<-ExplTable(variant)
    .B<-unique(.t$B)
    if(length(.B)!=1){stop(variant,": B differs between cells")}
    .thr<-100*ResultTablesMeta$success.threshold
    .has.ne<-any(.m==NEstring,na.rm=TRUE)
    # RD, MD, RR and cOR are no longer abbreviated in the column names: they
    # stay in `abbrev` only to choose the sentences below.
    .ab<-c(AIS="AIS, Abbreviated Injury Scale",
           NE=sprintf("NE, not estimable (fewer than %.0f%% of bootstrap replicates converged)",.thr))
    .use<-intersect(names(.ab),c(abbrev,if(.has.ne) "NE"))
    c("Exploratory analysis, not planned before the data were analyzed.",
      if(msm){
        paste("Estimates are from the marginal structural model, with 95%",
              "confidence intervals from the facility-cluster bootstrap in",
              "brackets.")
      }else if(variant=="E1"){
        # Table S11 has no column headed "Adjusted": every column is one.
        paste("Estimates are doubly robust estimates, with 95% confidence",
              "intervals from the facility-cluster bootstrap in brackets.")
      }else{
        paste("Adjusted columns show doubly robust estimates, with 95%",
              "confidence intervals from the facility-cluster bootstrap in",
              "brackets.")},
      if(!msm&&any(c("RR","cOR") %in% abbrev)){
        "Ratio estimates are conditional on the covariates and the treating hospital."
      }else{NULL},
      if(all(c("RD","MD") %in% abbrev)){NOTE.DIFF}else if("RD" %in% abbrev){NOTE.RD}else{NULL},
      AbbrevLine(unname(.ab[.use])))}

###############################################################################
# E1 - outcome pillar by sex
###############################################################################
# Row panels: JTDB2004, JTDB2019, pooled. Columns: Female RD/MD, RR; Male
# RD/MD, RR. Variables and their order from the saved outcome layout.
MakeExplE1Table<-
  function(pillar="outcome",eras=c("1","2","pooled")){
    .lay<-ResultTablesMeta$pillar.layout[[pillar]]
    if(is.null(.lay)){stop("no saved layout for pillar: ",pillar)}
    .lay<-.lay[!.lay$is.heading,,drop=FALSE]
    .t<-ExplTable("E1")
    .body<-list()
    for(.e in eras){
      .body[[length(.body)+1]]<-c(EraLabel[[.e]],"","","","",heading="1")
      for(.i in seq_len(nrow(.lay))){
        .v<-.lay$variable[.i]
        .cells<-unlist(lapply(c("Female","Male"),function(.sx){
          .cont<-any(.t$scale=="MD"&.t$stratum==.sx&
                       sub("^[^:]+:[^:]+:","",.t$variable)==.v)
          c(ExplCellText(ExplCell("E1",.v,if(.cont)"MD" else "RD",era=.e,stratum=.sx)),
            if(.cont) "" else ExplCellText(ExplCell("E1",.v,"RR",era=.e,stratum=.sx)))}))
        .body[[length(.body)+1]]<-
          c(paste0("  ",DisplayLabel(.lay$label[.i])),.cells,heading="0")}}
    .m<-do.call(rbind,lapply(.body,function(.r) unname(.r[1:5])))
    .is.head<-vapply(.body,function(.r) unname(.r[[6]])=="1",TRUE)
    .has.md<-any(ExplTable("E1")$scale=="MD"&grepl(paste0(":",pillar,":"),.t$variable))
    .notes<-
      ExplNotes("E1",.m,pooled="pooled" %in% eras,
                abbrev=if(.has.md) c("RD","MD","RR") else c("RD","RR"))
    .ht<-.ExplHux(c("","Women","","Men",""),
                  c("Variables",if(.has.md) HEAD.DIFF else HEAD.RD,HEAD.RR,
                    if(.has.md) HEAD.DIFF else HEAD.RD,HEAD.RR),
                  .m,.is.head,.spans=list(c(2,2),c(4,2)),.notes=.notes)
    .ht}

###############################################################################
# E2 - six outcomes by age (marginal structural model)
###############################################################################
# eras = "pooled" for the main E2 table, c("1","2") for the era-specific one.
# Rows: an outcome heading, then ages 50, 55, ..., 85. Columns per era: RD,
# RR. No P values are shown (decision 2026-11-24: none in any table or text);
# the D1 interaction tests stay in the result file, unused here.
MakeExplE2Table<-
  function(eras="pooled",ages=E2Ages){
    .pe<-ExplPE("E2")
    .out<-.pe$outcomes
    .nc<-1L+2L*length(eras)
    .body<-list()
    for(.i in seq_len(nrow(.out))){
      .o<-.out$outcome[.i]
      if(!.o %in% names(E2OutcomeLabel)){stop("E2: no display label for ",.o)}
      .body[[length(.body)+1]]<-c(E2OutcomeLabel[[.o]],rep("",.nc-1L),heading="1")
      for(.a in ages){
        .row<-sprintf("  Age %g years",.a)
        for(.e in eras){
          .row<-c(.row,
                  ExplCellText(ExplCell("E2",.o,"RD",era=.e,age=.a)),
                  ExplCellText(ExplCell("E2",.o,"RR",era=.e,age=.a)))}
        .body[[length(.body)+1]]<-c(.row,heading="0")}}
    .m<-do.call(rbind,lapply(.body,function(.r) unname(.r[seq_len(.nc)])))
    .is.head<-vapply(.body,function(.r) unname(.r[[.nc+1L]])=="1",TRUE)
    .notes<-ExplNotes("E2",.m,pooled="pooled" %in% eras,abbrev=c("AIS","RD","RR"),msm=TRUE)
    .hdr1<-c("Outcome"); .hdr2<-c("")
    .spans<-list()
    for(.j in seq_along(eras)){
      .hdr1<-c(.hdr1,EraLabel[[eras[.j]]],"")
      .hdr2<-c(.hdr2,HEAD.RD,HEAD.RR)
      .spans[[.j]]<-c(2L*.j,2L)}
    .ht<-.ExplHux(.hdr1,.hdr2,.m,.is.head,.spans=.spans,.notes=.notes)
    .ht}

###############################################################################
# E3 - MaxAIS(region) >= cutpoint, risk difference
###############################################################################
# Rows: region heading, then AIS >= 1..5. Columns: JTDB2004, JTDB2019,
# pooled RD. Unfitted cells are labelled, not left blank.
MakeExplE3Table<-
  function(eras=c("1","2","pooled"),cuts=1:5){
    .lay<-ResultTablesMeta$pillar.layout$ais
    .lay<-.lay[!.lay$is.heading,,drop=FALSE]
    .body<-list()
    for(.i in seq_len(nrow(.lay))){
      .reg<-as.integer(sub("^MaxAIS","",.lay$variable[.i]))
      .body[[length(.body)+1]]<-
        c(RegionLabel(DisplayLabel(.lay$label[.i])),rep("",length(eras)),heading="1")
      for(.c in cuts){
        .v<-sprintf("MaxAIS%d>=%d",.reg,.c)
        .body[[length(.body)+1]]<-
          c(sprintf("  AIS %d or more",.c),
            vapply(eras,function(.e) ExplCellText(ExplCell("E3",.v,"RD",era=.e)),""),
            heading="0")}}
    .nc<-1L+length(eras)
    .m<-do.call(rbind,lapply(.body,function(.r) unname(.r[seq_len(.nc)])))
    .is.head<-vapply(.body,function(.r) unname(.r[[.nc+1L]])=="1",TRUE)
    .notes<-c(
      sprintf(paste("Cells marked \"%s\" had fewer than %d events in patients",
                    "with a history of stroke in a dataset before imputation."),
              ExplUnfittedString(),as.integer(ExplPE("E3")$min.events)),
      ExplNotes("E3",.m,pooled="pooled" %in% eras,abbrev=c("AIS","RD")))
    .ht<-.ExplHux(c("Body region",rep("Adjusted risk difference",length(eras))),
                  c("",unname(EraLabel[eras])),
                  .m,.is.head,.spans=list(c(2L,length(eras))),.notes=.notes)
    .ht}

###############################################################################
# E4 - lower-extremity injury sites
###############################################################################
# Row panels per era. Columns: weighted proportion (stroke, control), RD, RR.
# The weighted proportions are dataset-specific (ExplE4$descriptive holds no
# pooled proportion), so the pooled panel leaves them blank.
E4Prop<-
  function(site,group=c("stroke","control"),era="1",weighted=TRUE){
    group<-match.arg(group)
    era<-as.character(era)
    if(era=="pooled"){
      stop("E4 proportions are dataset-specific; era must be \"1\" or \"2\"")}
    .d<-ExplPE("E4")$descriptive
    .r<-.d[.d$era==as.integer(era)&.d$cat==site&
             .d$CM_Stroke==if(group=="stroke")"Yes" else "No",,drop=FALSE]
    if(nrow(.r)!=1){stop("E4: no descriptive row for ",site," / ",group," / era ",era)}
    .r}

MakeExplE4Table<-
  function(eras=c("1","2","pooled"),sites=names(E4SiteLabel)){
    .body<-list()
    for(.e in eras){
      .body[[length(.body)+1]]<-c(EraLabel[[.e]],"","","","",heading="1")
      for(.s in sites){
        .pp<-if(.e=="pooled") c("","") else
          vapply(c("stroke","control"),function(.g)
            foround(100*E4Prop(.s,.g,.e)$prop.weighted,1),"")
        .body[[length(.body)+1]]<-
          c(paste0("  ",E4SiteLabel[[.s]]),.pp,
            ExplCellText(ExplCell("E4",.s,"RD",era=.e)),
            ExplCellText(ExplCell("E4",.s,"RR",era=.e)),heading="0")}}
    .m<-do.call(rbind,lapply(.body,function(.r) unname(.r[1:5])))
    .is.head<-vapply(.body,function(.r) unname(.r[[6]])=="1",TRUE)
    .notes<-c(
      paste("Weighted proportions are percentages after inverse probability",
            "weighting, averaged across the multiply-imputed datasets; they are",
            "shown for each dataset only."),
      paste("A patient could have injuries at more than one site. Patients",
            "without a registered AIS code are shown as a separate category of",
            "unknown site."),
      ExplNotes("E4",.m,pooled="pooled" %in% eras,abbrev=c("AIS","RD","RR")))
    .ht<-.ExplHux(c("","Weighted proportion, %","","Adjusted",""),
                  c("Injury site","History of stroke","Control",HEAD.RD,HEAD.RR),
                  .m,.is.head,.spans=list(c(2,2),c(4,2)),.notes=.notes)
    .ht}
