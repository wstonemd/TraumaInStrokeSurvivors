# InlineHelpers.R (TraumaInStroke)
# EDIT-TOKEN: TIS-REPORTING-PIPELINE-20261124-R1
# EDIT-TOKEN: TIS-MS-REVISE3-20261205-A (digits map and signs, F15; expl.msm.agecover, F2)
#
# Helpers for inline `r ...` numbers in the qmd prose. Every value is read
# from the files named in ResultsConfig.R; nothing is typed by hand.
# Reference with examples: docs/inline_helpers.md.
#
# Needs (sourced by the qmd setup chunk, in this order):
#   ResultsConfig.R, LoadResults(c("results","main","trunc")), TablesResults.R
# and defines RT / RD / ST below from the loaded objects.
#
# FORMATTING RULES (the tables use the SAME rules, TablesResults.R):
#   - ratio scales (RR, cOR; E2 RR) : 2 decimals, no sign
#   - binary differences (RD)       : x100, percentage points, 1 decimal
#   - continuous differences (MD)   : own units, digits from DIGITS.CONT
#                                     (TablesResults.R, F15)
#   - differences are signed: "+" when positive, the Unicode minus sign
#     (U+2212) when negative, no sign when the value rounds to 0
#   - CI as "<lo> to <hi>"
#   - not estimable (D2)            : "NE" (estimate and CI alike)

if(!exists("LoadResults")) source("ResultsConfig.R")
if(!exists("MakeResultTable")) source("TablesResults.R")
LoadResults(c("results","main","trunc"))

# Tables for res.*: main (RT), descriptives (RD), truncation (ST).
RT<-ResultTables
RD<-ResultDescriptives
ST<-SensTrunc

###############################################################################
# Counts (participant paragraph)
###############################################################################
frd0<-
  function(n){
    format(round(n,digits=0),big.mark=",")}
frdp<-
  function(n){
    paste0("(",format(round(n*100,digits=1),nsmall=1),"%)")}

###############################################################################
# Main analysis and truncation: res.*
###############################################################################
# Ratios use the exponentiated columns with 2 decimals; binary differences are
# in percentage points; continuous differences stay on their own scale.
# tab = RT (main, default) or ST (weight truncation); era "pooled", "1", "2";
# k = rung (1 unadjusted, 2 adjusted difference / AIS cOR, 3 adjusted RR).
res.row<-
  function(tab,v,k,era){
    .r<-tab[tab$era==era&tab$variable==v&tab$rung==k,]
    stopifnot(nrow(.r)==1)
    .r}
res.num<-
  function(x,r){
    .ratio<-r$scale=="log-ratio"
    if(.ratio){return(sub("-","\u2212",foround(x,DIGITS.RATIO),fixed=TRUE))}
    if(r$vartype=="binary"){SignedNum(x*100,DIGITS.RD)}else{
      SignedNum(x,DigitsCont(r$variable))}}
# NE where the D2 rule declared the cell not estimable (as in the tables).
res.ne<-
  function(r){!isTRUE(r$estimable)}
res.est<-
  function(v,k,era="pooled",tab=RT){
    .r<-res.row(tab,v,k,era)
    if(res.ne(.r)){return(NEstring)}
    res.num(if(.r$scale=="log-ratio"){.r$est.exp}else{.r$estimate},.r)}
res.ci<-
  function(v,k,era="pooled",tab=RT){
    .r<-res.row(tab,v,k,era)
    if(res.ne(.r)){return(NEstring)}
    .ratio<-.r$scale=="log-ratio"
    paste(res.num(if(.ratio){.r$b.lo.exp}else{.r$b.lo},.r),"to",
          res.num(if(.ratio){.r$b.hi.exp}else{.r$b.hi},.r))}
res.pct<-
  function(v,arm){
    .r<-RD[RD$era=="pooled"&RD$variable==v,]
    stopifnot(nrow(.r)==1)
    sub(".*\\((.*)\\)$","\\1",.r[[paste0("stat.",arm)]])}
# Unadjusted mean of a continuous variable, both datasets combined, as printed
# in Tables 3 and 4 ("mean (SD)": the part before the bracket). arm "stroke"
# or "control". (TIS-MS-POLISH-20261215-A)
res.mean<-
  function(v,arm){
    .r<-RD[RD$era=="pooled"&RD$variable==v,]
    stopifnot(nrow(.r)==1, .r$vartype=="continuous")
    trimws(sub(" *\\(.*$","",.r[[paste0("stat.",arm)]]))}

###############################################################################
# Exploratory analyses: expl.*
###############################################################################
# variant "E1" (sex), "E2" (age), "E3" (cutpoint), "E4" (site).
#   E1: variable = variable name (e.g. "HospitalMortality"), scale RD/MD/RR/
#       cOR, stratum = "Female" or "Male"
#   E2: variable = outcome ("SI_Fall", "HeadAIS3", "LowerExtAIS3",
#       "femur_any", "OP_AnyCranialSurgery", "HospitalMortality"),
#       scale RD/RR, age (40, 45, ..., 95)
#   E3: variable = "MaxAIS<region>>=<cut>" (e.g. "MaxAIS8>=3"), scale "RD"
#   E4: variable = site, one of the five categories of Figure 3 and Table
#       S15 ("femur_any", "pelvis_acet", "lower_leg", "other", "unknown"),
#       scale RD/RR. (The E4 file also holds the finer femur sub-sites of the
#       original analysis; they are not reported anywhere.)
# era "pooled" (default), "1" or "2". Not estimable -> "NE"; an unfitted E3
# cutpoint -> "NE" as well (the table prints "not fitted"). A key that does
# not exist stops (a typo never prints as NE).
expl.num<-
  function(x,scale,variable=NA){
    if(scale %in% EXPL.RATIO.SCALES){
      return(sub("-","\u2212",foround(x,DIGITS.RATIO),fixed=TRUE))}
    if(scale=="RD"){SignedNum(x*100,DIGITS.RD)}else{
      SignedNum(x,DigitsCont(variable))}}
expl.est<-
  function(variant,variable,scale,era="pooled",stratum=NA,age=NA){
    .r<-ExplCell(variant,variable,scale,era=era,stratum=stratum,age=age)
    if(!ExplEstimable(.r)){return(NEstring)}
    expl.num(.r$pe,.r$scale,.r$variable)}
expl.ci<-
  function(variant,variable,scale,era="pooled",stratum=NA,age=NA){
    .r<-ExplCell(variant,variable,scale,era=era,stratum=stratum,age=age)
    if(!ExplEstimable(.r)){return(NEstring)}
    paste(expl.num(.r$b.lo,.r$scale,.r$variable),"to",
          expl.num(.r$b.hi,.r$scale,.r$variable))}

# F2: percentage of patients with a history of stroke aged 50-85 years (the
# age range shown for the marginal structural model), before imputation,
# observed age 16 years or older. era "pooled" (both datasets), "1" or "2".
# From the `descnum` file (BuildDescDigits.R). 0 decimals, no "%" sign.
expl.msm.agecover<-
  function(era="pooled"){
    .a<-get("AgeCover",envir=LoadResultFile("descnum"))
    .m<-get("DescDigitsMeta",envir=LoadResultFile("descnum"))
    stopifnot(identical(as.numeric(.m$age.range),as.numeric(range(E2Ages))))
    .r<-.a[.a$era==as.character(era),]
    stopifnot(nrow(.r)==1)
    foround(.r$pct,0)}

# E4 descriptives, dataset-specific (era "1" or "2"; no pooled proportion
# exists). group "stroke" or "control".
#   expl.pct(): weighted (sIPW) percentage by default, 1 decimal, no "%" sign
#               (as res.pct); weighted = FALSE gives the unweighted one.
#   expl.n()  : patients with an injury at the site, UNWEIGHTED, averaged over
#               the imputations and rounded (weighted counts are not stored).
expl.pct<-
  function(site,group,era,weighted=TRUE){
    .r<-E4Prop(site,group,era)
    foround(100*if(weighted){.r$prop.weighted}else{.r$prop.unweighted},1)}
expl.n<-
  function(site,group,era){
    frd0(E4Prop(site,group,era)$n.unweighted)}

###############################################################################
# Counts of the proofreading edits of 2026-12-09: proof.*
###############################################################################
# TIS-MS-PROOF1-20261209-B, item J0. All from the `proofnum` file
# (BuildProofCounts.R; counts only). Percentages: 1 decimal, no "%" sign.
ProofObj<-function(name) get(name,envir=LoadResultFile("proofnum"))
ProofRow<-
  function(name,...){
    .d<-ProofObj(name); .k<-list(...)
    for(.n in names(.k)) .d<-.d[as.character(.d[[.n]])==as.character(.k[[.n]]),,drop=FALSE]
    stopifnot(nrow(.d)==1)
    .d}
# J0-a: % with the antithrombotic item recorded (anticoagulant use in the
# JTDB2004 dataset, era "1"; antithrombotic medication in the JTDB2019
# dataset, era "2"), before imputation, observed age 16 years or older.
# group "stroke" or "control".
proof.antithromb<-
  function(group,era="2"){
    foround(ProofRow("AntithrombByExposure",era=era,group=group)$pct,1)}
# J0-b: among patients with a femur injury, % with a proximal femur injury.
# group "all", "stroke" or "control"; era "pooled", "1" or "2" (a group is
# given per dataset or pooled; "all" per dataset or pooled).
proof.femurprox<-
  function(group="all",era="pooled"){
    foround(ProofRow("FemurProximal",era=era,group=group)$pct,1)}
# J0-c: % of all registered records with a maximum AIS score of 3 or higher
# in at least one body region. era "pooled", "1" or "2".
proof.ais3<-
  function(era="pooled"){
    foround(ProofRow("AIS3Registered",era=era)$pct,1)}
# M1 (TIS-MS-PROOF2-20261209-A): among registered records with a recorded
# ISS, % with an ISS of 9 or higher. era "pooled", "1" or "2".
proof.iss9<-
  function(era="pooled"){
    foround(ProofRow("ISS9Registered",era=era)$pct,1)}
# J0-d: hospitals contributing at least one patient to the study population
# (after the age criterion). era "1" or "2".
proof.nhosp<-
  function(era){
    frd0(ProofRow("StudyHospitals",era=era)$n.all)}
# J0-e: comorbidity covariates in the propensity score and outcome models.
proof.ncov<-
  function(era){
    as.character(ProofRow("CovariateCounts",era=era)$n.comorbidity)}

###############################################################################
# Whole study population (abstract): demo.*
###############################################################################
# TIS-MS-POLISH-20261215-A. Mean age (years, 0 decimals) and percentage of
# women (1 decimal, no "%" sign) in the whole study population, averaged
# across the imputed datasets. era "pooled" (both datasets together, the
# default), "1" or "2". From the `abstractnum` file (BuildAbstractCounts.R;
# counts and means only).
DemoRow<-
  function(era){
    .d<-get("StudyDemographics",envir=LoadResultFile("abstractnum"))
    .r<-.d[as.character(.d$era)==as.character(era),]
    stopifnot(nrow(.r)==1)
    .r}
demo.meanage<-function(era="pooled") foround(DemoRow(era)$mean.age,0)
demo.pctwomen<-function(era="pooled") foround(DemoRow(era)$pct.female,1)

# No P-value helper: no P values are reported in any table or text
# (decision 2026-11-24). expl.p() was removed.

###############################################################################
# Pipeline facts for the Methods/legends
###############################################################################
# Number of imputations and bootstrap replicates, read from the result files.
res.nimpute<-function() as.character(NImpute())
res.B<-function() format(ResultTablesMeta$B,big.mark=",")
res.threshold<-function() sprintf("%.0f",100*ResultTablesMeta$success.threshold)
