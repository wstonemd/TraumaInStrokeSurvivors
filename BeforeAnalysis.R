# Pre-execution codes before running Analysis.R

DriveLetter <-
  function(){
    sysname <- Sys.info()["sysname"]
    idx <- match(sysname, c("Windows", "Darwin", "Linux"))
    if (is.na(idx)) {
      stop("Unsupported OS: ", sysname,
           " (expected Windows, Darwin, or Linux)")
    }
    c("E:/", "~/", "/home/wstonemd/")[idx]
  }
datasource2004.loc<-
  function(){
    return(
      paste0(
        DriveLetter(),
        "Dropbox/Datahouse/JTDB/2021/"
      ))}
datasource2019.loc<-
  function(){
    return(
      paste0(
        DriveLetter(),
        "Dropbox/Datahouse/JTDB/2024/"
      ))}
datasource2025.loc<-
  function(){
    return(
      paste0(
        DriveLetter(),
        "Dropbox/Datahouse/JTDB/2025/"
      ))}
data.loc<-
  function(){
    return(
      paste0(
        DriveLetter(),
        "Dropbox/Datahouse/TraumaInStroke/"))}

# Active `Results` object written by Analysis.R. The date is the dataset-prep
# BUILD date, not the run date, and this is the ONLY place to change it after a
# new Analysis.R run.
results.file<-
  function(){
    return(
      paste0(
        data.loc(),
        "Results20260924.RData"))}

# ---- Run logging ----------------------------------------------------
# Log files live in logs/ under data.loc() (Dropbox), NOT in the git
# working tree; the repo .gitignore also lists /logs/ as belt-and-braces
# should a local logs/ ever appear. Design constraints (THREAD-SWEEP-5f83):
#   - Per-worker files, not one shared file: up to 20 workers append
#     concurrently. LogLine is safe for concurrent callers writing to
#     DIFFERENT files; appends from several processes to the SAME file
#     are NOT serialized and may interleave.
#   - Heartbeat/progress files are written once per ITERATION, not per
#     variable, so Dropbox syncs a small file at a low rate instead of
#     thrashing on every model fit.
logs.loc<-
  function(){
    .loc<-paste0(data.loc(),"logs/")
    # Idempotent: dir.create() is a no-op when the directory exists.
    dir.create(.loc,showWarnings=FALSE,recursive=TRUE)
    return(.loc)}

# Append ONE timestamped line to `file`, flushed immediately.
# `...` parts are coerced to character and joined with single spaces.
# Open-append/close per call: close() flushes to disk, so a crashed run
# keeps every line written before the crash.
LogLine<-
  function(file,...){
    .con<-file(file,open="at")
    on.exit(close(.con))
    writeLines(
      paste(
        format(Sys.time(),"%Y-%m-%d %H:%M:%S"),
        paste(c(...),collapse=" ")),
      con=.con)
    invisible(NULL)}

# Function to build list with 2 levels
Build2LvList<-
  function(N.df,N.id,FUN1=NULL,FUN2,...){
    lapply(N.df,function(i){
      res1<-
        if (!is.null(FUN1)) FUN1(i, ...) else NULL
      lapply(N.id,function(j){
        if (!is.null(FUN1)) {
          FUN2(i, j, res1, ...)
        } else {
          FUN2(i, j, ...)
        }
      })
    })
  }

# Function to integrate nominal variables
IntegrateVars<-
  function(dataset,Strings){
    col_indices<-
      lapply(
        Strings,
        function(pattern){
          grep(pattern,names(dataset))})
    cols_to_check<-
      sort(unique(unlist(col_indices)))
    if(length(cols_to_check)==0){
      stop("No matched variables!")}
    logical_matrix<-
      dataset[,cols_to_check,drop=F]=="Yes"
    is_any_yes<-
      apply(logical_matrix,MARGIN=1,any)
    return(
      factor(is_any_yes,levels=c(F,T),labels=c("No","Yes")))}

# Physiologic trauma scores
TRIAGES<-
  function(Age,GCS,RR,SBP){
    return(
      c(0,1,2)[cut(Age,breaks=c(16,55,75,Inf),right=F,labels=F)]+
        c(6,5,4,3,2,1,0)[cut(GCS,breaks=c(3,4,5,8,12,14,15,Inf),right=F,labels=F)]+
        c(2,1,0,1)[cut(RR,breaks=c(0,4,12,28,Inf),right=F,labels=F)]+
        c(4,2,1,0,1)[cut(SBP,breaks=c(0,50,80,100,200,Inf),right=F,labels=F)])}
RTS<-
  function(GCS,RR,SBP){
    return(
      0.9368*c(0:4)[cut(GCS,breaks=c(3,4,6,9,13,Inf),right=F,labels=F)]+
        0.2908*c(0,1,2,4,3)[cut(RR,breaks=c(0,1,6,10,30,Inf),right=F,labels=F)]+
        0.7326*c(0:4)[cut(SBP,breaks=c(0,1,50,76,90,Inf),right=F,labels=F)])}

# Computation of propensity score using GLMM
fit_ps_glmm<-
  function(data,formula){
    # Required formula structure (see CLAUDE.md):
    #   - Random intercept: (1 | InstituteID) only
    #   - OnsetYear2ybin: included as a fixed-effect factor in the
    #     formula, not as a random intercept
    #   - Age modeled with natural splines: ns(Age, knots = quantile(Age,
    #     c(0.35, 0.65)), Boundary.knots = quantile(Age, c(0.05, 0.95)))
    # No runtime validation is performed; caller is responsible for
    # correct specification.
    model<-
      glmmTMB::glmmTMB(
        formula=formula,
        family=binomial(link="logit"),
        # option for fast estimation
        # nAGQ=0,control=glmerControl(optimizer = "nloptwrap"),
        data=data)
    .out<-
      data.frame(
        PS=predict(model,type="response"),
        CM_Stroke=data$CM_Stroke)
    # Convergence facts ride along as attributes so that callers which
    # refit the PS repeatedly (ClusterBootstrap.R) can record failures;
    # Analysis.R reads only $PS / $CM_Stroke and is unaffected.
    attr(.out,"convcode")<-model$fit$convergence
    attr(.out,"convmessage")<-
      if(is.null(model$fit$message)){""}else{as.character(model$fit$message)}
    attr(.out,"pdHess")<-isTRUE(model$sdr$pdHess)
    .out}

# Function to build Table for descriptive statistics
BuildDescTable<-
  function(
    data,exposure=NULL,varlist,weights,LabVars,type=NULL,
    statistic=
      list(
        all_continuous() ~ "{mean} ({sd})",
        all_categorical() ~ "{n} ({p})"),
    digits=
      list(
        all_continuous()~c(0,0),
        all_categorical()~c(0,1))
  ){
    # Indicate in strings
    vars_to_select<-c(exposure,varlist)
    svy_data<-
      data %>%
      select(all_of(vars_to_select)) %>%
      svydesign(~1,data =.,weights = data[[weights]])
    # Create list of arguments
    tbl<-
      svy_data %>%
      tbl_svysummary(
        by=exposure,
        label=stats::setNames(as.list(LabVars),varlist),
        statistic=statistic,
        digits=digits,
        type=type)
    return(tbl)
  }

# Format as scientific
foround<-
  function(x,digits=0){
    format(
      round(x,digits=digits),
      nsmall=digits)}

# Format as point and interval estimation
Cell.b<-
  function(est,lo,hi,xdigits=0,yzdigits=0){
    return(
      paste0(
        foround(est,digits=xdigits)," [",
        foround(lo,digits=yzdigits),", ",
        foround(hi,digits=yzdigits),"]"))}

# Rubin's rules pooling of a point estimate and SE across imputations.
# Strict by design: empty Q, empty SE, or a length mismatch -> stop().
# Empty strata must be handled by the caller, never absorbed as (0,0).
RubinR<-
  function(Q,SE){
    if(length(Q)==1&length(SE)==1){
      Q=c(Q,Q)
      SE=c(SE,SE)}
    if(length(Q)==0|length(SE)==0|length(Q)!=length(SE)){
      stop("Cannot integrate")}
    Qm<-mean(Q)
    m<-length(Q)
    V<-SE^2
    Vm<-mean(V)
    B<-sum((Q-Qm)^2)/(m-1)
    Vt<-Vm+(1+1/m)*B
    SEm<-sqrt(Vt)
    return(c(Qm,SEm))}

# ---- MetaPoolIV -----------------------------------------------------
# Inverse-variance pooling of k era-specific estimates on the LINK scale.
# Primary method is common-effect. Q (df=k-1), I2, H2 and the
# DerSimonian-Laird tau^2 are always returned as descriptive
# heterogeneity indicators (tau^2 is a descriptor even under common
# pooling). Random-effects (DL) pooling is a sensitivity option; with
# k<=2 tau^2 rests on 1 df and is unstable -> emit a warning.
# Input:  est, se  numeric vectors of equal length (link scale; pass
#         ratio measures as log). se must be > 0.
# na.rm=TRUE drops non-finite / non-positive-SE pairs (e.g. an outcome
# estimable in only one era) and records k.dropped; if one pair remains
# it passes through with Q/I2/H2/tau2 = NA.
# Output: one-row data.frame (rbind-able across outcomes) with columns:
#   k, k.dropped, method, estimate, se, ci.lo, ci.hi, z, p.value,
#   Q, Q.df, Q.p, I2, H2, tau2
MetaPoolIV<-
  function(est,se,
           method=c("common","random"),
           conf.level=0.95,na.rm=TRUE){
    method<-match.arg(method)
    est<-as.numeric(est);se<-as.numeric(se)
    if(length(est)!=length(se))stop("est and se must have equal length")
    keep<-is.finite(est)&is.finite(se)&(se>0)
    n.drop<-sum(!keep)
    if(n.drop>0&&!na.rm)
      stop("invalid (est,se) pairs present; set na.rm=TRUE to drop")
    est<-est[keep];se<-se[keep];k<-length(est)
    if(k==0)stop("no valid (est, se) pairs after filtering")
    z.crit<-qnorm(1-(1-conf.level)/2)

    if(k==1){                       # pass-through
      zz<-est/se
      return(data.frame(k=1L,k.dropped=n.drop,method=method,
        estimate=est,se=se,ci.lo=est-z.crit*se,ci.hi=est+z.crit*se,
        z=zz,p.value=2*pnorm(-abs(zz)),
        Q=NA_real_,Q.df=NA_integer_,Q.p=NA_real_,
        I2=NA_real_,H2=NA_real_,tau2=NA_real_,stringsAsFactors=FALSE))
    }

    # heterogeneity (fixed-effect basis; always reported)
    w    <-1/se^2
    th.fe<-sum(w*est)/sum(w)
    Q    <-sum(w*(est-th.fe)^2)
    df   <-k-1
    Q.p  <-pchisq(Q,df,lower.tail=FALSE)
    I2   <-max(0,(Q-df)/Q)*100
    H2   <-Q/df
    C    <-sum(w)-sum(w^2)/sum(w)          # DerSimonian-Laird
    tau2 <-max(0,(Q-df)/C)

    if(method=="random"){
      if(k<=2)warning("random-effects with k<=2: tau^2 rests on ",
                      df," df and is unstable")
      w.use<-1/(se^2+tau2)
    }else{
      w.use<-w
    }
    theta  <-sum(w.use*est)/sum(w.use)
    se.pool<-sqrt(1/sum(w.use))
    zz     <-theta/se.pool
    data.frame(k=k,k.dropped=n.drop,method=method,
      estimate=theta,se=se.pool,
      ci.lo=theta-z.crit*se.pool,ci.hi=theta+z.crit*se.pool,
      z=zz,p.value=2*pnorm(-abs(zz)),
      Q=Q,Q.df=as.integer(df),Q.p=Q.p,I2=I2,H2=H2,tau2=tau2,
      stringsAsFactors=FALSE)
  }

# ---- ExpMeta --------------------------------------------------------
# For ratio measures pooled on the log scale: add exponentiated point
# and CI (ratio, ratio.lo, ratio.hi). se/Q/I2/tau2 stay on log scale.
ExpMeta<-
  function(meta){
    meta$ratio   <-exp(meta$estimate)
    meta$ratio.lo<-exp(meta$ci.lo)
    meta$ratio.hi<-exp(meta$ci.hi)
    meta
  }

# ---- PickTermRow ----------------------------------------------------
# Pull one coefficient row out of a pooled summary, i.e. out of
#   summary(mice::pool(mice::as.mira(fits)),conf.int=TRUE).
# Selection is BY TERM NAME, never by row position: the unadjusted and
# the adjusted rung carry different numbers of rows in different orders
# (splines, factor contrasts), so a positional index such as [2,] can
# silently return a covariate instead of the exposure.
# Input : pooled  pooled summary; must carry `term` and the conf.int
#                 columns "2.5 %" / "97.5 %"
#         term    term label to pick; defaults to the exposure indicator
# Output: one-row data.frame: term, estimate, std.error, ci.lo, ci.hi
# stop()s unless exactly one row matches -- an absent or duplicated term
# is a coding error, never something to absorb silently.
PickTermRow<-
  function(pooled,term="CM_StrokeYes"){
    pooled<-as.data.frame(pooled)
    if(!"term" %in% names(pooled))
      stop("pooled summary carries no `term` column")
    .ci<-c("2.5 %","97.5 %")
    if(!all(.ci %in% names(pooled)))
      stop("pooled summary carries no conf.int columns; pool with conf.int=TRUE")
    .row<-pooled[as.character(pooled$term)==term,,drop=FALSE]
    if(nrow(.row)!=1)
      stop("term \"",term,"\" matched ",nrow(.row)," rows; expected exactly 1")
    stopifnot(nrow(.row)==1)
    data.frame(
      term      =term,
      estimate  =as.numeric(.row[["estimate"]]),
      std.error =as.numeric(.row[["std.error"]]),
      ci.lo     =as.numeric(.row[[.ci[1]]]),
      ci.hi     =as.numeric(.row[[.ci[2]]]),
      stringsAsFactors=FALSE)}
