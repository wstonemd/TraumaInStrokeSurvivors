# functions_results.R (TraumaInStroke)
# EDIT-TOKEN: TIS-POOL-BOOTW-20261203-A (previous: TIS-FINALPREP-20261117-F1)
#
# The bootstrap half of the result tables, shared by BuildResultTables.R
# (main analysis), BuildSensTables.R (weight-truncation sensitivity) and
# BootExtPost.R (exploratory E1-E4), so all three apply ONE rule. Defines
# only. BootTableD2 needs ClusterBootstrap.R sourced first
# (BootPercentileTable, CombineBootRuns; dplyr).
#
# CROSS-ERA COMBINATION (decision of 2026-12-03, TIS-POOL-BOOTW-20261203-A;
# replaces w = 1/model SE^2). PoolBootW() is the single rule:
#   Var_boot,e  variance, over the replicates usable in era e (status "ok",
#               finite estimate), of the era-e replicate estimates on the
#               analysis scale (difference, or LOG for RR / cOR);
#   w_e         1/Var_boot,e, normalised to sum 1, FIXED for the cell;
#   point       sum(w_e * theta_hat_e), theta_hat_e = the era's main-analysis
#               point estimate (mean over the m imputations);
#   replicate b sum(w_e * theta*_e,b) over the replicates where BOTH eras are
#               usable (paired by iteration); percentiles 2.5/97.5 of these.
# Model SEs and Rubin variances enter no reported number.
#
# Percentile intervals:
#   per era  BootPercentileTable(): 2.5/50/97.5 percentiles over the
#            replicates with status "ok" (unchanged).
#   pooled   the PoolBootW replicates above.
#
# Estimable (decision D2, 2026-11-14; strict and uniform; unchanged):
#   per era  the main-analysis point estimate exists (finite) AND
#            B.ok/B >= success, B.ok = replicates with status "ok".
#   pooled   BOTH eras are estimable AND the pooled replicates (both eras
#            usable) are >= success x B.
#   A cell that is never fitted by design (the rate-ratio rung of the two
#   hospital-free-days outcomes, RRsupported = FALSE) is "not fitted".
# The reason a cell is not estimable is recorded in `status`. A non-estimable
# cell carries no interval; its point estimate is kept as computed.

# One cell. pe: the two era point estimates (analysis scale; NA allowed).
# rep1/rep2: the two eras' replicate estimates PAIRED by iteration (same
# length and order); ok1/ok2: replicate usable in that era. Returns the
# combined point, the combined replicate vector (paired replicates usable in
# both eras), the normalised weights and Var_boot per era.
PoolBootW<-
  function(pe,rep1,rep2,ok1,ok2){
    ok1<-ok1%in%TRUE&is.finite(rep1); ok2<-ok2%in%TRUE&is.finite(rep2)
    .v<-c(if(sum(ok1)>=2) stats::var(rep1[ok1]) else NA_real_,
          if(sum(ok2)>=2) stats::var(rep2[ok2]) else NA_real_)
    .both<-ok1&ok2
    if(!all(is.finite(.v))||any(.v<=0)){
      return(list(point=NA_real_,reps=numeric(0),w=c(NA_real_,NA_real_),
                  var.boot=.v,n.ok=c(sum(ok1),sum(ok2)),n.both=sum(.both)))}
    .w<-(1/.v)/sum(1/.v)
    list(point=if(length(pe)==2&&all(is.finite(pe))) sum(.w*pe) else NA_real_,
         reps=.w[1]*rep1[.both]+.w[2]*rep2[.both],
         w=.w,var.boot=.v,n.ok=c(sum(ok1),sum(ok2)),n.both=sum(.both))}

# PoolBootW over every cell. cells: one row per era x iteration x key, with
# columns era (1/2), iteration, estimate, ok and the `key` columns. pe
# (optional): key columns + pe.1, pe.2 (analysis scale). Returns
#   summary  key + point, w.1, w.2, var.boot.1, var.boot.2, B.ok.1, B.ok.2,
#            B.both (one row per key)
#   reps     key + iteration + estimate (the pooled replicates).
PoolBootWCells<-
  function(cells,key,pe=NULL){
    .k<-function(.d) do.call(paste,c(lapply(.d[,key,drop=FALSE],as.character),sep="\r"))
    .a<-cells[as.integer(cells$era)==1L,c("iteration",key,"estimate","ok")]
    .b<-cells[as.integer(cells$era)==2L,c("iteration",key,"estimate","ok")]
    .m<-merge(.a,.b,by=c("iteration",key),suffixes=c(".1",".2"),all=TRUE)
    .m$ok.1<-.m$ok.1%in%TRUE; .m$ok.2<-.m$ok.2%in%TRUE
    .m$.key<-.k(.m)
    if(!is.null(pe)){pe$.key<-.k(pe)}
    .g<-split(.m,.m$.key)
    .out<-lapply(.g,function(.d){
      .d<-.d[order(.d$iteration),]
      .pe<-if(is.null(pe)) c(NA_real_,NA_real_) else{
        .r<-pe[pe$.key==.d$.key[1],,drop=FALSE]
        if(nrow(.r)==1) c(.r$pe.1,.r$pe.2) else c(NA_real_,NA_real_)}
      .p<-PoolBootW(.pe,.d$estimate.1,.d$estimate.2,.d$ok.1,.d$ok.2)
      .both<-.d$ok.1&.d$ok.2&is.finite(.d$estimate.1)&is.finite(.d$estimate.2)
      list(summary=data.frame(.d[1,key,drop=FALSE],point=.p$point,
                              w.1=.p$w[1],w.2=.p$w[2],
                              var.boot.1=.p$var.boot[1],var.boot.2=.p$var.boot[2],
                              B.ok.1=.p$n.ok[1],B.ok.2=.p$n.ok[2],B.both=.p$n.both,
                              stringsAsFactors=FALSE),
           reps=if(length(.p$reps)) data.frame(.d[.both,c(key,"iteration"),drop=FALSE],
                                               estimate=.p$reps,stringsAsFactors=FALSE)
                else NULL)})
    .s<-do.call(rbind,lapply(.out,`[[`,"summary")); rownames(.s)<-NULL
    .r<-do.call(rbind,lapply(.out,`[[`,"reps")); rownames(.r)<-NULL
    list(summary=.s,reps=.r)}

BootSuccessThreshold<-0.80
BootTableKey<-c("era","pillar","variable","rung")
BootContinuousOutcomes<-c("HospitalFreeDays28","HospitalFreeDays90")

# BootCells: combined cells of both eras (CombineBootRuns()$BootCells).
# PE: one row per era ("1","2","pooled") x pillar x variable x rung with at
# least `estimate` and `scale` ("difference" / "log-ratio"); every other PE
# column is carried through.
BootTableD2<-
  function(BootCells,PE,success=BootSuccessThreshold){
    .c<-dplyr::filter(BootCells,pillar!="ps")
    B<-length(unique(.c$iteration))
    if(!"est.source" %in% names(PE)) PE$est.source<-NA_character_
    EraConv<-
      .c %>%
      dplyr::group_by(era,pillar,variable,rung) %>%
      dplyr::summarise(B.ok=sum(status=="ok"),.groups="drop") %>%
      dplyr::mutate(era=as.character(era))
    EraPct<-
      BootPercentileTable(.c) %>%
      dplyr::mutate(era=as.character(era)) %>%
      dplyr::rename(b.med=est.median,b.lo=ci.lo,b.hi=ci.hi) %>%
      dplyr::select(era,pillar,variable,rung,b.med,b.lo,b.hi)
    # Cross-era combination: PoolBootW (fixed weights 1/Var_boot per era).
    # A replicate is usable in an era when its status is "ok" and its
    # estimate is finite -- the replicates BootPercentileTable() uses.
    .k3<-c("pillar","variable","rung")
    .cc<-dplyr::mutate(.c,ok=status=="ok"&is.finite(estimate))
    .pe<-
      PE %>% dplyr::filter(era %in% c("1","2")) %>%
      dplyr::select(era,pillar,variable,rung,estimate) %>%
      tidyr::pivot_wider(names_from=era,values_from=estimate,names_prefix="pe.") %>%
      as.data.frame()
    if(!"pe.1" %in% names(.pe)) .pe$pe.1<-NA_real_
    if(!"pe.2" %in% names(.pe)) .pe$pe.2<-NA_real_
    .pw<-PoolBootWCells(as.data.frame(.cc),.k3,pe=.pe)
    PooledPct<-
      .pw$reps %>%
      dplyr::group_by(pillar,variable,rung) %>%
      dplyr::summarise(B.ok=dplyr::n(),b.med=median(estimate),
                       b.lo=quantile(estimate,.025,names=FALSE),
                       b.hi=quantile(estimate,.975,names=FALSE),
                       .groups="drop") %>%
      dplyr::mutate(era="pooled")
    PooledW<-
      .pw$summary %>%
      dplyr::transmute(era="pooled",pillar,variable,rung=as.integer(rung),
                       estimate.poolbootw=point,w.1,w.2,var.boot.1,var.boot.2)
    Boot<-
      dplyr::bind_rows(dplyr::left_join(EraConv,EraPct,by=BootTableKey),PooledPct)
    # The pooled point estimate is REPLACED by the PoolBootW point computed
    # from the two era point estimates; any pooled `estimate` the caller
    # passed in is ignored.
    .t<-
      PE %>%
      dplyr::select(-dplyr::any_of(c("b.med","b.lo","b.hi","B.ok","ok.share",
                                     "estimable","status","b.lo.exp","b.hi.exp",
                                     "w.1","w.2","var.boot.1","var.boot.2"))) %>%
      dplyr::mutate(rung=as.integer(rung)) %>%
      dplyr::left_join(Boot,by=BootTableKey) %>%
      dplyr::left_join(PooledW,by=BootTableKey) %>%
      dplyr::mutate(estimate=ifelse(era=="pooled",estimate.poolbootw,estimate)) %>%
      dplyr::select(-estimate.poolbootw) %>%
      dplyr::mutate(
        B=B,
        B.ok=dplyr::coalesce(B.ok,0L),
        ok.share=B.ok/B,
        designed=!(pillar=="outcome"&variable %in% BootContinuousOutcomes&rung==3L),
        pe.ok=is.finite(estimate),
        share.ok=ok.share>=success)
    # Per-era verdicts, attached to the pooled row of the same cell.
    .era<-
      .t %>%
      dplyr::filter(era %in% c("1","2")) %>%
      dplyr::mutate(est.era=designed&pe.ok&share.ok) %>%
      dplyr::group_by(pillar,variable,rung) %>%
      dplyr::summarise(n.era=dplyr::n(),eras.estimable=all(est.era)&dplyr::n()==2,
                       eras.failing=paste(era[!est.era],collapse=","),.groups="drop")
    .t %>%
      dplyr::left_join(.era,by=c("pillar","variable","rung")) %>%
      dplyr::mutate(
        estimable=dplyr::case_when(
          !designed ~ FALSE,
          era=="pooled" ~ eras.estimable%in%TRUE&share.ok,
          TRUE ~ pe.ok&share.ok),
        status=dplyr::case_when(
          !designed ~ "not fitted (RR not supported)",
          estimable ~ "ok",
          era!="pooled"&!pe.ok ~ "not estimable (no point estimate)",
          era!="pooled" ~ sprintf("not estimable (<%.0f%% replicates)",100*success),
          !(eras.estimable%in%TRUE) ~ sprintf("not estimable (era %s not estimable)",
                                             eras.failing),
          TRUE ~ sprintf("not estimable (<%.0f%% pooled replicates)",100*success)),
        est.source=ifelse(era=="pooled",
                          "PoolBootW: fixed weights 1/Var_boot from the era replicates",
                          est.source),
        b.med=ifelse(estimable,b.med,NA_real_),
        b.lo=ifelse(estimable,b.lo,NA_real_),
        b.hi=ifelse(estimable,b.hi,NA_real_),
        est.exp=ifelse(scale=="log-ratio",exp(estimate),NA_real_),
        b.lo.exp=ifelse(scale=="log-ratio",exp(b.lo),NA_real_),
        b.hi.exp=ifelse(scale=="log-ratio",exp(b.hi),NA_real_)) %>%
      dplyr::select(-designed,-pe.ok,-share.ok,-n.era,-eras.estimable,-eras.failing) %>%
      dplyr::arrange(match(pillar,c("mechanism","severity","ais","outcome")),
                     match(era,c("pooled","1","2")),variable,rung) %>%
      as.data.frame()}

# Combine the two runs named by the decision (D1) and assert that the cells
# files used are exactly the ones expected (newest file per tag is what
# CombineBootRuns picks; a newer file appearing later must not slip in).
CombineBootRunsChecked<-
  function(tag.era1,tag.era2,file.era1,file.era2){
    .x<-CombineBootRuns(tag.era1,tag.era2)
    if(!identical(basename(.x$sources$era1$file),file.era1)||
       !identical(basename(.x$sources$era2$file),file.era2)){
      stop(sprintf("bootstrap cells files differ from the expected ones: %s / %s (expected %s / %s)",
                   basename(.x$sources$era1$file),basename(.x$sources$era2$file),
                   file.era1,file.era2))}
    .x}
