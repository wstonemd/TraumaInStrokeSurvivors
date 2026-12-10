# BootExtPost.R (TraumaInStroke)
# BUILD-TOKEN: TIS-BOOTEXT-LAUNCH-MAC-20261103-M3
# EDIT-TOKEN: TIS-POOL-BOOTW-20261203-A (cross-era weights 1/Var_boot)
#
# Post-processing of the ClusterBootstrapExt.R cells of the exploratory
# variants E1-E4: cross-era pooling within each replicate, percentile
# intervals with the replicate-success rule, and the m30 point estimates.
# Sourced by ClusterBootstrapExt.R (definitions only; nothing runs on source).
# The main pillars ("main"/"trunc") keep their own path (CombineBootRuns +
# BuildResultTables.R).
#
# Rules (as for the main analysis, BuildResultTables.R section 3):
#  - Pooling (TIS-POOL-BOOTW-20261203-A; was w = 1/replicate model SE^2):
#    PoolBootW() of functions_results.R, the rule of the main tables. Per
#    cell, FIXED weights w_e = 1/Var_boot,e, Var_boot,e = variance of the
#    era-e replicate estimates over its ok replicates on the analysis scale
#    (log for RR / cOR / logRR); the same weights combine every paired
#    replicate and the two m30 era point estimates (BootExtResultTable).
#  - A pooled replicate cell is ok only if BOTH era cells are ok (status ok,
#    finite estimate and finite positive SE: the per-era ok set, unchanged).
#  - Percentiles: 2.5/97.5 over the ok replicates. Ratio scales (RR, cOR,
#    logRR) are percentiled on the log scale and exponentiated afterwards.
#  - D5: a cell is reported only if B.ok/B >= 0.80; otherwise "not
#    estimable". A pooled cell additionally requires both eras to pass.
#  - D2 (2026-11-14, strict and uniform; BootExtResultTable): a per-era cell
#    is estimable only if its m30 point estimate exists AND B.ok/B >= 0.80; a
#    pooled cell only if both eras are estimable AND the pooled replicates
#    (both eras ok, finite SE > 0) are >= 0.80 of B. E2 coefficient cells
#    (scale "coef") have no point estimate by design and keep the D5 rule.
#  - Key: pillar / variable / rung / scale / stratum.
#
# Point estimates (BootExtPointEstimates): ONE ExploratoryAnalyses.R run for
# all of E1-E4, files Expl<E>_<BootExtPost.pe.tag>.RData under data.loc().
# The default tag is the one the 2026-11-17 MacBook m30 run writes (model SEs
# only, D3). BootExtPost.pe.legacy<-TRUE reads the earlier mixed files
# (20261022 + 20261103, glm/vcovCL era weights) for comparison only.

if(!exists("PoolBootWCells")) source("functions_results.R")   # PoolBootW
BootExtPost.success<-0.80
BootExtPost.key<-c("pillar","variable","rung","scale","stratum")
BootExtPost.log.scales<-c("RR","cOR","logRR")
BootExtPost.variants<-c("E1","E2","E3","E4")
if(!exists("BootExtPost.pe.tag"))    BootExtPost.pe.tag   <- "m30_20261117"
if(!exists("BootExtPost.pe.legacy")) BootExtPost.pe.legacy<- FALSE

# Newest cells file of a tag; boot.dir defaults to where the tag writes.
BootExtLoadCells<-
  function(tag,boot.dir=BootExtOutDir(tag)){
    .f<-sort(list.files(boot.dir,pattern=sprintf("^boot_%s_cells_.*\\.RData$",tag),
                        full.names=TRUE))
    if(length(.f)==0){stop("no cells file for tag \"",tag,"\" under ",boot.dir)}
    .e<-new.env(); load(.f[length(.f)],envir=.e)
    .c<-.e$BootCells
    if(!all(c(BootExtPost.key,"iteration","era","estimate","std.error","status") %in% names(.c))){
      stop(basename(.f[length(.f)])," has no E-variant cell schema (scale/stratum)")}
    .c<-.c[.c$pillar!="ps",,drop=FALSE]
    if(!all(.c$pillar %in% BootExtPost.variants)){
      stop(basename(.f[length(.f)])," is not an E1-E4 run (pillars: ",
           paste(unique(.c$pillar),collapse=","),")")}
    .c$era<-as.integer(.c$era); .c$iteration<-as.integer(.c$iteration)
    list(cells=.c,file=basename(.f[length(.f)]),tag=tag,
         B=length(unique(.e$BootIterMeta$iteration)),
         iterations=sort(unique(as.integer(.e$BootIterMeta$iteration))))}

BootExtCellOk<-
  function(.c){
    .c$status=="ok"&is.finite(.c$estimate)&is.finite(.c$std.error)&.c$std.error>0}

# Pair the Era1 run's replicates with the Era2 run's by iteration index and
# pool within each replicate. Either tag may be NULL (per-era table only).
# Returns list(era = era cells, pooled = pooled replicate cells, B, runs).
BootExtCombineEras<-
  function(tag.e1,tag.e2,boot.dir.e1=NULL,boot.dir.e2=NULL){
    .ld<-function(.tag,.dir,.era){
      if(is.null(.tag)){return(NULL)}
      .r<-if(is.null(.dir)){BootExtLoadCells(.tag)}else{BootExtLoadCells(.tag,.dir)}
      if(!all(.r$cells$era==.era)){stop(.r$file," holds era(s) ",
                                        paste(unique(.r$cells$era),collapse=",")," not ",.era)}
      .r}
    .r1<-.ld(tag.e1,boot.dir.e1,1L); .r2<-.ld(tag.e2,boot.dir.e2,2L)
    .runs<-Filter(Negate(is.null),list(.r1,.r2))
    if(length(.runs)==0){stop("no run given")}
    .vv<-unique(unlist(lapply(.runs,function(.r)unique(.r$cells$pillar))))
    if(length(.vv)!=1){stop("the two runs are different variants: ",paste(.vv,collapse=","))}
    .era<-do.call(rbind,lapply(.runs,function(.r){
      .c<-.r$cells; .c$ok<-BootExtCellOk(.c); .c$B<-.r$B; .c}))
    .pooled<-NULL
    if(!is.null(.r1)&&!is.null(.r2)){
      if(!identical(.r1$iterations,.r2$iterations)){
        stop(sprintf("iteration ranges differ (%s: %d, %s: %d); replicates cannot be paired",
                     .r1$file,length(.r1$iterations),.r2$file,length(.r2$iterations)))}
      .k<-c("iteration",BootExtPost.key)
      .a<-.era[.era$era==1L,c(.k,"estimate","std.error","ok")]
      .b<-.era[.era$era==2L,c(.k,"estimate","std.error","ok")]
      .m<-merge(.a,.b,by=.k,suffixes=c(".1",".2"),all=TRUE)
      # Fixed weights per cell from the era replicates (PoolBootW).
      .W<-PoolBootWCells(.era[,c("era","iteration",BootExtPost.key,"estimate","ok")],
                         BootExtPost.key)$summary
      .m<-merge(.m,.W[,c(BootExtPost.key,"w.1","w.2","var.boot.1","var.boot.2")],
                by=BootExtPost.key,all.x=TRUE)
      .m$ok<-(.m$ok.1%in%TRUE)&(.m$ok.2%in%TRUE)&is.finite(.m$w.1)&is.finite(.m$w.2)
      .m$estimate<-ifelse(.m$ok,.m$w.1*.m$estimate.1+.m$w.2*.m$estimate.2,NA_real_)
      .m$std.error<-NA_real_   # not used for pooled cells any more
      .pooled<-.m[,c(.k,"estimate","std.error","ok")]
      .pooled$era<-NA_integer_; .pooled$B<-.r1$B
      .weights<-.W}else{.weights<-NULL}
    list(variant=.vv,era=.era,pooled=.pooled,weights=.weights,
         B=sapply(.runs,`[[`,"B"),runs=sapply(.runs,`[[`,"file"))}

# Percentile table per era and pooled. Output on the reporting scale:
# ratio scales exponentiated (scale.out RR / cOR); est.median as well.
BootExtPercentileTable<-
  function(x,conf.level=0.95,success=BootExtPost.success){
    .a<-(1-conf.level)/2
    .one<-function(.d,.lab){
      if(is.null(.d)||nrow(.d)==0){return(NULL)}
      # paste() keeps NA key parts (E2 rung, stratum) as "NA" groups
      .g<-split(.d,do.call(paste,c(.d[,BootExtPost.key],sep="\r")))
      do.call(rbind,lapply(.g,function(.c){
        .e<-.c$estimate[.c$ok]
        .q<-if(length(.e)){quantile(.e,c(.a,0.5,1-.a),names=FALSE)}else{rep(NA_real_,3)}
        data.frame(era=.lab,.c[1,BootExtPost.key,drop=FALSE],
                   B=.c$B[1],B.ok=sum(.c$ok),
                   b.lo=.q[1],b.med=.q[2],b.hi=.q[3],stringsAsFactors=FALSE)}))}
    .t<-rbind(
      if(any(x$era$era==1L)){.one(x$era[x$era$era==1L,],"1")},
      if(any(x$era$era==2L)){.one(x$era[x$era$era==2L,],"2")},
      .one(x$pooled,"pooled"))
    rownames(.t)<-NULL
    .t$ok.share<-.t$B.ok/.t$B
    .t$d5.pass<-.t$ok.share>=success
    # A pooled cell also needs both eras to pass (BuildResultTables.R rule).
    if(any(.t$era=="pooled")){
      .kk<-function(.d){do.call(paste,c(.d[,BootExtPost.key],sep="\r"))}
      .pe<-.t[.t$era!="pooled",]
      .both<-tapply(.pe$d5.pass,.kk(.pe),function(.v)length(.v)==2&&all(.v))
      .ip<-.t$era=="pooled"
      .t$d5.pass[.ip]<-.t$d5.pass[.ip]&(.both[.kk(.t[.ip,])]%in%TRUE)}
    .log<-.t$scale %in% BootExtPost.log.scales
    .t$scale.out<-ifelse(.t$scale=="logRR","RR",.t$scale)
    for(.v in c("b.lo","b.med","b.hi")){.t[[.v]][.log]<-exp(.t[[.v]][.log])}
    .t$status<-ifelse(.t$d5.pass,"ok",
                      sprintf("not estimable (<%.0f%% replicates)",100*success))
    .t$b.lo[!.t$d5.pass]<-NA_real_; .t$b.hi[!.t$d5.pass]<-NA_real_
    .t}

# m30 point estimates (mean over imputations within era; the file's own
# model-SE cross-era pooling is replaced in BootExtResultTable) on the
# boot key, reporting scale, from Expl<variant>_<pe.tag>.RData. legacy=TRUE:
# the earlier files -- E4 and E2 femur_any from 20261103 (all-population), E1,
# E3 and the other E2 outcomes from 20261022 (comparison only).
BootExtPointEstimates<-
  function(variant,dir=data.loc(),pe.tag=BootExtPost.pe.tag,
           legacy=BootExtPost.pe.legacy){
    .ld<-function(.f){.e<-new.env(); BootExtLoadChecked(paste0(dir,.f),.e); get(ls(.e)[1],.e)}
    .pe<-function(.d,.era){
      data.frame(era=.era,pe=ifelse(.d$log.scale,.d$ratio,.d$estimate),
                 pe.model.lo=ifelse(.d$log.scale,.d$ratio.lo,.d$ci.lo),
                 pe.model.hi=ifelse(.d$log.scale,.d$ratio.hi,.d$ci.hi),stringsAsFactors=FALSE)}
    .both<-function(.x,.key){
      rbind(cbind(.key(.x$era),.pe(.x$era,as.character(.x$era$era))),
            cbind(.key(.x$pooled),.pe(.x$pooled,"pooled")))}
    .rung<-function(.s){unname(c(RD=2L,MD=2L,cOR=2L,RR=3L,logRR=NA_integer_)[.s])}
    if(!legacy){
      .f<-paste0("Expl",variant,"_",pe.tag)
      .x<-.ld(paste0(.f,".RData"))
      .k<-switch(variant,
        E4=function(.d)data.frame(pillar="E4",variable=.d$var,rung=.rung(.d$scale),
                                  scale=.d$scale,stratum=NA_character_),
        E3=function(.d)data.frame(pillar="E3",variable=sprintf("MaxAIS%d>=%d",.d$region,.d$cut),
                                  rung=.rung(.d$scale),scale=.d$scale,stratum=NA_character_),
        E2=function(.d)data.frame(pillar="E2",variable=sprintf("%s:%s:%g",.d$outcome,.d$measure,.d$age),
                                  rung=NA_integer_,scale=.d$measure,stratum=NA_character_),
        E1=function(.d)data.frame(pillar="E1",variable=sprintf("%s:%s:%s",.d$sex,.d$pillar,.d$var),
                                  rung=.rung(.d$scale),scale=.d$scale,stratum=.d$sex),
        stop("variant must be one of E1-E4"))
      .o<-.both(.x,.k)
      if(variant=="E3"){.o<-.o[.o$scale=="RD",]}
      .o$pe.source<-.f
      rownames(.o)<-NULL; return(.o)}
    switch(variant,
      E4={.x<-.ld("ExplE4_m30_20261103.RData")
        .o<-.both(.x,function(.d)data.frame(pillar="E4",variable=.d$var,rung=.rung(.d$scale),
                                            scale=.d$scale,stratum=NA_character_))
        .o$pe.source<-"ExplE4_m30_20261103"},
      E3={.x<-.ld("ExplE3_m30_20261022.RData")
        .o<-.both(.x,function(.d)data.frame(pillar="E3",variable=sprintf("MaxAIS%d>=%d",.d$region,.d$cut),
                                            rung=.rung(.d$scale),scale=.d$scale,stratum=NA_character_))
        .o<-.o[.o$scale=="RD",]; .o$pe.source<-"ExplE3_m30_20261022"},
      E2={.k<-function(.d)data.frame(pillar="E2",variable=sprintf("%s:%s:%g",.d$outcome,.d$measure,.d$age),
                                     rung=NA_integer_,scale=.d$measure,stratum=NA_character_)
        .n<-.ld("ExplE2_m30_20261103.RData"); .o.n<-.both(.n,.k); .o.n$pe.source<-"ExplE2_m30_20261103"
        .x<-.ld("ExplE2_m30_20261022.RData"); .o<-.both(.x,.k); .o$pe.source<-"ExplE2_m30_20261022"
        .o<-rbind(.o[!grepl("^femur_any:",.o$variable),],.o.n)},
      E1={.x<-.ld("ExplE1_m30_20261022.RData")
        .o<-.both(.x,function(.d)data.frame(pillar="E1",variable=sprintf("%s:%s:%s",.d$sex,.d$pillar,.d$var),
                                            rung=.rung(.d$scale),scale=.d$scale,stratum=.d$sex))
        .o$pe.source<-"ExplE1_m30_20261022"},
      stop("variant must be one of E1-E4"))
    rownames(.o)<-NULL; .o}

# Percentile table joined with the m30 point estimates. E2 coefficient cells
# (scale "coef") have no point estimate in the Expl files and keep pe = NA.
BootExtResultTable<-
  function(tag.e1,tag.e2,boot.dir.e1=NULL,boot.dir.e2=NULL,pe.dir=data.loc()){
    .x<-BootExtCombineEras(tag.e1,tag.e2,boot.dir.e1,boot.dir.e2)
    .t<-BootExtPercentileTable(.x)
    .p<-BootExtPointEstimates(.x$variant,pe.dir)
    .by<-c("era","pillar","variable","scale","stratum")
    .p$rung<-NULL
    .o<-merge(.t,.p,by=.by,all.x=TRUE,sort=FALSE)
    # Pooled point estimate: the two era m30 estimates combined with the SAME
    # fixed weights as the pooled replicates (PoolBootW), on the analysis
    # scale (log for ratio scales). The file's model-SE pooled value is kept
    # as pe.modelIV (diagnostic only).
    if(!is.null(.x$weights)&&any(.o$era=="pooled")){
      .kk0<-function(.d){do.call(paste,c(lapply(.d[,BootExtPost.key],as.character),sep="\r"))}
      .log<-.o$scale %in% BootExtPost.log.scales
      .a<-ifelse(.log,log(.o$pe),.o$pe)
      .k.o<-.kk0(.o)
      .e1<-.a[.o$era=="1"][match(.k.o,.k.o[.o$era=="1"])]
      .e2<-.a[.o$era=="2"][match(.k.o,.k.o[.o$era=="2"])]
      .W<-.x$weights; .iw<-match(.k.o,.kk0(.W))
      .ip0<-.o$era=="pooled"
      .o$pe.modelIV<-ifelse(.ip0,.o$pe,NA_real_)
      .new<-.W$w.1[.iw]*.e1+.W$w.2[.iw]*.e2
      .new<-ifelse(.log,exp(.new),.new)
      .o$pe[.ip0]<-ifelse(.o$scale[.ip0]=="coef",NA_real_,.new[.ip0])
      .o$pe.model.lo[.ip0]<-NA_real_; .o$pe.model.hi[.ip0]<-NA_real_
      .o$w.1<-.W$w.1[.iw]; .o$w.2<-.W$w.2[.iw]
      .o$var.boot.1<-.W$var.boot.1[.iw]; .o$var.boot.2<-.W$var.boot.2[.iw]
      .o$pe.source[.ip0]<-ifelse(is.na(.o$pe.source[.ip0]),NA_character_,
                                 paste0(.o$pe.source[.ip0]," eras; PoolBootW"))}
    # D2: a reported cell also needs its point estimate (per era: finite pe;
    # pooled: both eras estimable, which includes their pe, and a finite
    # pooled pe). E2 "coef" cells have no point estimate by design (D5 only).
    .kk<-function(.d){do.call(paste,c(.d[,BootExtPost.key],sep="\r"))}
    .need<-.o$scale!="coef"
    .o$pe.ok<-!.need|is.finite(.o$pe)
    .ip<-.o$era=="pooled"
    .ee<-.o[!.ip,]
    .both<-tapply(.ee$d5.pass&.ee$pe.ok,.kk(.ee),function(.v)length(.v)==2&&all(.v))
    .o$d2.pass<-.o$d5.pass&.o$pe.ok
    .o$d2.pass[.ip]<-.o$d2.pass[.ip]&(.both[.kk(.o[.ip,])]%in%TRUE)
    .o$status[!.o$d2.pass&.o$d5.pass]<-"not estimable (no point estimate)"
    .o$b.lo[!.o$d2.pass]<-NA_real_; .o$b.hi[!.o$d2.pass]<-NA_real_
    .o<-.o[order(match(.o$era,c("1","2","pooled")),.o$variable,.o$scale),]
    rownames(.o)<-NULL
    attr(.o,"runs")<-.x$runs
    .o}
