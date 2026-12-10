# BuildExplTables.R (TraumaInStroke)
# EDIT-TOKEN: TIS-POOL-BOOTW-20261203-A
#
# Post-processing ONLY (no model is fitted): the exploratory tables E1-E4 for
# the manuscript, from the existing bootstrap cells (data.loc()boot/) and the
# existing m30 point-estimate files (Expl<E>_m30_20261117.RData), with the
# cross-era combination of TIS-POOL-BOOTW-20261203-A (BootExtPost.R ->
# PoolBootW, fixed weights 1/Var_boot per era).
#
# Replaces, for the manuscript, data.loc()bootpost_20261120/ (built on
# DeepOcean 2026-11-24 with replicate model-SE weights; kept unchanged). The
# output has the same objects and layout, so ResultsConfig.R only changes the
# directory name:
#   full  BootExtResultTable() rows (+ pe.report, cell), the table the
#         manuscript reads;
#   view  E1: outcome pillar rows; E2: non-coefficient rows with outcome and
#         age columns; NULL for E3 and E4;
#   cnt   cells / not estimable per era, and the number of estimable pooled
#         cells whose point estimate lies outside its interval;
#   runs, BootExtPost.pe.tag.
#
# Output: data.loc()bootpost_20261203/E<k>_tables.RData (+ E<k>_full.csv).
# An existing file is never overwritten.
#
# Run from the project root: Rscript BuildExplTables.R

suppressPackageStartupMessages(source("ClusterBootstrapExt.R"))  # BootExtPost.R
stopifnot(exists("PoolBootW"), BootExtPost.pe.tag=="m30_20261117",
          !BootExtPost.pe.legacy)

ExplOut.dir<-paste0(data.loc(),"bootpost_20261203/")
ExplVariants<-list(E1=c("e1_e1_20261103","e1_e2_20261103"),
                   E2=c("e2_e1_20261103","e2_e2_20261103"),
                   E3=c("e3_e1_20261103","e3_e2_20261103"),
                   E4=c("e4_e1_20261103","e4_e2_20261103"))

ExplFmt<-function(x) ifelse(is.na(x),"NA",formatC(x,digits=4,format="fg",flag="#"))

BuildExplTable<-
  function(variant){
    .full<-BootExtResultTable(ExplVariants[[variant]][1],ExplVariants[[variant]][2])
    .full$pe.report<-.full$pe
    .full$cell<-ifelse(.full$d2.pass,
                       sprintf("%s [%s, %s]",ExplFmt(.full$pe.report),
                               ExplFmt(.full$b.lo),ExplFmt(.full$b.hi)),
                       sprintf("%s (%s)",ExplFmt(.full$pe.report),.full$status))
    .view<-NULL
    if(variant=="E1"){.view<-.full[grepl(":outcome:",.full$variable),]}
    if(variant=="E2"){
      .view<-.full[.full$scale!="coef",]
      .p<-do.call(rbind,strsplit(.view$variable,":",fixed=TRUE))
      .view$outcome<-.p[,1]; .view$age<-suppressWarnings(as.numeric(.p[,3]))}
    .cnt<-do.call(rbind,lapply(c("1","2","pooled"),function(.e){
      .d<-.full[.full$era==.e,]
      data.frame(variant=variant,era=.e,cells=nrow(.d),
                 not.estimable=sum(!.d$d2.pass),
                 pooled.pe.outside=
                   if(.e=="pooled") sum(.d$d2.pass&is.finite(.d$pe)&
                                          (.d$pe<.d$b.lo|.d$pe>.d$b.hi)) else NA_integer_)}))
    list(full=.full,view=.view,cnt=.cnt,runs=attr(.full,"runs"))}

if(any(grepl("^--file=.*BuildExplTables\\.R$",commandArgs(trailingOnly=FALSE)))){
  dir.create(ExplOut.dir,showWarnings=FALSE)
  for(.v in names(ExplVariants)){
    .f<-paste0(ExplOut.dir,.v,"_tables.RData")
    if(file.exists(.f)){stop("refusing to overwrite ",.f)}
    .x<-BuildExplTable(.v)
    full<-.x$full; view<-.x$view; cnt<-.x$cnt; runs<-.x$runs
    save(full,view,cnt,runs,BootExtPost.pe.tag,file=.f)
    write.csv(full,paste0(ExplOut.dir,.v,"_full.csv"),row.names=FALSE,na="")
    message(sprintf("%s: %s | rows %d | wrote %s",.v,paste(runs,collapse=" + "),
                    nrow(full),.f))
    print(cnt,row.names=FALSE)}}
