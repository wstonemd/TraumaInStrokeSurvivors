# MakeFigureAIS.R (TraumaInStroke)
# EDIT-TOKEN: TIS-FIG-FINISH-20261203-A (stage 1: TIS-FIG-AISDIST-20261009-H)
# EDIT-TOKEN: TIS-MS-PROOF1-20261209-B (K3: region names without "Region n",
#             legend title "Maximum AIS score", x-axis title "Patients, %"
#             under the bottom panels)
# 2026-12-10: panel letters A (before weighting) and B (after weighting)
#             instead of the panel titles (AHA figure guidelines).
# 2026-12-14: bar outline thin solid black (was grey70, linewidth 0.15).
# 2026-12-14b: the bar lines are drawn once each: fills without outline, one
#             frame per bar, one vertical line per boundary between segments
#             (0.2 pt); legend keys the same; connectors finely dashed.
#
# Figure 2: the distribution of the maximum AIS score in each of the nine body
# regions, in the overall and the sIPW-weighted population, with the
# unadjusted and adjusted common odds ratios beside the panels; the same
# figure per dataset for the supplement.
#
# TWO STAGES, deliberately separated because the first is expensive:
#   BuildFigureAISBars()  refits the propensity score for all 30 imputations in
#                         each era and reduces the result to bar proportions,
#                         saved as the `bars` file of ResultsConfig.R.
#   MakeFigureAIS()       draws from the `bars` file plus the cORs of the
#                         `main` file (ResultsConfig.R). No model is fitted
#                         here, so the figure can be redrawn freely.
#
# WEIGHTS. The PRIMARY, untruncated sIPW. The two bar weights are the ones
# Analysis.R's own AIS figure block uses (StackAISRows): 1/m for the overall
# population and sIPW/m for the weighted population, summed within
# exposure x AIS, so each bar is a 100% stacked composition.
#
# cORs. From the `main` file, pillar "ais": rung 1 is the unadjusted and rung
# 2 the adjusted common odds ratio, exponentiated, with the facility-cluster
# bootstrap percentile interval; "NE" where the D2 rule marks the cell not
# estimable. Nothing is refitted.
#
# LAYOUT follows the hand-finished Illustrator version and the figure
# specification of 2026-11-26 (References/drafts/FigureSpec_20261126.md):
# Helvetica, no title inside the figure, nothing below 8 pt at the final
# width of 18 cm, Blues 7, no transparency anywhere (EPS cannot carry it).
#
# OUTPUT (SaveFigureFiles(), shared with MakeFigureTree.R and MakeFigure3.R):
# PNG 600 dpi and PDF (cairo_pdf, fonts embedded) at the repo root; EPS
# (cairo_ps, fonts embedded, no rasterised parts) to data.loc() as
# <stem>_002.eps; SVG (svglite, text as text) next to it as <stem>_002.svg.
# A *_001.eps (the hand-finished copies) is never written.

suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(RColorBrewer)
  library(patchwork)})
if(!exists("LoadResultFile")) source("ResultsConfig.R")

Bars.file<-function() ResultsPath("bars")

FIG.FONT<-"Helvetica"
FIG.WIDTH<-18                         # cm, every figure
PT<-function(pt) pt/ggplot2::.pt      # font size in pt -> geom_text size

LabelsAIS.region<-
  c("Head","Face","Neck","Chest","Abdomen",
    "Spine","Upper extremities","Lower extremities","Body surface")
LabelsAIS.level<-
  c("0\nNone","1\nMinor","2\nModerate","3\nSerious",
    "4\nSevere","5\nCritical","6\nMaximal")

if(!exists("NEstring")) NEstring<-"NE"   # as TablesResults.R

###############################################################################
# Stage 1: bar proportions
###############################################################################
BuildFigureAISBars<-
  function(out.file=Bars.file(), n.workers=10){
    source("ClusterBootstrap.R")          # ExtractAnalysisState(), fit_ps_glmm
    library(parallel)
    message("extracting analysis state ...")
    ExtractAnalysisState(
      c("ListTIS.2","ListTIS.3",".years",".years.observed",".years.labels",
        "VarsBaseline.df","cov.list","formula_ps.list"))
    rm(list=intersect(c("ListTIS.0","ListTIS.1","ListTIS.2"), ls()))
    invisible(gc())
    message(sprintf("state extracted | N.impute %d | rows imp1 %s",
                    N.impute,
                    paste(sapply(ListTIS.3, function(.e) nrow(.e[[1]])),
                          collapse="/")))

    # PS -> IPW -> sIPW, the expressions of Analysis.R lines 300-318.
    .cl<-makeCluster(n.workers, setup_strategy="sequential")
    on.exit(try(stopCluster(.cl), silent=TRUE), add=TRUE)
    clusterEvalQ(.cl, {
      RhpcBLASctl::blas_set_num_threads(1)
      suppressMessages(source("ClusterBootstrap.R")); NULL})
    .PS<-list()
    for(.e in seq_along(ListTIS.3)){
      .datalist<-ListTIS.3[[.e]]; .formula<-formula_ps.list[[.e]]
      clusterExport(.cl, varlist=c(".datalist",".formula"),
                    envir=environment())
      .t<-Sys.time()
      .PS[[.e]]<-
        clusterApply(.cl, seq_len(N.impute), function(.i){
          .p<-fit_ps_glmm(data=.datalist[[.i]], formula=.formula)
          list(PS=.p$PS, convcode=attr(.p,"convcode"),
               pdHess=attr(.p,"pdHess"))})
      message(sprintf("PS era %d: %.0f s | convcode non-zero %d | pdHess all TRUE %s",
                      .e, as.numeric(difftime(Sys.time(),.t,units="secs")),
                      sum(sapply(.PS[[.e]], function(.x) .x$convcode)!=0),
                      all(sapply(.PS[[.e]], function(.x) isTRUE(.x$pdHess)))))}
    stopCluster(.cl)

    AddWeights<-
      function(.d,.ps){
        .d$PS<-.ps
        .d$IPW<-(.d$CM_Stroke=="Yes")*(1/.d$PS)+
                (.d$CM_Stroke=="No")*(1/(1-.d$PS))
        .d$sIPW<-mean(.d$CM_Stroke=="Yes")*(.d$CM_Stroke=="Yes")*.d$IPW+
                 mean(.d$CM_Stroke=="No")*(.d$CM_Stroke=="No")*.d$IPW
        .d}

    # Per era x region: the two bar weights summed within exposure x AIS.
    # BarWeights.0 = 1/m (overall), BarWeights.1 = sIPW/m (weighted), exactly
    # as Analysis.R's StackAISRows/SummariseAISBars pair defines them.
    #
    # The sum is taken PER IMPUTATION and only the small result kept. Stacking
    # the raw rows first, as StackAISRows does, would build roughly 145 million
    # rows here (2 eras x 30 imputations x 9 regions x ~540k patients); the
    # aggregate is ~14 rows per stratum. rowsum() over a pasted key is the
    # cheap equivalent of the aggregate() call.
    AggregateOne<-
      function(.d, .r){
        .ais<-as.integer(as.character(.d[[paste0("MaxAIS",.r)]]))
        .key<-paste(as.character(.d$CM_Stroke), .ais, sep="|")
        .s0<-rowsum(rep(1/N.impute, length(.key)), .key, reorder=TRUE)
        .s1<-rowsum(.d$sIPW/N.impute,              .key, reorder=TRUE)
        .k<-strsplit(rownames(.s0), "|", fixed=TRUE)
        data.frame(
          region=.r,
          CM_Stroke=vapply(.k, `[`, "", 1L),
          AIS=as.integer(vapply(.k, `[`, "", 2L)),
          BarWeights.0=as.numeric(.s0[,1]),
          BarWeights.1=as.numeric(.s1[,1]),
          stringsAsFactors=FALSE)}

    .agg<-
      do.call(
        rbind,
        lapply(seq_along(ListTIS.3), function(.e){
          do.call(rbind, lapply(seq_len(N.impute), function(.i){
            .d<-AddWeights(ListTIS.3[[.e]][[.i]], .PS[[.e]][[.i]]$PS)
            .out<-do.call(rbind, lapply(1:9, function(.r) AggregateOne(.d,.r)))
            .out$era<-.e
            .out}))})) %>%
      dplyr::group_by(era, region, CM_Stroke, AIS) %>%
      dplyr::summarise(BarWeights.0=sum(BarWeights.0),
                       BarWeights.1=sum(BarWeights.1), .groups="drop") %>%
      as.data.frame()

    # Era scopes: "1", "2" and "pooled" (both eras stacked, which is a plain
    # sum of the weights because each era already carries its own 1/m).
    FigureAISBars<-
      dplyr::bind_rows(
        .agg %>% dplyr::mutate(scope=as.character(era)),
        .agg %>% dplyr::group_by(region, CM_Stroke, AIS) %>%
          dplyr::summarise(BarWeights.0=sum(BarWeights.0),
                           BarWeights.1=sum(BarWeights.1), .groups="drop") %>%
          dplyr::mutate(scope="pooled", era=NA_integer_)) %>%
      dplyr::group_by(scope, region, CM_Stroke) %>%
      dplyr::mutate(p.overall =100*BarWeights.0/sum(BarWeights.0),
                    p.weighted=100*BarWeights.1/sum(BarWeights.1)) %>%
      dplyr::ungroup() %>%
      as.data.frame()

    # VERIFICATION, region 1 (Head), pooled, overall panel. Deliberately a
    # DIFFERENT code path from the aggregation above -- a plain table() of the
    # raw rows, accumulated over imputations and eras -- so it is a real check
    # and not a restatement.
    .cnt<-NULL
    for(.e in seq_along(ListTIS.3)){
      for(.i in seq_len(N.impute)){
        .d<-ListTIS.3[[.e]][[.i]]
        .t<-table(as.character(.d$CM_Stroke),
                  as.integer(as.character(.d$MaxAIS1)))
        .m<-as.data.frame(.t, stringsAsFactors=FALSE)
        names(.m)<-c("CM_Stroke","AIS","n")
        .m$AIS<-as.integer(.m$AIS)
        .m$w<-.m$n/N.impute
        .cnt<-if(is.null(.cnt)){.m[,c("CM_Stroke","AIS","w")]}else{
          merge(.cnt,.m[,c("CM_Stroke","AIS","w")],
                by=c("CM_Stroke","AIS"),all=TRUE) %>%
            dplyr::mutate(w=rowSums(cbind(w.x,w.y),na.rm=TRUE)) %>%
            dplyr::select(CM_Stroke,AIS,w)}}}
    .cnt<-.cnt %>% dplyr::group_by(CM_Stroke) %>%
      dplyr::mutate(p.check=100*w/sum(w)) %>% dplyr::ungroup() %>%
      as.data.frame()
    .cmp<-
      dplyr::inner_join(
        dplyr::filter(FigureAISBars, scope=="pooled", region==1L) %>%
          dplyr::select(CM_Stroke, AIS, p.overall),
        dplyr::select(.cnt, CM_Stroke, AIS, p.check),
        by=c("CM_Stroke","AIS")) %>%
      dplyr::mutate(diff=abs(p.overall-p.check))
    message(sprintf("bar-proportion check (region 1, pooled, overall): %d cells, max |diff| %.3e",
                    nrow(.cmp), max(.cmp$diff)))
    print(.cmp, digits=6)
    if(nrow(.cmp)==0||max(.cmp$diff)>1e-9){
      stop("overall bar proportions do not reproduce the raw tabulation")}

    FigureAISBarsMeta<-
      list(edit.token="TIS-FIG-AISDIST-20261009-H",
           built=format(Sys.time(),"%Y-%m-%dT%H:%M:%S%z"),
           n.impute=N.impute,
           weights="primary (untruncated) sIPW; 1/m overall, sIPW/m weighted",
           check=.cmp)
    save(FigureAISBars, FigureAISBarsMeta, file=out.file)
    message(sprintf("saved %s (%.1f KB) | %d rows",
                    basename(out.file), file.size(out.file)/1024,
                    nrow(FigureAISBars)))
    invisible(FigureAISBars)}

###############################################################################
# Stage 2: the figure
###############################################################################
# LAYOUT. The x axis is in CENTIMETRES of the final figure (0-18, no side
# margins), so every column position below is a distance on the page. One
# ggplot carries both bar panels, the group labels, the region labels and the
# two cOR columns, so nothing can drift out of register; rows are facets, one
# per region. Within a facet the y axis is in bar heights: lower (control) bar
# 0.15-1.15, gap 1.15-1.65 (half a bar, so the bar is twice the gap), upper
# (history of stroke) bar 1.65-2.65; the axis rule is at 0.
# The group labels ("Stroke", "Control") stand only left of the "Before
# weighting" bars (TIS-FIG-FINISH-20261203-A). The width they freed in the
# right block is shared equally by the two bar panels (3.80 -> 4.30 cm each),
# so both panels keep the same width; the cOR columns keep their size.
X.A     <-c(3.20, 7.50)   # "Before weighting" bars
X.B     <-c(10.70,15.00)  # "After weighting" bars
X.corA  <-9.05            # centre of the unadjusted cOR column
X.corB  <-16.60           # centre of the adjusted cOR column
X.lab.gap<-0.12           # group label right edge, this far left of the bar
X.region<-0               # left edge of the region label
X.PANEL.A<-0              # left edge of the panel letter A
X.PANEL.B<-10.70          # left edge of the panel letter B (= left end of the B bars)
X.LIM   <-c(0,FIG.WIDTH)
Y.CONTROL<-c(0.15,1.15); Y.STROKE<-c(1.65,2.65); Y.MID<-1.40
Y.LIM   <-c(0,2.72)
Y.XTITLE<- -1.22          # centre of the x-axis title, in bar heights below 0
FIG2.HEIGHT<-23           # cm
# Font sizes, pt (final size; the figure is drawn at 18 cm and not scaled).
FS<-list(panel=10, region=10, header=9, group=8, cor=8.5, axis=8,
         legend.title=8.5, legend.text=8)
FillAIS<-function() stats::setNames(RColorBrewer::brewer.pal(7,"Blues"), 0:6)
# LINES OF THE BARS (2026-12-14, second change). The segments are filled WITHOUT an outline.
# On top of the fills each bar gets one frame (a rectangle around the whole
# bar) and one vertical line at each boundary between two segments, so a
# boundary is one line, not the two edges of two neighbouring rectangles.
# (Outlining every segment, as before, put two lines side by side at each
# boundary and made the narrow segments at the right end of the Neck and Body
# surface bars look like a black block.) Frame and boundary lines are solid
# black and LWD.OUTLINE.PT wide. History of the outline: grey55 at linewidth
# 0.12 (2026-10-09), grey70 at 0.15 (2026-11-26, FigureSpec_20261126.md item
# 5), black at 0.12 = 0.26 pt around every segment (2026-12-14).
# A ggplot linewidth of 1 is 96/72 * .pt = 2.13 pt; LWD() converts from pt.
LWD<-function(pt) pt/(ggplot2::.pt*72.27/96)
COL.OUTLINE   <-"black"
LWD.OUTLINE.PT<-0.2
LWD.OUTLINE   <-LWD(LWD.OUTLINE.PT)
# Connectors between the two bars of a region: finely dashed, the same width
# as the outline. An R linetype string counts in line widths, but for lines
# thinner than lwd 1 the devices count as if the width were lwd 1: "11" is
# 0.75 pt of line and 0.75 pt of gap in the PNG, PDF and EPS (cairo) and 1 pt
# and 1 pt in the SVG (svglite) -- read from the written files. The dotted
# line used before ("13": gaps of 2.25 pt) could not be read as a line.
COL.CONNECTOR<-"black"
LTY.CONNECTOR<-"11"

# Legend key drawn like the bars: the fill, and a frame on the edge of the
# key cell itself (not inset, as ggplot's own key is). The keys touch
# (legend.key.spacing.x = 0), so the right edge of one key and the left edge
# of the next are the same line, and the strip of keys shows one frame and
# one line per boundary.
DrawKeyFullRect<-
  function(data, params, size){
    grid::rectGrob(
      gp=grid::gpar(fill=data$fill, col=COL.OUTLINE,
                    lwd=LWD.OUTLINE*ggplot2::.pt, lty="solid",
                    linejoin="mitre", lineend="butt"))}

# Cumulative percentages of one stacked bar at 0, after each AIS level 0-5,
# and at 100. Levels absent from the bar count as 0%, so both bars of a
# region always have the same 8 boundaries and every connector has a partner.
BarBoundaries<-
  function(.p){
    .pct<-stats::setNames(rep(0,7),0:6)
    .pct[as.character(.p$AIS)]<-.p$pct
    c(0,cumsum(.pct)[1:6],100)}

# cOR cells of the `main` file for one scope: rung 1 unadjusted, rung 2
# adjusted, as "est [lo, hi]" (Cell.b, 2 decimals) or "NE".
FigureAISCor<-
  function(scope){
    .rt<-get("ResultTables",envir=LoadResultFile("main"))
    dplyr::filter(.rt, pillar=="ais", era==!!scope, rung %in% c(1L,2L)) %>%
      dplyr::mutate(region=as.integer(sub("^MaxAIS","",variable)),
                    txt=ifelse(is.na(est.exp)|!estimable, NEstring,
                               Cell.b(est.exp,b.lo.exp,b.hi.exp,
                                      xdigits=2,yzdigits=2))) %>%
      dplyr::select(region, rung, txt)}

MakeFigureAIS<-
  function(scope=c("pooled","1","2")){
    scope<-match.arg(scope)
    .bars<-get("FigureAISBars",envir=LoadResultFile("bars"))
    .b<-dplyr::filter(.bars, scope==!!scope)
    if(nrow(.b)==0){stop("no bar rows for scope ", scope)}
    .cor<-FigureAISCor(scope)
    if(nrow(.cor)!=18){stop("expected 18 cOR cells for scope ",scope,
                            ", found ",nrow(.cor))}
    .regions<-sort(unique(.b$region))
    .panels<-list(overall =list(x=X.A, col="p.overall"),
                  weighted=list(x=X.B, col="p.weighted"))
    .ybar<-function(.s) if(.s=="Yes") Y.STROKE else Y.CONTROL

    # --- bar segments ----------------------------------------------------
    .seg<-do.call(rbind, lapply(names(.panels), function(.pn){
      .x<-.panels[[.pn]]$x; .w<-diff(.x)
      .d<-.b[order(.b$region,.b$CM_Stroke,.b$AIS),]
      .d$pct<-.d[[.panels[[.pn]]$col]]
      .d<-.d %>% dplyr::group_by(region, CM_Stroke) %>%
        dplyr::mutate(cum=cumsum(pct), start=cum-pct) %>%
        dplyr::ungroup() %>% as.data.frame()
      data.frame(region=.d$region, AIS=.d$AIS,
                 xmin=.x[1]+.w*.d$start/100, xmax=.x[1]+.w*.d$cum/100,
                 ymin=sapply(.d$CM_Stroke,function(.s) .ybar(.s)[1]),
                 ymax=sapply(.d$CM_Stroke,function(.s) .ybar(.s)[2]))}))

    # --- lines of the bars: one frame per bar, one line per boundary ------
    # A boundary is the right end of a segment that is not the right end of
    # the bar; segments of zero width share their boundary with a neighbour,
    # and unique() keeps it once.
    .frame<-do.call(rbind, lapply(names(.panels), function(.pn){
      .x<-.panels[[.pn]]$x
      rbind(data.frame(region=.regions, xmin=.x[1], xmax=.x[2],
                       ymin=Y.CONTROL[1], ymax=Y.CONTROL[2]),
            data.frame(region=.regions, xmin=.x[1], xmax=.x[2],
                       ymin=Y.STROKE[1], ymax=Y.STROKE[2]))}))
    .bnd<-unique(data.frame(region=.seg$region, x=round(.seg$xmax,6),
                            ymin=.seg$ymin, ymax=.seg$ymax))
    .ends<-round(c(X.A,X.B),6)
    .bnd<-.bnd[!(.bnd$x %in% .ends),]

    # --- dashed connectors at every shared boundary, incl. 0 and 100 -----
    .con<-do.call(rbind, lapply(names(.panels), function(.pn){
      .x<-.panels[[.pn]]$x; .w<-diff(.x)
      do.call(rbind, lapply(.regions, function(.r){
        .d<-dplyr::filter(.b, region==.r)
        .d$pct<-.d[[.panels[[.pn]]$col]]
        .s<-BarBoundaries(dplyr::filter(.d, CM_Stroke=="Yes"))
        .c<-BarBoundaries(dplyr::filter(.d, CM_Stroke=="No"))
        data.frame(region=.r,
                   x=.x[1]+.w*.s/100, xend=.x[1]+.w*.c/100,
                   y=Y.STROKE[1], yend=Y.CONTROL[2])}))}))

    # --- text: group labels (left block only), region label, cOR --------
    .grp<-expand.grid(region=.regions, CM_Stroke=c("Yes","No"),
                      x=X.A[1]-X.lab.gap, stringsAsFactors=FALSE)
    .grp$y<-ifelse(.grp$CM_Stroke=="Yes",mean(Y.STROKE),mean(Y.CONTROL))
    .grp$label<-ifelse(.grp$CM_Stroke=="Yes","Stroke","Control")
    .reg<-data.frame(region=.regions, x=X.region, y=Y.MID,
                     label=LabelsAIS.region[.regions])
    # x-axis title under the two bottom panels only (K3). Drawn below the
    # tick labels of the last region (clip is off); the legend margin makes
    # room for it.
    .xtitle<-data.frame(region=max(.regions), x=c(mean(X.A),mean(X.B)),
                        y=Y.XTITLE, label="Patients, %")
    .corTxt<-dplyr::mutate(.cor, x=ifelse(rung==1L,X.corA,X.corB), y=Y.MID)

    # --- axis rule under each panel; ticks every 10, numbers every 20 ----
    .axis<-expand.grid(region=.regions, panel=1:2)
    .axis$x   <-ifelse(.axis$panel==1, X.A[1], X.B[1])
    .axis$xend<-ifelse(.axis$panel==1, X.A[2], X.B[2])
    .tick.pct<-seq(0,100,by=10)
    .breaks<-c(X.A[1]+diff(X.A)*.tick.pct/100, X.B[1]+diff(X.B)*.tick.pct/100)
    .labels<-rep(ifelse(.tick.pct%%20==0, as.character(.tick.pct), ""), 2)

    .main<-
      ggplot()+
      geom_segment(data=.axis, aes(x=x,xend=xend,y=0,yend=0),
                   linewidth=0.2, colour="black", lineend="butt")+
      geom_segment(data=.con, aes(x=x,xend=xend,y=y,yend=yend),
                   linetype=LTY.CONNECTOR, linewidth=LWD.OUTLINE,
                   colour=COL.CONNECTOR, lineend="butt")+
      geom_rect(data=.seg,
                aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,
                    fill=factor(AIS,levels=0:6)),
                colour=NA, key_glyph=DrawKeyFullRect)+
      geom_segment(data=.bnd, aes(x=x,xend=x,y=ymin,yend=ymax),
                   colour=COL.OUTLINE, linewidth=LWD.OUTLINE,
                   linetype="solid", lineend="butt")+
      geom_rect(data=.frame,
                aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax),
                fill=NA, colour=COL.OUTLINE, linewidth=LWD.OUTLINE,
                linetype="solid", linejoin="mitre")+
      geom_text(data=.grp, aes(x=x,y=y,label=label), hjust=1,
                size=PT(FS$group), lineheight=0.9, family=FIG.FONT)+
      geom_text(data=.reg, aes(x=x,y=y,label=label), hjust=0,
                size=PT(FS$region), lineheight=0.95, family=FIG.FONT)+
      geom_text(data=.corTxt, aes(x=x,y=y,label=txt), hjust=0.5,
                size=PT(FS$cor), family=FIG.FONT)+
      geom_text(data=.xtitle, aes(x=x,y=y,label=label), hjust=0.5, vjust=0.5,
                size=PT(FS$axis), family=FIG.FONT)+
      scale_fill_manual(values=FillAIS(), breaks=as.character(0:6),
                        labels=LabelsAIS.level, drop=FALSE,
                        name="Maximum\nAIS score")+
      scale_x_continuous(limits=X.LIM, breaks=.breaks, labels=.labels,
                         expand=c(0,0))+
      # oob_keep: the x-axis title lies below the y limits and must not be
      # censored by the scale.
      scale_y_continuous(limits=Y.LIM, expand=c(0,0), oob=scales::oob_keep)+
      # free_x only so that every region carries its own axis; the limits
      # are fixed, so all facets share one x scale.
      facet_wrap(~region, ncol=1, scales="free_x")+
      coord_cartesian(clip="off")+
      guides(fill=guide_legend(
        nrow=1, label.position="top", title.position="left",
        title.vjust=0.5, label.hjust=0.5,
        keywidth=grid::unit(1.30,"cm"), keyheight=grid::unit(0.42,"cm")))+
      theme_void(base_size=FS$axis, base_family=FIG.FONT)+
      theme(
        strip.text         =element_blank(),
        axis.text.x        =element_text(size=FS$axis, colour="black",
                                         margin=margin(t=1.5)),
        axis.ticks.x       =element_line(linewidth=0.2, colour="black"),
        axis.ticks.length.x=grid::unit(2,"pt"),
        panel.spacing.y    =grid::unit(13,"pt"),
        plot.margin        =margin(0,0,2,0),
        legend.position    ="bottom",
        legend.title       =element_text(size=FS$legend.title, hjust=0,
                                         lineheight=0.95,
                                         margin=margin(r=8)),
        legend.text        =element_text(size=FS$legend.text, lineheight=0.95,
                                         margin=margin(b=1.5)),
        legend.key.spacing.x=grid::unit(0,"pt"),
        legend.margin      =margin(t=24),
        plot.background    =element_rect(fill="white", colour=NA))

    # --- column headers, same x scale so they cannot drift ---------------
    # Panel letters instead of panel titles (AHA figure guidelines,
    # 2026-12-10): A = before weighting, B = after weighting; the legend of
    # the figure says so. Each letter stands at the top left of its panel.
    .head<-data.frame(
      x=c(X.corA, X.corB),
      label=c("Unadjusted cOR\n[95% CI]","Adjusted cOR\n[95% CI]"))
    .letters<-data.frame(x=c(X.PANEL.A, X.PANEL.B), label=c("A","B"))
    .header<-
      ggplot(.head, aes(x=x, y=0, label=label))+
      geom_text(size=PT(FS$header), vjust=0.5, lineheight=0.95,
                family=FIG.FONT)+
      geom_text(data=.letters, size=PT(FS$panel), hjust=0, vjust=0.5,
                fontface="bold", family=FIG.FONT)+
      scale_x_continuous(limits=X.LIM, expand=c(0,0))+
      scale_y_continuous(limits=c(-1,1), expand=c(0,0))+
      coord_cartesian(clip="off")+
      theme_void(base_family=FIG.FONT)+
      theme(plot.margin=margin(2,0,0,0),
            plot.background=element_rect(fill="white", colour=NA))

    # No title or subtitle inside the figure (the legend text carries them).
    (.header/.main)+
      patchwork::plot_layout(heights=grid::unit(c(0.95,1),c("cm","null")))+
      patchwork::plot_annotation(
        theme=theme(plot.background=element_rect(fill="white", colour=NA)))}

###############################################################################
# Writing the files (shared by MakeFigureTree.R and MakeFigure3.R)
###############################################################################
# PNG (600 dpi, cairo) and PDF (cairo_pdf, fonts embedded) at the repo root;
# EPS (cairo_ps, fonts embedded) to data.loc() as <stem>_002.eps. No figure
# uses transparency, so cairo_ps writes everything as vectors (it rasterises
# only translucent content); CheckEPSVector() confirms it.
# eps.stem names the EPS when it differs from the repo stem (Figure 1 keeps
# its repo name ..._Tree_001.png/.pdf; its EPS is ..._Tree_002.eps).
#
# SVG (svglite) next to the EPS in data.loc() as <stem>_002.svg, for Adobe
# Illustrator (TIS-FIG-FINISH-20261203-A). The cairo_ps EPS of Figures 1 and 3
# carry two font subsets both named /Helvetica (Type 42), and Illustrator
# showed most of their text as empty boxes. svglite writes every string as a
# <text> element in font-family Helvetica (no embedded glyphs, no raster), so
# Illustrator sets it in its own Helvetica. CheckFigureSVG() checks the file.
# THE PDF IS CHECKED AGAINST THE PNG (2026-12-10). On the macOS computer the
# cairo_pdf device now and then writes a PDF with wrong text metrics from a
# plot whose PNG, EPS and SVG are right (multi-line labels shifted down in
# Figure 1; the bar panels of a Figure 2-type figure collapsed to zero
# height). The same code and data gave 1 such file in 12; the fault was not
# traced further than the device. FigurePDFDiff() renders the PDF with
# pdftoppm (poppler) at PDF.CHECK.DPI, averages it and the PNG over the same
# blocks of about 6 x 6 points and returns the mean and the 99th percentile
# of the absolute grey-level difference (0-1). The rendering is at 300 dpi
# since 2026-12-14: at 72 dpi poppler draws a hairline one pixel (1 pt) wide,
# and the thin black bar outlines then made a right PDF differ from its PNG
# (mean 0.038). At 300 dpi right files measured: mean <= 0.014, 99th
# percentile <= 0.16; the wrong file: mean 0.054, 99th percentile 0.38.
# SaveFigureFiles() rewrites the PDF until it passes and stops if it
# does not within PDF.MAX.TRIES; without pdftoppm it stops as well, because
# an unchecked PDF must not be taken for a checked one.
PDF.MAX.DIFF<-c(mean=0.03, q99=0.26)
PDF.MAX.TRIES<-5
PDF.CHECK.DPI<-300
FigurePDFDiff<-
  function(pdf, png){
    if(Sys.which("pdftoppm")==""){
      stop("pdftoppm (poppler) not found: the PDF cannot be checked: ", pdf)}
    .gray<-function(a){
      if(length(dim(a))==3) a<-0.299*a[,,1]+0.587*a[,,2]+0.114*a[,,3]
      a}
    .block<-function(g, nr, nc){
      .r<-cut(seq_len(nrow(g)), nr, labels=FALSE)
      .c<-cut(seq_len(ncol(g)), nc, labels=FALSE)
      .s<-t(rowsum(t(rowsum(g, .r)), .c))
      .s/outer(tabulate(.r, nr), tabulate(.c, nc))}
    .t<-tempfile()
    on.exit(unlink(paste0(.t, ".png")))
    system2("pdftoppm", c("-r",PDF.CHECK.DPI,"-png","-singlefile",
                          shQuote(path.expand(pdf)), shQuote(.t)))
    .a<-.gray(png::readPNG(paste0(.t, ".png")))
    .b<-.gray(png::readPNG(png))
    .nr<-round(nrow(.a)/PDF.CHECK.DPI*72/6)   # blocks of about 6 x 6 points
    .nc<-round(ncol(.a)/PDF.CHECK.DPI*72/6)
    .d<-abs(.block(.a, .nr, .nc)-.block(.b, .nr, .nc))
    c(mean=mean(.d), q99=unname(stats::quantile(.d, 0.99)))}

SaveFigureFiles<-
  function(plot, stem, width=FIG.WIDTH, height, eps.stem=stem){
    .eps<-paste0(data.loc(), eps.stem, "_002.eps")
    .svg<-paste0(data.loc(), eps.stem, "_002.svg")
    if(grepl("_001\\.eps$", .eps)) stop("refusing to write a *_001.eps: ", .eps)
    ggsave(paste0(stem,".png"), plot, width=width, height=height, units="cm",
           dpi=600, bg="white", device=grDevices::png, type="cairo")
    for(.try in seq_len(PDF.MAX.TRIES)){
      ggsave(paste0(stem,".pdf"), plot, width=width, height=height, units="cm",
             bg="white", device=grDevices::cairo_pdf)
      .diff<-FigurePDFDiff(paste0(stem,".pdf"), paste0(stem,".png"))
      .ok<-all(.diff<=PDF.MAX.DIFF)
      message(sprintf("%s.pdf vs .png: mean %.4f, 99th percentile %.4f -> %s (try %d)",
                      stem, .diff[["mean"]], .diff[["q99"]],
                      if(.ok) "same picture" else "DIFFERENT, rewriting", .try))
      if(.ok) break}
    if(!.ok) stop("the PDF does not match the PNG after ", PDF.MAX.TRIES,
                  " tries: ", stem, ".pdf")
    ggsave(.eps, plot, width=width, height=height, units="cm", bg="white",
           device=grDevices::cairo_ps, onefile=FALSE, fallback_resolution=600)
    ggsave(.svg, plot, width=width, height=height, units="cm", bg="white",
           device=svglite::svglite,
           system_fonts=list(sans=FIG.FONT, serif=FIG.FONT, mono=FIG.FONT))
    message(sprintf("wrote %s.png / .pdf (%g x %g cm), %s and %s",
                    stem, width, height, .eps, .svg))
    invisible(plot)}

# Checks of one SVG: number of <text> elements, no embedded raster (<image>
# or a data:image URI), the font families used, and whether >= and the en
# dash are present as characters (UTF-8 or numeric entity).
CheckFigureSVG<-
  function(file){
    .x<-paste(readLines(file, warn=FALSE, encoding="UTF-8"), collapse="\n")
    .n<-function(p) lengths(regmatches(.x, gregexpr(p, .x, perl=TRUE)))
    .fam<-unique(unlist(regmatches(.x, gregexpr("font-family: ?\"?[^;\"']+", .x,
                                                perl=TRUE))))
    list(file=file, n.text=.n("<text[ >]"),
         raster=.n("<image[ >]|data:image")>0,
         families=sub("font-family: ?\"?","",.fam),
         bold=.n("font-weight: ?bold"),
         ge=.n("\u2265|&#8805;|&#x2265;"), endash=.n("\u2013|&#8211;|&#x2013;"))}

# TRUE when an EPS contains no raster image, i.e. cairo_ps wrote it entirely
# as vectors. Only the body after %%EndProlog is scanned: cairo's prolog
# always DEFINES /cairo_image and /cairo_imagemask, whether or not they are
# used.
CheckEPSVector<-
  function(file){
    .x<-readLines(file, warn=FALSE)
    .x<-.x[-seq_len(max(grep("^%%EndProlog", .x, useBytes=TRUE), 0))]
    !any(grepl(paste0("cairo_image|cairo_imagemask|/ImageType|",
                      "(^|[[:space:]])(image|imagemask|colorimage)([[:space:]]|$)"),
               .x, useBytes=TRUE))}

SaveFigureAIS<-
  function(scope, stem){
    SaveFigureFiles(MakeFigureAIS(scope), stem, height=FIG2.HEIGHT)}

# Direct execution builds the bars if they are missing, then all three figures.
if(any(grepl("^--file=.*MakeFigureAIS\\.R$", commandArgs(trailingOnly=FALSE)))){
  if(!file.exists(Bars.file())) BuildFigureAISBars()
  SaveFigureAIS("pooled","Figure_AISDist")
  SaveFigureAIS("1","FigureS_AISDist_Era1")
  SaveFigureAIS("2","FigureS_AISDist_Era2")}
