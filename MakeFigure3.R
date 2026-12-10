# MakeFigure3.R (TraumaInStroke)
# EDIT-TOKEN: TIS-FIG3-SPLIT-20261203-A (previous: TIS-MS-DRAFT1-20261202-A)
#
# Two figures, each 18 cm wide (the former Figure3_Exploratory, split):
#
#   Figure3_LowerExtremitySites (manuscript Figure 3; former panel A)
#            E4, pooled: forest plot of the adjusted RR by lower-extremity
#            site (femur any site, pelvis and acetabulum, lower leg, other,
#            unknown site), with an "RR [95% CI]" column. No panel letter.
#   FigureS4_AgeEffects (Supplemental Figure S4; former panel B)
#            E2, pooled: adjusted RR at ages 50-85 years (5-year grid of the
#            marginal structural model) for ground-level fall, cranial
#            surgery and femur injury, three panels side by side with ONE
#            common y scale; line and points for the estimate, an OPAQUE
#            light-blue band for the 95% CI (no transparency: EPS cannot
#            carry it). Panel letters A, B, C above the panels, no panel
#            titles (the legend names the panels); y title on the left
#            panel only.
#
# Axes: log risk-ratio scale; limits = the smallest range on the ladder
# containing every 95% CI shown in that figure (and 1, where the dashed
# reference line is drawn); ticks only at ladder values inside it. Ladder
# 0.5/0.75/1/1.5/2 for Figure 3, 0.5/0.75/1/1.5/2/3 for Figure S4.
#
# Every number comes from the final exploratory files named in ResultsConfig.R
# (E2/E4: bootpost_20261203 tables; values read through ExplCell() of
# TablesExploratory.R, which applies the D2/D3 estimability rule). Intervals
# are facility-cluster bootstrap percentile intervals; the pooled values are
# the common-effect combination of the two datasets with fixed weights from
# the bootstrap variances (TIS-POOL-BOOTW-20261203-A), as in the
# supplemental tables.
#
# Site contents (functions_expl.R LECategory, checked against the AIS 2005
# Update 2008 lower-extremity chapter and its AIS98 crosswalk, 2026-12-02):
#   lower_leg = tibia (proximal incl. plateau, shaft, distal incl. medial
#               malleolus and pilon) + fibula (incl. lateral malleolus,
#               bimalleolar and trimalleolar fractures) + leg fracture NFS;
#   other     = patella, foot (talus, calcaneus, midfoot, metatarsals, toes),
#               joints/ligaments, soft tissue, vessels, nerves, amputation and
#               crush, and all other 8xxxxx codes.
#
# The combined Figure3_Exploratory and the earlier candidate designs
# (Figure3A_AgeCurves, Figure3B_LowerExtremitySites) are superseded; their
# output files are kept but no longer written by this script.
#
# Output through SaveFigureFiles() (MakeFigureAIS.R): PNG 600 dpi and PDF
# (cairo_pdf) at the repo root, EPS (cairo_ps) and SVG (svglite) to data.loc()
# as _002.eps / _002.svg; Helvetica, nothing below 8 pt.

suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)})
source("BeforeAnalysis.R")     # data.loc(), Cell.b(), foround()
source("ResultsConfig.R")
source("TablesResults.R")      # NEstring; sources TablesExploratory.R
source("MakeFigureAIS.R")      # FIG.FONT, FIG.WIDTH, PT(), SaveFigureFiles()

BLUE.DARK <-RColorBrewer::brewer.pal(7,"Blues")[7]   # line, points
BLUE.LIGHT<-RColorBrewer::brewer.pal(7,"Blues")[2]   # opaque CI band
FS3<-list(tag=10, title=8.5, axis.title=8.5, axis.text=8, text=8)
LWD3<-list(axis=0.25, ref=0.3, ci=0.45, line=0.5)
RR.LADDER.SITES<-c(0.5,0.75,1,1.5,2)
RR.LADDER.AGE  <-c(0.5,0.75,1,1.5,2,3)

# One estimable E-table cell (RR) as numbers.
Fig3Cell<-
  function(variant,variable,scale="RR",age=NA){
    .r<-ExplCell(variant,variable,scale,era="pooled",age=age)
    if(!ExplEstimable(.r)){
      return(data.frame(est=NA_real_,lo=NA_real_,hi=NA_real_))}
    data.frame(est=.r$pe, lo=.r$b.lo, hi=.r$b.hi)}

Fig3Theme<-
  function(){
    theme_classic(base_size=FS3$axis.text, base_family=FIG.FONT)+
      theme(axis.text       =element_text(size=FS3$axis.text, colour="black"),
            axis.title      =element_text(size=FS3$axis.title, colour="black"),
            axis.title.y    =element_text(margin=margin(r=5)),
            axis.line       =element_line(linewidth=LWD3$axis, colour="black"),
            axis.ticks      =element_line(linewidth=LWD3$axis, colour="black"),
            axis.ticks.length=unit(1.5,"mm"),
            plot.title      =element_text(size=FS3$title, hjust=0.5,
                                          margin=margin(b=3)),
            plot.tag        =element_text(size=FS3$tag, face="bold",
                                          family=FIG.FONT, hjust=0, vjust=1),
            plot.tag.position=c(0,1),
            plot.background =element_rect(fill="white", colour=NA),
            panel.background=element_rect(fill="white", colour=NA))}

###############################################################################
# Data
###############################################################################
# Site keys and labels: E4SiteLabel of TablesExploratory.R, the one site
# classification used by Figure 3 and Table S15 alike (TIS-MS-REVISE3-20261205-A).
FIG3.SITES<-E4SiteLabel
FIG3.AGE<-
  list(list(var="SI_Fall",              title="Ground-level fall"),
       list(var="OP_AnyCranialSurgery", title="Cranial surgery"),
       list(var="femur_any",            title="Femur injury"))

Figure3SiteData<-
  function(){
    .d<-do.call(rbind, lapply(names(FIG3.SITES), function(.s)
      cbind(data.frame(site=.s, label=FIG3.SITES[[.s]]), Fig3Cell("E4", .s))))
    .d$txt<-ifelse(is.na(.d$est), NEstring,
                   Cell.b(.d$est, .d$lo, .d$hi, xdigits=2, yzdigits=2))
    .d$row<-rev(seq_len(nrow(.d)))   # first site on top
    .d}

Figure3AgeData<-
  function(ages=E2Ages){
    do.call(rbind, lapply(FIG3.AGE, function(.p){
      do.call(rbind, lapply(ages, function(.a)
        cbind(data.frame(panel=.p$title, var=.p$var, age=.a),
              Fig3Cell("E2", .p$var, age=.a))))}))}

# The RR scale of one figure: smallest ladder range containing every CI
# shown and 1 (the reference line).
Figure3Scale<-
  function(lo,hi,ladder){
    .x<-c(lo,hi,1)
    .x<-.x[is.finite(.x)]
    if(min(.x)<min(ladder)||max(.x)>max(ladder)){
      stop("an interval falls outside the RR ladder ",
           paste(range(.x),collapse="-"))}
    .lim<-c(max(ladder[ladder<=min(.x)]), min(ladder[ladder>=max(.x)]))
    list(limits=.lim, breaks=ladder[ladder>=.lim[1]&ladder<=.lim[2]],
         data.range=range(.x))}

###############################################################################
# Panels
###############################################################################
MakeFigure3Sites<-
  function(.d, .sc){
    .ok<-.d[!is.na(.d$est),]
    .ylim<-c(0.5, nrow(.d)+1.2)   # top part holds the column header
    .forest<-
      ggplot(.ok, aes(y=row))+
      annotate("segment", x=1, xend=1, y=0.5, yend=nrow(.d)+0.5,
               linetype="dashed", linewidth=LWD3$ref, colour="grey30")+
      geom_errorbar(aes(xmin=lo, xmax=hi), width=0, linewidth=LWD3$ci,
                    colour=BLUE.DARK, orientation="y")+
      geom_point(aes(x=est), shape=15, size=1.8, colour=BLUE.DARK)+
      scale_x_log10(breaks=.sc$breaks, labels=function(x) foround(x,2),
                    limits=.sc$limits, expand=expansion(mult=0.02))+
      scale_y_continuous(breaks=.d$row, labels=.d$label,
                         limits=.ylim, expand=c(0,0))+
      labs(x="Risk ratio (log scale)", y=NULL)+
      Fig3Theme()+
      theme(axis.line.y=element_blank(), axis.ticks.y=element_blank(),
            axis.text.y=element_text(size=FS3$text, hjust=0, colour="black"))
    .table<-
      ggplot(.d, aes(y=row, x=0, label=txt))+
      geom_text(size=PT(FS3$text), hjust=0.5, family=FIG.FONT)+
      annotate("text", x=0, y=nrow(.d)+0.7, label="RR [95% CI]",
               size=PT(FS3$text), family=FIG.FONT, vjust=0)+
      scale_y_continuous(limits=.ylim, expand=c(0,0))+
      scale_x_continuous(limits=c(-1,1), expand=c(0,0))+
      coord_cartesian(clip="off")+
      theme_void(base_family=FIG.FONT)+
      theme(plot.background=element_rect(fill="white", colour=NA))
    (.forest|.table)+patchwork::plot_layout(widths=c(3,1.2))}

MakeFigure3Age<-
  function(.d, .sc){
    if(anyNA(.d$est)) warning("Figure 3B: not-estimable cells dropped: ",
                              paste(.d$panel[is.na(.d$est)], .d$age[is.na(.d$est)],
                                    collapse="; "))
    .d<-.d[!is.na(.d$est),]
    .plots<-lapply(seq_along(FIG3.AGE), function(.i){
      .p<-FIG3.AGE[[.i]]
      .g<-ggplot(.d[.d$var==.p$var,], aes(x=age))+
        geom_hline(yintercept=1, linetype="dashed", linewidth=LWD3$ref,
                   colour="grey30")+
        geom_ribbon(aes(ymin=lo, ymax=hi), fill=BLUE.LIGHT, colour=NA)+
        geom_line(aes(y=est), colour=BLUE.DARK, linewidth=LWD3$line)+
        geom_point(aes(y=est), colour=BLUE.DARK, size=1.1)+
        scale_x_continuous(breaks=seq(50,85,by=5), limits=c(50,85),
                           expand=expansion(add=1.5))+
        scale_y_log10(breaks=.sc$breaks, labels=function(x) foround(x,2),
                      limits=.sc$limits, expand=expansion(mult=0.02))+
        # Panel letters instead of panel titles (AHA figure guidelines,
        # 2026-12-10); the legend of the figure names the panels.
        # The letter is the plot title, bold, flush left above the panel.
        labs(title=LETTERS[.i], x="Age (years)",
             y=if(.i==1) "Risk ratio (log scale)" else NULL)+
        Fig3Theme()+
        theme(plot.title=element_text(size=FS3$tag, face="bold", hjust=0,
                                      margin=margin(b=4)),
              plot.title.position="plot")
      .g})
    patchwork::wrap_plots(.plots, nrow=1)}

FIG3.HEIGHT <-6.0    # cm, Figure 3 (sites)
FIGS4.HEIGHT<-6.6    # cm, Figure S4 (age)
FIG3.MARGIN<-theme(plot.margin=margin(4,6,3,4))

MakeFigure3LowerExtremitySites<-
  function(.d=Figure3SiteData()){
    .sc<-Figure3Scale(.d$lo,.d$hi,RR.LADDER.SITES)
    MakeFigure3Sites(.d,.sc)&FIG3.MARGIN}

MakeFigureS4AgeEffects<-
  function(.d=Figure3AgeData()){
    .sc<-Figure3Scale(.d$lo,.d$hi,RR.LADDER.AGE)
    MakeFigure3Age(.d,.sc)&FIG3.MARGIN}

if(any(grepl("^--file=.*MakeFigure3\\.R$", commandArgs(trailingOnly=FALSE)))){
  .s<-Figure3SiteData(); .a<-Figure3AgeData()
  SaveFigureFiles(MakeFigure3LowerExtremitySites(.s), "Figure3_LowerExtremitySites",
                  height=FIG3.HEIGHT)
  SaveFigureFiles(MakeFigureS4AgeEffects(.a), "FigureS4_AgeEffects",
                  height=FIGS4.HEIGHT)
  .sc1<-Figure3Scale(.s$lo,.s$hi,RR.LADDER.SITES)
  .sc2<-Figure3Scale(.a$lo,.a$hi,RR.LADDER.AGE)
  cat("Figure 3 RR axis: limits", .sc1$limits, "| ticks", .sc1$breaks,
      "| data range", signif(.sc1$data.range,4), "\n")
  cat("Figure S4 RR axis: limits", .sc2$limits, "| ticks", .sc2$breaks,
      "| data range", signif(.sc2$data.range,4), "\n")
  print(.s[,c("label","est","lo","hi","txt")], digits=4)
  print(.a, digits=4)}
