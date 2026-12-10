# MakeFigureDAG.R (TraumaInStroke)
# EDIT-TOKEN: TIS-MS-DRAFT1-20261202-A
#
# Supplemental Figure: directed acyclic graph (DAG) of the assumed causal
# structure (Draft1_Completion_20261202.md, T14). ggplot2 only, black and
# white, Helvetica, nothing below 8 pt, 18 cm wide.
#
# Nodes: the five covariates (age, sex, preinjury comorbidities other than
# stroke, year of injury, treating hospital) in one box; preinjury stroke;
# mechanism of injury -> anatomical distribution and severity -> surgery and
# other treatment -> in-hospital outcomes (the downstream block, dashed
# outline); registration in the JTDB, drawn boxed (conditioned on).
# Arrows: covariates -> preinjury stroke; covariates -> the downstream block
# (one bundled arrow, standing for an arrow to each of its four nodes);
# preinjury stroke -> mechanism -> distribution/severity -> treatment ->
# outcomes; direct arrows preinjury stroke -> distribution/severity,
# -> treatment, -> outcomes; distribution/severity -> registration.
#
# Output through SaveFigureFiles() (MakeFigureAIS.R): FigureS_DAG.png (600 dpi)
# and .pdf (cairo_pdf) at the repo root, FigureS_DAG_002.eps (cairo_ps) in
# data.loc().

suppressMessages({library(ggplot2)})
if(!exists("data.loc")) source("BeforeAnalysis.R")
if(!exists("SaveFigureFiles")) source("MakeFigureAIS.R")   # FIG.FONT, PT()

DAG.FS<-8.5           # pt, node labels
DAG.LWD<-0.4          # mm-ish ggplot linewidth for arrows and boxes
DAG.ARROW<-grid::arrow(length=unit(1.6,"mm"), type="closed", angle=22)

# Node centres (x, y in cm on an 18 x 10 canvas) and half-sizes for arrow ends.
DAG.NODES<-
  data.frame(
    id   =c("stroke","mech","sev","trt","out","reg"),
    label=c("History of\nstroke","Mechanism\nof injury",
            "Anatomical distribution\nand severity of injury",
            "Surgery and\nother treatment","In-hospital\noutcomes",
            "Registration\nin the JTDB"),
    x    =c(1.7, 5.3, 9.0, 12.7, 16.1, 9.0),
    y    =c(4.3, 4.3, 4.3, 4.3, 4.3, 0.9),
    hw   =c(0.95,1.05,1.85,1.35,1.05,1.15),   # half width
    hh   =c(0.45,0.45,0.45,0.45,0.45,0.45))   # half height
DAG.COV<-list(x=9, y=8.9, hw=8.6, hh=0.6,
              label=paste("Age, sex, preinjury comorbidities other than stroke,",
                          "year of injury, and treating hospital"))
DAG.BLOCK<-list(xmin=3.55, xmax=17.55, ymin=3.45, ymax=7.45)

DagNode<-function(id) DAG.NODES[DAG.NODES$id==id,]

MakeFigureDAG<-
  function(){
    .n<-DAG.NODES
    # Chain arrows, edge to edge.
    .chain<-data.frame(from=c("stroke","mech","sev","trt"),
                       to  =c("mech","sev","trt","out"))
    .chain$x<-sapply(.chain$from,function(i) DagNode(i)$x+DagNode(i)$hw+0.08)
    .chain$xend<-sapply(.chain$to,function(i) DagNode(i)$x-DagNode(i)$hw-0.08)
    .chain$y<-.chain$yend<-4.3
    # Direct arrows from preinjury stroke, arcing over the chain.
    .s<-DagNode("stroke")
    # Separate start points along the top of the node, nearest target from
    # the rightmost point, so the three arcs nest without crossing.
    .direct<-do.call(rbind,Map(function(i,dx){
      .t<-DagNode(i)
      data.frame(x=.s$x+dx, y=.s$y+.s$hh+0.08, xend=.t$x, yend=.t$y+.t$hh+0.08)},
      c("sev","trt","out"),c(0.95,0.6,0.25)))
    .curv<-c(-0.30,-0.30,-0.30)
    .g<-ggplot()+
      # Covariate box and downstream block.
      annotate("rect", xmin=DAG.COV$x-DAG.COV$hw, xmax=DAG.COV$x+DAG.COV$hw,
               ymin=DAG.COV$y-DAG.COV$hh, ymax=DAG.COV$y+DAG.COV$hh,
               fill="white", colour="black", linewidth=DAG.LWD)+
      annotate("text", x=DAG.COV$x, y=DAG.COV$y, label=DAG.COV$label,
               size=PT(DAG.FS), family=FIG.FONT)+
      annotate("rect", xmin=DAG.BLOCK$xmin, xmax=DAG.BLOCK$xmax,
               ymin=DAG.BLOCK$ymin, ymax=DAG.BLOCK$ymax,
               fill=NA, colour="black", linewidth=DAG.LWD*0.8, linetype="dashed")+
      # Covariates -> preinjury stroke; covariates -> downstream block.
      annotate("segment", x=.s$x-0.3, xend=.s$x-0.3, y=DAG.COV$y-DAG.COV$hh,
               yend=.s$y+.s$hh+0.1, linewidth=DAG.LWD, arrow=DAG.ARROW)+
      annotate("segment", x=10.8, xend=10.8, y=DAG.COV$y-DAG.COV$hh,
               yend=DAG.BLOCK$ymax, linewidth=DAG.LWD, arrow=DAG.ARROW)+
      geom_segment(data=.chain, aes(x=x, y=y, xend=xend, yend=yend),
                   linewidth=DAG.LWD, arrow=DAG.ARROW)
    for(.i in seq_len(nrow(.direct))){
      .g<-.g+geom_curve(data=.direct[.i,], aes(x=x, y=y, xend=xend, yend=yend),
                        curvature=.curv[.i], angle=90, ncp=10,
                        linewidth=DAG.LWD, arrow=DAG.ARROW)}
    .r<-DagNode("reg"); .v<-DagNode("sev")
    .g+
      # Distribution/severity -> registration (boxed: conditioned on).
      annotate("segment", x=.v$x, xend=.r$x, y=.v$y-.v$hh-0.05,
               yend=.r$y+.r$hh+0.1, linewidth=DAG.LWD, arrow=DAG.ARROW)+
      annotate("rect", xmin=.r$x-.r$hw, xmax=.r$x+.r$hw,
               ymin=.r$y-.r$hh, ymax=.r$y+.r$hh,
               fill="white", colour="black", linewidth=DAG.LWD)+
      geom_text(data=.n, aes(x=x, y=y, label=label), size=PT(DAG.FS),
                family=FIG.FONT, lineheight=0.9)+
      scale_x_continuous(limits=c(0,18), expand=c(0,0))+
      scale_y_continuous(limits=c(0,9.8), expand=c(0,0))+
      coord_fixed(clip="off")+
      theme_void(base_family=FIG.FONT)+
      theme(plot.background=element_rect(fill="white", colour=NA),
            plot.margin=margin(2,2,2,2))}

FIGDAG.HEIGHT<-9.8   # cm (coord_fixed on an 18 x 9.8 canvas)

if(any(grepl("^--file=.*MakeFigureDAG\\.R$", commandArgs(trailingOnly=FALSE)))){
  SaveFigureFiles(MakeFigureDAG(), "FigureS_DAG", height=FIGDAG.HEIGHT)}
