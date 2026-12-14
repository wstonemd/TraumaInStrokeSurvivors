# MakeFigureDAG.R (TraumaInStroke)
# EDIT-TOKEN: TIS-MS-DRAFT1-20261202-A; redrawn 2026-12-14 (sketch approved by
#             A.S.) in the usual epidemiological notation.
#
# Supplemental Figure S1: directed acyclic graph (DAG) of the assumed causal
# structure. ggplot2 only, black and white, Helvetica, 18 cm wide.
#
# NOTATION
#   - A variable is its name only, no box: one line, all names in the same
#     size and weight (DAG.FS pt). No two-line names, no small print.
#   - Only the variable conditioned on (Registration) stands in a rectangle.
#   - No dashed outline and no dashed arrow.
#   - No arrow crosses another arrow or a name.
#   - The outer arrows together follow a wide ellipse.
#
# COORDINATES. A 680 x 470 canvas with y measured DOWNWARDS from the top, as
# in the approved sketch; DagY() turns it over for ggplot. One unit is
# 18/680 cm (0.75 pt).
#
# VARIABLES (7): Measured and unmeasured confounders; Stroke history; Injury
# mechanism; Injury severity; Outcomes; Registration (boxed); Hospital.
# ARROWS (11):
#   confounders -> Stroke history     curve from the left end of the name
#                                     (upper left arc of the ellipse)
#   confounders -> Outcomes           curve from the right end of the name
#                                     (upper right arc)
#   confounders -> Injury mechanism   straight
#   confounders -> Injury severity    straight
#   Stroke history -> Injury mechanism -> Injury severity -> Outcomes
#                                     three straight arrows
#   Stroke history -> Injury severity curve below Injury mechanism
#   Stroke history -> Outcomes        lower half of the ellipse, below Hospital
#   Injury severity -> Registration   straight
#   Hospital -> Registration          straight, upwards
#   Hospital -> Outcomes              curve inside the lower half of the ellipse
#
# Output through SaveFigureFiles() (MakeFigureAIS.R): FigureS_DAG.png (600 dpi)
# and .pdf (cairo_pdf) at the repo root, FigureS_DAG_002.eps (cairo_ps) and
# FigureS_DAG_002.svg (svglite) in data.loc().

suppressMessages({library(ggplot2)})
if(!exists("data.loc")) source("BeforeAnalysis.R")
if(!exists("SaveFigureFiles")) source("MakeFigureAIS.R")   # FIG.FONT, PT()

DAG.W<-680; DAG.H<-470            # canvas, sketch units
DAG.FS<-9                         # pt, every name and the key line
DAG.LWD<-0.4                      # ggplot linewidth of arrows and the box
DAG.ARROW<-grid::arrow(length=grid::unit(1.6,"mm"), type="closed", angle=22)
DAG.UNIT.PT<-FIG.WIDTH/2.54*72/DAG.W   # points per sketch unit (0.75)
DAG.GAP<-5                        # clearance between a name and an arrow end
DAG.HH<-7                         # half height of a line of text, units
DagY<-function(y) DAG.H-y

DAG.NODES<-
  data.frame(
    id   =c("conf","stroke","mech","sev","out","reg","hosp"),
    label=c("Measured and unmeasured confounders","Stroke history",
            "Injury mechanism","Injury severity","Outcomes","Registration",
            "Hospital"),
    x    =c(340, 90,250,420,590,440,440),
    y    =c( 50,230,230,230,230,306,372),
    stringsAsFactors=FALSE)
DAG.KEY<-list(x=340, y=452, label="Box: conditioned on by design")
DAG.BOX.PAD<-c(x=9, y=5)          # padding of the Registration box, units

# Half width of each name in sketch units, measured in Helvetica at DAG.FS pt
# (pdf device metrics), so the arrow ends follow the text.
DagHalfWidths<-
  function(labels){
    grDevices::pdf(NULL); on.exit(grDevices::dev.off())
    .in<-graphics::strwidth(labels, units="inches", cex=DAG.FS/12,
                            family=FIG.FONT)
    .in*72/DAG.UNIT.PT/2}

# Cubic Bezier curve through four control points (rows of a 4 x 2 matrix).
DagBezier<-
  function(p, n=120){
    .t<-seq(0,1,length.out=n)
    .b<-cbind((1-.t)^3, 3*(1-.t)^2*.t, 3*(1-.t)*.t^2, .t^3)
    data.frame(x=as.numeric(.b%*%p[,1]), y=as.numeric(.b%*%p[,2]))}

# Lower half of an ellipse from (x0, y) to (x1, y), lowest point at y.low.
DagHalfEllipse<-
  function(x0, x1, y, y.low, n=240){
    .th<-seq(pi, 0, length.out=n)
    data.frame(x=(x0+x1)/2+(x1-x0)/2*cos(.th), y=y+(y.low-y)*sin(.th))}

# The geometry: straight arrows (data frame) and curved arrows (list of
# paths), both in sketch coordinates (y downwards). Returned separately from
# the plot so that it can be checked for crossings (CheckFigureDAG()).
DagGeometry<-
  function(){
    .n<-DAG.NODES; .n$hw<-DagHalfWidths(.n$label)
    N<-function(id) .n[.n$id==id,]
    L<-function(id) N(id)$x-N(id)$hw-DAG.GAP      # left end, with clearance
    R<-function(id) N(id)$x+N(id)$hw+DAG.GAP      # right end
    T<-function(id) N(id)$y-DAG.HH-DAG.GAP        # top
    B<-function(id) N(id)$y+DAG.HH+DAG.GAP        # bottom
    .box<-with(N("reg"),
               data.frame(xmin=x-hw-DAG.BOX.PAD[["x"]],
                          xmax=x+hw+DAG.BOX.PAD[["x"]],
                          ymin=y-DAG.HH-DAG.BOX.PAD[["y"]],
                          ymax=y+DAG.HH+DAG.BOX.PAD[["y"]]))
    .y<-N("stroke")$y
    .straight<-
      rbind(
        data.frame(id="stroke>mech", x=R("stroke"), y=.y, xend=L("mech"), yend=.y),
        data.frame(id="mech>sev",    x=R("mech"),   y=.y, xend=L("sev"),  yend=.y),
        data.frame(id="sev>out",     x=R("sev"),    y=.y, xend=L("out"),  yend=.y),
        data.frame(id="conf>mech",   x=312, y=B("conf"), xend=256, yend=T("mech")),
        data.frame(id="conf>sev",    x=372, y=B("conf"), xend=416, yend=T("sev")),
        data.frame(id="sev>reg",     x=428, y=B("sev"),  xend=437, yend=.box$ymin-2),
        data.frame(id="hosp>reg",    x=N("hosp")$x, y=T("hosp"),
                   xend=N("hosp")$x, yend=.box$ymax+2))
    .xs<-N("stroke")$x; .xo<-N("out")$x; .yc<-N("conf")$y
    .curved<-
      list(
        # Upper arcs of the ellipse, from the two ends of the confounder name.
        "conf>stroke"=DagBezier(rbind(c(L("conf"),.yc), c(L("conf")-76,.yc),
                                      c(.xs,T("stroke")-92), c(.xs,T("stroke")))),
        "conf>out"   =DagBezier(rbind(c(R("conf"),.yc), c(R("conf")+76,.yc),
                                      c(.xo,T("out")-92), c(.xo,T("out")))),
        # Below Injury mechanism.
        "stroke>sev" =DagBezier(rbind(c(.xs+24,B("stroke")), c(.xs+84,292),
                                      c(318,292), c(396,B("sev")))),
        # Lower half of the ellipse, below Hospital (lowest point y = 415).
        "stroke>out" =DagHalfEllipse(.xs-12, .xo+12, B("stroke"), 415),
        # Inside the lower half of the ellipse.
        "hosp>out"   =DagBezier(rbind(c(R("hosp"),N("hosp")$y-2), c(512,362),
                                      c(562,312), c(572,B("out")))))
    list(nodes=.n, box=.box, straight=.straight, curved=.curved)}

MakeFigureDAG<-
  function(){
    .g<-DagGeometry()
    .p<-ggplot()+
      geom_segment(data=.g$straight,
                   aes(x=x, y=DagY(y), xend=xend, yend=DagY(yend)),
                   linewidth=DAG.LWD, arrow=DAG.ARROW, linejoin="mitre")
    for(.c in .g$curved){
      .p<-.p+geom_path(data=.c, aes(x=x, y=DagY(y)), linewidth=DAG.LWD,
                       arrow=DAG.ARROW, linejoin="mitre", lineend="butt")}
    .p+
      geom_rect(data=.g$box,
                aes(xmin=xmin, xmax=xmax, ymin=DagY(ymax), ymax=DagY(ymin)),
                fill=NA, colour="black", linewidth=DAG.LWD, linejoin="mitre")+
      geom_text(data=.g$nodes, aes(x=x, y=DagY(y), label=label),
                size=PT(DAG.FS), family=FIG.FONT)+
      annotate("text", x=DAG.KEY$x, y=DagY(DAG.KEY$y), label=DAG.KEY$label,
               size=PT(DAG.FS), family=FIG.FONT)+
      scale_x_continuous(limits=c(0,DAG.W), expand=c(0,0))+
      scale_y_continuous(limits=c(0,DAG.H), expand=c(0,0))+
      coord_fixed(clip="off")+
      theme_void(base_family=FIG.FONT)+
      theme(plot.background=element_rect(fill="white", colour=NA),
            plot.margin=margin(0,0,0,0))}

# Geometric check of the drawing rules: no arrow crosses another arrow, and
# no arrow passes through a name (or the Registration box) other than touching
# the clearance zone of its own two ends. Arrows are polylines; the names are
# rectangles of the measured text width. Returns a data frame of violations
# (0 rows when the rules hold).
CheckFigureDAG<-
  function(){
    .g<-DagGeometry()
    .poly<-c(
      lapply(split(.g$straight, .g$straight$id),
             function(.s) data.frame(x=c(.s$x,.s$xend), y=c(.s$y,.s$yend))),
      .g$curved)
    .segs<-function(.p) cbind(.p[-nrow(.p),], xe=.p$x[-1], ye=.p$y[-1])
    .cross<-function(a,b){
      # proper intersection of segment sets a and b (data frames x,y,xe,ye)
      .o<-function(ax,ay,bx,by,cx,cy) (bx-ax)*(cy-ay)-(by-ay)*(cx-ax)
      any(vapply(seq_len(nrow(a)), function(i){
        d1<-.o(a$x[i],a$y[i],a$xe[i],a$ye[i],b$x,b$y)
        d2<-.o(a$x[i],a$y[i],a$xe[i],a$ye[i],b$xe,b$ye)
        d3<-.o(b$x,b$y,b$xe,b$ye,a$x[i],a$y[i])
        d4<-.o(b$x,b$y,b$xe,b$ye,a$xe[i],a$ye[i])
        any(d1*d2<0 & d3*d4<0)}, logical(1)))}
    .out<-list()
    .ids<-names(.poly)
    for(i in seq_along(.ids)) for(j in seq_along(.ids)) if(i<j){
      if(.cross(.segs(.poly[[i]]), .segs(.poly[[j]]))){
        .out[[length(.out)+1]]<-
          data.frame(what="arrow x arrow", a=.ids[i], b=.ids[j])}}
    # Names as rectangles (text extent, no clearance); the box for reg.
    .n<-.g$nodes
    .rect<-data.frame(id=.n$id, xmin=.n$x-.n$hw, xmax=.n$x+.n$hw,
                      ymin=.n$y-DAG.HH, ymax=.n$y+DAG.HH)
    .rect[.rect$id=="reg",c("xmin","xmax","ymin","ymax")]<-.g$box
    .rect<-rbind(.rect,
                 data.frame(id="key", xmin=DAG.KEY$x-DagHalfWidths(DAG.KEY$label),
                            xmax=DAG.KEY$x+DagHalfWidths(DAG.KEY$label),
                            ymin=DAG.KEY$y-DAG.HH, ymax=DAG.KEY$y+DAG.HH))
    for(.id in .ids){
      .p<-.poly[[.id]]
      # dense points along the polyline
      .d<-do.call(rbind, lapply(seq_len(nrow(.p)-1), function(i){
        .t<-seq(0,1,length.out=40)
        data.frame(x=.p$x[i]+.t*(.p$x[i+1]-.p$x[i]),
                   y=.p$y[i]+.t*(.p$y[i+1]-.p$y[i]))}))
      for(k in seq_len(nrow(.rect))){
        if(any(.d$x>.rect$xmin[k] & .d$x<.rect$xmax[k] &
               .d$y>.rect$ymin[k] & .d$y<.rect$ymax[k])){
          .out[[length(.out)+1]]<-
            data.frame(what="arrow x name", a=.id, b=.rect$id[k])}}}
    if(length(.out)) do.call(rbind,.out) else
      data.frame(what=character(0), a=character(0), b=character(0))}

FIGDAG.HEIGHT<-FIG.WIDTH*DAG.H/DAG.W   # cm (coord_fixed on the 680 x 470 canvas)

if(any(grepl("^--file=.*MakeFigureDAG\\.R$", commandArgs(trailingOnly=FALSE)))){
  .v<-CheckFigureDAG()
  if(nrow(.v)){print(.v); stop("the DAG breaks a drawing rule (see above)")}
  SaveFigureFiles(MakeFigureDAG(), "FigureS_DAG", height=FIGDAG.HEIGHT)}
