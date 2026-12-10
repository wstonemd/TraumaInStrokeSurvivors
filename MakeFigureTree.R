# MakeFigureTree.R
# EDIT-TOKEN: TIS-MS-REVISE3-20261205-A (previous: TIS-FIG-FINISH-20261203-A,
#             layout of TIS-FIG-REBUILD-20261126-A)
# Figure 1: participant flow as ONE tree (registered -> multiple imputation
# (no count: nobody is removed) -> excluded aged <16 (dashed branch, after
# imputation) -> study population -> the two groups -> the weighted groups);
# every count box gives its count twice, "JTDB2004: n = ..." and
# "JTDB2019: n = ...". The number of imputed datasets in the MI box is read
# from the result files (NImpute(), TablesResults.R), not typed.
# Reads Results[[1]] (selection tree) and Results[[2]] (group sizes before and
# after sIPW) from the `results` file of ResultsConfig.R; writes
# Figure_TraumaInStroke_Tree_001.png (600 dpi) and .pdf (cairo_pdf, Helvetica
# embedded) at the repo root and Figure_TraumaInStroke_Tree_002.eps (cairo_ps)
# and _002.svg (svglite) to data.loc(), through
# SaveFigureFiles() of MakeFigureAIS.R. Built with ggplot2 only (rectangles,
# segments, arrows, text). Text is 8 pt (FigureSpec_20261126.md: nothing
# below 8 pt); no title or column heading inside the figure; black and white;
# no transparency. The dataset periods are given in the legend.
#
# Counts are imputation-averaged (Results[[1]] row 2, Results[[2]]) and are
# rounded to integers here. The year of injury is imputed, not an exclusion.
# Results[[1]] row 1 ("Registered patients") records 0 excluded in both eras:
# outliers are set to NA and imputed in PrepareDataset.R, not dropped. The
# only exclusion with a count is age <16 years (row 2), so it is the only
# reason drawn.

library(ggplot2)
source("BeforeAnalysis.R")   # provides data.loc()
source("ResultsConfig.R")
source("MakeFigureAIS.R")    # FIG.FONT, FIG.WIDTH, SaveFigureFiles()
source("TablesResults.R")    # NImpute(): number of imputed datasets
LoadResults("results")       # Results[[1]], Results[[2]]

fmt<-function(n){format(round(n,digits=0),big.mark=",",trim=TRUE)}

# ---- Numbers, one list per era ----------------------------------------
# Exposure column of Results[[2]]: "History of stroke" after a rebuild of
# Analysis.R (TIS-MS-LABELS-20261202-A), "Preinjury stroke" in older files.
TREE.STROKE.COL<-intersect(c("History of stroke","Preinjury stroke"),colnames(Results[[2]]))[1]
stopifnot(!is.na(TREE.STROKE.COL))
Tree.list<-
  lapply(
    1:2,
    function(N.df){
      .tree<-Results[[1]][[N.df]]
      .rn<-c("JTDB2004","JTDB2019")[N.df]
      list(
        header=
          c("JTDB2004 dataset\n(injuries 2004–2019)",
            "JTDB2019 dataset\n(injuries 2019–2024)")[N.df],
        registered=.tree["Registered patients","Included"],
        excl.age=.tree["Aged ≥16","Excluded"],
        study=.tree["Aged ≥16","Included"],
        # Results[[2]] rows 2-3 are before IPW, rows 6-7 after sIPW.
        n.stroke=Results[[2]][which(rownames(Results[[2]])==.rn)[1],
                              TREE.STROKE.COL],
        n.control=Results[[2]][which(rownames(Results[[2]])==.rn)[1],
                               "Control"],
        w.stroke=Results[[2]][which(rownames(Results[[2]])==.rn)[2],
                              TREE.STROKE.COL],
        w.control=Results[[2]][which(rownames(Results[[2]])==.rn)[2],
                               "Control"])
    })

# ---- Layout (cm) -------------------------------------------------------
# One tree on a FIG1.WIDTH x FIG1.HEIGHT canvas, y measured upwards. The main
# flow runs down x.main: registered -> MI box -> study population; the
# exclusion branches right (dashed) from the arrow between the MI box and the
# study-population box (age is applied after imputation); the study
# population splits into the two groups (x.l, x.r), each followed by its
# weighted group. The MI box (TIS-MS-REVISE3-20261205-A, F7) added 1.6 cm at
# the top: the canvas grew by 1.6 cm and the registered box moved up by 1.6
# cm; every other position is unchanged.
FIG1.WIDTH<-14; FIG1.HEIGHT<-12.2
fs<-8                    # font size in the boxes, pt
x.main<-5.8; x.l<-3.1; x.r<-8.5; x.excl<-11.2
w.main<-6.2; w.grp<-4.4; w.excl<-3.8
Counts<-function(key){
  paste0("JTDB2004: n = ",fmt(Tree.list[[1]][[key]]),"\n",
         "JTDB2019: n = ",fmt(Tree.list[[2]][[key]]))}
B<-function(xc,w,y0,y1,lab){
  data.frame(xmin=xc-w/2,xmax=xc+w/2,ymin=y0,ymax=y1,x=xc,y=(y0+y1)/2,lab=lab)}
y.reg  <-c(10.45,11.95); y.mi<-c(8.60,9.85)
y.excl <-c(6.75,8.25); y.study<-c(4.85,6.05)
y.grp  <-c(2.35,3.55);  y.wt  <-c(0.15,1.65); y.split<-4.20
boxes<-
  rbind(
    B(x.main,w.main,y.reg[1],y.reg[2],
      paste0("Trauma and burn patients registered\n",
             "in the Japan Trauma Data Bank\n",Counts("registered"))),
    B(x.main,w.main,y.mi[1],y.mi[2],
      paste0("Implausible or inconsistent values set to\n",
             "missing; missing values multiply imputed\n",
             "(",NImpute()," imputed datasets)")),
    B(x.excl,w.excl,y.excl[1],y.excl[2],
      paste0("Excluded\nAged <16 years\n",Counts("excl.age"))),
    B(x.main,w.main,y.study[1],y.study[2],
      paste0("Study population (aged ≥16 years)\n",Counts("study"))),
    B(x.l,w.grp,y.grp[1],y.grp[2],paste0("History of stroke\n",Counts("n.stroke"))),
    B(x.r,w.grp,y.grp[1],y.grp[2],paste0("Control\n",Counts("n.control"))),
    B(x.l,w.grp,y.wt[1],y.wt[2],
      paste0("After inverse probability\nweighting\n",Counts("w.stroke"))),
    B(x.r,w.grp,y.wt[1],y.wt[2],
      paste0("After inverse probability\nweighting\n",Counts("w.control"))))
arrows<-
  data.frame(
    x=c(x.main,x.main,x.l,x.r,x.l,x.r), xend=c(x.main,x.main,x.l,x.r,x.l,x.r),
    y=c(y.reg[1],y.mi[1],y.split,y.split,y.grp[1],y.grp[1]),
    yend=c(y.mi[2],y.study[2],y.grp[2],y.grp[2],y.wt[2],y.wt[2]))
lines<-
  data.frame(
    x=c(x.main,x.main,x.l), xend=c(x.excl-w.excl/2,x.main,x.r),
    y=c(mean(y.excl),y.study[1],y.split), yend=c(mean(y.excl),y.split,y.split),
    dashed=c(TRUE,FALSE,FALSE))

Fig1<-
  ggplot()+
  geom_segment(data=lines[!lines$dashed,],
               aes(x=x,xend=xend,y=y,yend=yend),linewidth=0.4)+
  geom_segment(data=lines[lines$dashed,],
               aes(x=x,xend=xend,y=y,yend=yend),
               linewidth=0.4,linetype="dashed")+
  geom_segment(data=arrows,aes(x=x,xend=xend,y=y,yend=yend),
               linewidth=0.4,
               arrow=arrow(length=unit(1.6,"mm"),type="closed"))+
  geom_rect(data=boxes,aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax),
            fill="white",colour="black",linewidth=0.4)+
  geom_text(data=boxes,aes(x=x,y=y,label=lab),
            size=fs/.pt,lineheight=0.95,family=FIG.FONT)+
  coord_fixed(xlim=c(0,FIG1.WIDTH),ylim=c(0,FIG1.HEIGHT),expand=FALSE)+
  theme_void(base_family=FIG.FONT)+
  theme(plot.background=element_rect(fill="white",colour=NA))

SaveFigureFiles(Fig1,"Figure_TraumaInStroke_Tree_001",width=FIG1.WIDTH,
                height=FIG1.HEIGHT,eps.stem="Figure_TraumaInStroke_Tree")

# Every number drawn, next to its source cell.
for(N.df in 1:2){
  cat("\n",c("JTDB2004","JTDB2019")[N.df],"\n")
  print(unlist(lapply(Tree.list[[N.df]][-1],function(v)
    paste0(fmt(v)," (",format(v,nsmall=1),")"))))}
