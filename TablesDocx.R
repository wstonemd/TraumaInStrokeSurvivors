# TablesDocx.R (TraumaInStroke)
#
# The ONE place that sets the appearance of the tables in Word (docx) output.
# Every table chunk of Manuscript_TraumaInStroke.qmd and Supplement.qmd ends
# with ShowTable(ht): in HTML it returns the huxtable unchanged (the HTML
# display is not touched); in docx it returns DocxTable(ht), a flextable in
# the single submission format:
#
#   1. Three horizontal rules only: top of the table, below the header rows,
#      below the last body row. No rules between rows, no vertical rules. A
#      header cell that spans several columns has a thin rule below it, over
#      its own columns only.
#   2. Header rows bold; the header of the first column is "Characteristic"
#      (in the last header row).
#   3. Sub-items indented (the levels of the HTML display: the left padding
#      of Table 1 / Table S4, the leading spaces of the other tables, and the
#      four rows under "Motor vehicle accident").
#   4. Section-heading rows stay italic, as the builders set them.
#   5. No footnote rows inside the table: the footnotes the builders append
#      as full-width rows are removed here and returned by DocxNote(ht), which
#      the qmd writes in front of its own table footnote, in one paragraph
#      (style "Table Note" / "Table Note 7" of the reference docx: the font
#      size of the table, single spacing).
#   6. One font size (8 pt); Table 1 and Table S4 may use 7 pt when they do
#      not fit the text width at 8 pt (size=c(8,7)).
#   7. No "keep with next" / "keep lines together" on any table paragraph.
#   8. Fixed layout (w:tblLayout fixed); table width = text width; w:tblGrid
#      and a w:tcW on every cell (a merged cell: the sum of its columns).
#      Column widths: the approved widths of DOCX.COL.WIDTHS (cols="T1",
#      "T2", "T3"), or, for the other tables, the widths each column needs
#      (flextable::dim_pretty) fitted to the text width (DocxAutoWidths()).
#   9. No minimum row height (no w:trHeight); w:cantSplit on every row;
#      w:tblHeader on the header rows.
#  10. Alignment: the first column left (its header and the row labels);
#      every other column centered (headers, spanning headers and cells).
#  11. No cell shading, no paragraph borders, and "nil" (not "none") for the
#      cell edges without a rule: Word showed dashed lines between the rows
#      with what flextable writes (white w:shd, w:pBdr, w:val="none").
# flextable writes the grid but neither w:tcW, w:tblW nor w:tblHeader for
# these rows, and always a w:trHeight; DocxPatchWml() rewrites that part of
# the OpenXML when the table is printed (knit_print.docx_table).
#
# The tables written as text (Tables S1-S3, RECORD checklist) get the same
# rules from the table style "Table" of the reference docx and from
# docx_tables.lua (cell paragraph styles "Table Cell" / "Table Header").
#
# Nothing here computes or changes a number: cells are passed through as the
# builders wrote them.

DOCX.FONT<-"Times New Roman"
DOCX.TEXT.WIDTH<-6.5          # inches: letter paper, 1-inch margins
DOCX.TEXT.DXA<-9360           # the same in dxa (twentieths of a point)
# Column widths approved by A.S. in Word (dxa, for a text width of 9360);
# used as proportions of the text width. T2 also serves Table 4 and the
# tables built like them.
DOCX.COL.WIDTHS<-
  list(T1=c(3000,950,950,610,610,120,950,950,610,610),
       T2=c(2800,1500,1640,1710,1710),
       T3=c(3360,2000,2000,2000))
DOCX.FIRST.COL.MIN<-1800      # dxa: the least the first column is squeezed to
DOCX.INDENT.PT<-9             # left indent per level, points
DOCX.RULE.PT<-1               # the three rules
DOCX.SPAN.RULE.PT<-0.5        # rule below a spanning header cell
DOCX.FIRST.HEADER<-"Characteristic"
# Rows indented one level more when they directly follow this parent row.
DOCX.CHILDREN<-
  list("Motor vehicle accident"=
         c("Motor vehicle occupant","Motorcyclist","Cyclist","Pedestrian"))

IsDocxOutput<-
  function(){
    .to<-tryCatch(knitr::pandoc_to(),error=function(e) NULL)
    !is.null(.to)&&identical(.to,"docx")}

# Trailing rows whose first cell spans the whole table: the footnote rows the
# builders append with huxtable::add_footnote().
DocxNoteRows<-
  function(ht){
    .cs<-huxtable::colspan(ht); .n<-nrow(ht); .k<-integer(0)
    if(ncol(ht)<2){return(.k)}
    while(.n>1&&.cs[.n,1]==ncol(ht)){.k<-c(.n,.k); .n<-.n-1L}
    .k}
DocxNoteStrings<-
  function(ht){
    .k<-DocxNoteRows(ht)
    if(length(.k)==0){return(character(0))}
    trimws(as.character(as.matrix(as.data.frame(ht))[.k,1]))}
# For inline use in the qmd, in front of the table's own footnote. "" in
# HTML (the footnotes are rows of the HTML table there). Markdown-special
# characters are escaped, so the strings print literally.
DocxNote<-
  function(ht){
    if(!IsDocxOutput()){return("")}
    .s<-DocxNoteStrings(ht)
    if(length(.s)==0){return("")}
    .s<-gsub("([\\\\`*_{}\\[\\]<>#|~^$@])","\\\\\\1",paste(.s,collapse=" "),perl=TRUE)
    paste0(.s," ")}

# Header rows: the leading rows the builder made bold, or the rows the first
# cell spans (Table 1 and Table S4, whose header is not bold in HTML).
DocxHeaderRows<-
  function(ht){
    .b<-huxtable::bold(ht); .n<-0L
    while(.n<nrow(ht)&&all(.b[.n+1L,])){.n<-.n+1L}
    .n<-max(.n,huxtable::rowspan(ht)[1,1])
    stopifnot(.n>=1,.n<nrow(ht))
    .n}

# Indent level of each row, from the display the builders already define.
DocxIndentLevels<-
  function(ht,n.header){
    .lab<-as.character(as.matrix(as.data.frame(ht))[,1]); .lab[is.na(.lab)]<-""
    .pad<-as.numeric(huxtable::left_padding(ht)[,1])
    .lvl<-ifelse(.pad>=40,2L,ifelse(.pad>=20,1L,0L))
    .lead<-nchar(.lab)-nchar(sub("^[  ]+","",.lab))
    .lvl<-.lvl+as.integer(.lead%/%2)
    .txt<-trimws(.lab)
    for(.p in names(DOCX.CHILDREN)){
      for(.i in which(.txt==.p)){
        .j<-.i+1L
        while(.j<=length(.txt)&&.txt[.j] %in% DOCX.CHILDREN[[.p]]){
          .lvl[.j]<-.lvl[.j]+1L; .j<-.j+1L}}}
    .lvl[seq_len(n.header)]<-0L
    .lvl}

DocxTable<-
  function(ht,size=8,cols=NULL,text.width=DOCX.TEXT.WIDTH){
    stopifnot(inherits(ht,"huxtable"))
    # 5. footnote rows out of the table
    .k<-DocxNoteRows(ht)
    if(length(.k)>0){ht<-ht[-.k,]}
    .nh<-DocxHeaderRows(ht)
    .lvl<-DocxIndentLevels(ht,.nh)
    # 3. the indent is a paragraph indent in Word, not leading spaces
    .lab<-as.character(as.matrix(as.data.frame(ht))[,1])
    .lab[!is.na(.lab)]<-sub("^[  ]+","",.lab[!is.na(.lab)])
    # 2. one header for the first column: in the last header row, with the
    # cells above it empty. No vertical merge: flextable writes the outer
    # rules of a merged block on each of its cells, which would put a
    # full-width rule inside the header.
    .lab[seq_len(.nh)]<-""; .lab[.nh]<-DOCX.FIRST.HEADER
    ht[[1]]<-.lab
    huxtable::rowspan(ht)[1,1]<-1
    huxtable::colspan(ht)[seq_len(.nh),1]<-1
    huxtable::bold(ht)[seq_len(.nh),]<-TRUE
    # 10. one alignment for every table
    huxtable::align(ht)[,-1]<-"center"
    huxtable::align(ht)[,1]<-"left"
    huxtable::valign(ht)[seq_len(.nh),]<-"bottom"
    .cs<-huxtable::colspan(ht)

    .build<-function(.size){
      .ft<-huxtable::as_flextable(ht)
      .ft<-flextable::border_remove(.ft)
      # 7. huxtable::as_flextable() calls flextable::paginate(), which marks
      # the table paragraphs "keep with next": off for every part.
      .ft<-flextable::keep_with_next(.ft,value=FALSE,part="all")
      .ft<-flextable::font(.ft,fontname=DOCX.FONT,part="all")
      .ft<-flextable::fontsize(.ft,size=.size,part="all")
      .ft<-flextable::color(.ft,color="black",part="all")
      .ft<-flextable::line_spacing(.ft,space=1,part="all")
      .ft<-flextable::padding(.ft,padding.top=1,padding.bottom=1,
                              padding.left=2,padding.right=2,part="all")
      for(.l in setdiff(unique(.lvl),0L)){
        .ft<-flextable::padding(.ft,i=which(.lvl==.l),j=1,
                                padding.left=2+DOCX.INDENT.PT*.l,part="body")}
      # 1. the three rules, and the thin rule below a spanning header cell
      .rule<-officer::fp_border(color="black",width=DOCX.RULE.PT)
      .thin<-officer::fp_border(color="black",width=DOCX.SPAN.RULE.PT)
      .all<-seq_len(ncol(ht))
      .ft<-flextable::hline(.ft,i=.nh,j=.all,border=.rule,part="body")
      .ft<-flextable::hline(.ft,i=nrow(ht),j=.all,border=.rule,part="body")
      for(.r in seq_len(.nh-1L)){
        for(.c in which(.cs[.r,]>1&.all>1)){
          .ft<-flextable::hline(.ft,i=.r,j=.c:(.c+.cs[.r,.c]-1L),
                                border=.thin,part="body")}}
      .ft<-flextable::border(.ft,i=1,j=.all,border.top=.rule,part="body")
      .ft}

    # 6. the first size at which the table fits the text width; the last
    # size given is used when none fits.
    for(.s in size){
      .ft<-.build(.s)
      .w<-sum(flextable::dim_pretty(.ft)$widths)
      if(.w<=text.width){break}}

    # 8. column widths (dxa), summing to the text width exactly
    .total<-as.integer(round(text.width*1440))
    .need<-DocxNeedWidths(ht,.nh,.s,.lvl)
    if(is.null(cols)){
      .wd<-DocxAutoWidths(.need$need,.total)
      .how<-"auto"
    }else{
      .given<-if(is.character(cols)) DOCX.COL.WIDTHS[[cols]] else cols
      stopifnot(!is.null(.given),length(.given)==ncol(ht))
      .wd<-DocxRoundWidths(.given/sum(.given)*.total,.total)
      .how<-if(is.character(cols)) paste0("approved (",cols,")") else "given"}
    stopifnot(sum(.wd)==.total,length(.wd)==ncol(ht))
    .ft<-flextable::width(.ft,j=seq_len(ncol(ht)),width=.wd/1440)
    # 9. split=FALSE writes w:cantSplit on every row
    .ft<-flextable::set_table_properties(
      .ft,layout="fixed",
      opts_word=list(split=FALSE,keep_with_next=FALSE))
    attr(.ft,"docx.table")<-
      list(size=.s,pretty.width=.w,n.header=.nh,indent=.lvl,
           note.rows.removed=length(.k),widths=.wd,total=.total,
           widths.from=.how,need.body=.need$body,need.header=.need$header,
           need=.need$need)
    class(.ft)<-c("docx_table",class(.ft))
    .ft}

# Widths as integers (multiples of 10 dxa) that sum to `total` exactly; the
# rounding difference goes to the first column.
DocxRoundWidths<-
  function(w,total){
    .w<-as.integer(round(w/10)*10)
    .w[1]<-.w[1]+(as.integer(total)-sum(.w))
    .w}

# The width each column needs (dxa) for its cells to stay on one line, by
# flextable::dim_pretty(): `body` from the body rows (row labels with their
# indent, and the number cells); `header` from the header cells that do not
# span columns, by their longest word (a header may wrap between words);
# need = the larger of the two.
DocxNeedWidths<-
  function(ht,n.header,size,lvl){
    .measure<-function(.h,.bold,.lv){
      .f<-huxtable::as_flextable(.h)
      .f<-flextable::font(.f,fontname=DOCX.FONT,part="all")
      .f<-flextable::fontsize(.f,size=size,part="all")
      .f<-flextable::bold(.f,bold=.bold,part="all")
      .f<-flextable::padding(.f,padding.left=2,padding.right=2,part="all")
      for(.l in setdiff(unique(.lv),0L)){
        .f<-flextable::padding(.f,i=which(.lv==.l),j=1,
                               padding.left=2+DOCX.INDENT.PT*.l,part="body")}
      flextable::dim_pretty(.f)$widths*1440}
    .plain<-function(.h){
      huxtable::colspan(.h)[,]<-1; huxtable::rowspan(.h)[,]<-1; .h}
    .hb<-.plain(ht[-seq_len(n.header),])
    .body<-.measure(.hb,FALSE,lvl[-seq_len(n.header)])
    .hh<-ht[seq_len(n.header),]
    .cs<-huxtable::colspan(.hh)
    .m<-as.matrix(as.data.frame(.hh)); .m[is.na(.m)]<-""
    for(.r in seq_len(nrow(.m))) for(.c in seq_len(ncol(.m))){
      # a spanning header is not a need of one column; its shadowed cells
      # repeat its text in huxtable
      .covered<-any(.cs[.r,seq_len(.c)]+seq_len(.c)-1L>=.c&.cs[.r,seq_len(.c)]>1)
      .w<-strsplit(.m[.r,.c],"[ \n]+")[[1]]
      .m[.r,.c]<-if(.covered||length(.w)==0){""}else{.w[which.max(nchar(.w))]}}
    .hw<-.plain(huxtable::as_hux(.m,add_colnames=FALSE))
    .header<-.measure(.hw,TRUE,rep(0L,n.header))
    list(body=.body,header=.header,need=pmax(.body,.header))}

# Widths for a table without approved widths. When everything fits, the
# spare width is shared in proportion to the needs. When it does not, the
# number columns keep what they need and the first column (the row labels)
# takes the rest and wraps; only if that would squeeze the first column below
# DOCX.FIRST.COL.MIN are the other columns narrowed as well.
DocxAutoWidths<-
  function(need,total){
    if(sum(need)<=total){
      return(DocxRoundWidths(need/sum(need)*total,total))}
    .num<-ceiling(need[-1]/10)*10        # never below the need by rounding
    .rest<-total-sum(.num)
    if(.rest>=DOCX.FIRST.COL.MIN){
      return(as.integer(c(.rest,.num)))}
    .o<-need[-1]/sum(need[-1])*(total-DOCX.FIRST.COL.MIN)
    DocxRoundWidths(c(DOCX.FIRST.COL.MIN,.o),total)}

# Rewrites the table properties flextable cannot set: the table width, a
# w:tcW on every cell, no w:trHeight, w:tblHeader on the header rows; and
# removes the white cell shading and the paragraph borders, and writes the
# cell edges without a rule as "nil". The rules (w:val="single") are not
# touched.
DocxPatchWml<-
  function(x,widths,n.header){
    .total<-sum(widths)
    x<-gsub("<w:trHeight[^>]*/>","",x,perl=TRUE)
    x<-gsub('<w:shd w:val="clear" w:color="auto" w:fill="FFFFFF"/>',"",x,fixed=TRUE)
    x<-gsub("<w:pBdr>.*?</w:pBdr>","",x,perl=TRUE)
    # after w:pBdr is gone, these edge elements occur in w:tcBorders only
    x<-gsub('<w:(top|bottom|left|right) w:val="none" w:sz="0"[^>]*/>',
            '<w:\\1 w:val="nil"/>',x,perl=TRUE)
    stopifnot(!grepl("<w:pBdr|<w:shd ",x),
              !grepl('<w:(top|bottom|left|right) w:val="none"',x,perl=TRUE))
    .tblpr<-regmatches(x,regexpr("<w:tblPr>.*?</w:tblPr>",x,perl=TRUE))
    stopifnot(length(.tblpr)==1,grepl('<w:tblLayout w:type="fixed"/>',.tblpr,fixed=TRUE))
    .look<-regmatches(.tblpr,regexpr("<w:tblLook[^>]*/>",.tblpr,perl=TRUE))
    x<-sub(.tblpr,
           paste0('<w:tblPr><w:tblW w:w="',.total,'" w:type="dxa"/><w:jc w:val="center"/>',
                  '<w:tblLayout w:type="fixed"/>',.look,'</w:tblPr>'),x,fixed=TRUE)
    .rows<-regmatches(x,gregexpr("<w:tr>.*?</w:tr>",x,perl=TRUE))[[1]]
    stopifnot(length(.rows)>n.header)
    .new<-vapply(seq_along(.rows),function(.i){
      .r<-.rows[.i]
      stopifnot(grepl("<w:trPr><w:cantSplit/>",.r,fixed=TRUE))
      if(.i<=n.header){
        .r<-sub("<w:trPr><w:cantSplit/>","<w:trPr><w:cantSplit/><w:tblHeader/>",.r,fixed=TRUE)}
      .cells<-regmatches(.r,gregexpr("<w:tc>.*?</w:tc>",.r,perl=TRUE))[[1]]
      .col<-1L
      for(.c in .cells){
        .sp<-regmatches(.c,regexpr('(?<=<w:gridSpan w:val=")[0-9]+',.c,perl=TRUE))
        .sp<-if(length(.sp)) as.integer(.sp) else 1L
        .w<-sum(widths[.col:(.col+.sp-1L)])
        .c2<-sub("<w:tcPr>",paste0('<w:tcPr><w:tcW w:w="',.w,'" w:type="dxa"/>'),.c,fixed=TRUE)
        .r<-sub(.c,.c2,.r,fixed=TRUE)
        .col<-.col+.sp}
      stopifnot(.col==length(widths)+1L)
      .r},"")
    for(.i in seq_along(.rows)) x<-sub(.rows[.i],.new[.i],x,fixed=TRUE)
    x}

# Printing in a knitr / Quarto document: flextable's own output, patched.
knit_print.docx_table<-
  function(x,...){
    .a<-attr(x,"docx.table")
    .out<-NextMethod()
    .s<-DocxPatchWml(paste(as.character(.out),collapse="\n"),.a$widths,.a$n.header)
    attributes(.s)<-attributes(.out)
    .s}
registerS3method("knit_print","docx_table",knit_print.docx_table,
                 envir=asNamespace("knitr"))

# The font size DocxTable() chooses for a table, for the note style in the qmd.
DocxTableSize<-function(ht,size=8) attr(DocxTable(ht,size=size),"docx.table")$size

# What every table chunk prints. `cols`: a name of DOCX.COL.WIDTHS, or NULL
# for widths fitted to the content.
ShowTable<-
  function(ht,size=8,cols=NULL){
    if(IsDocxOutput()) DocxTable(ht,size=size,cols=cols) else ht}
