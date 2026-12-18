# Revised publication figure: Rscript plot_bipolaris_cafe5_publication_v2.R RUN_DIR
# Display all 29 original isolates; 28 fitted taxa, one shared ND90Pr representative.
library(ape)
args <- commandArgs(TRUE)
if(length(args)<1) stop("Supply run directory")
run <- normalizePath(args[1])
full <- file.path(run,"04_CAFE5")
oldout <- file.path(run,"05_figures")
out <- tempfile(pattern="Publication_v2_",tmpdir=oldout)
if (!dir.create(out)) stop("Could not create new figure output directory")
mp <- read.delim(file.path(run,"01_input/Taxon_Map.tsv"),check.names=FALSE)
tr <- read.tree(file.path(run,"02_tree/Bipolaris28_CAFE5_ultrametric.nwk"))
n <- Ntip(tr); nt <- n+tr$Nnode
stopifnot(n==28,nt==55,is.rooted(tr),is.ultrametric(tr,tol=1e-8),is.binary(tr),all(tr$edge.length>0))
root <- setdiff(tr$edge[,1],tr$edge[,2])
# CAFE identifiers are NOT ape node indices. Use an actual reconstructed tree.
# Read one complete Newick statement from the CAFE-generated Nexus file.
asrlines <- readLines(file.path(full,"Base_asr.tre"),warn=FALSE)
j <- grep("^\\s*tree\\s+.*=",asrlines,ignore.case=TRUE,perl=TRUE)[1]
if(is.na(j)) stop("No CAFE TREE declaration found in Base_asr.tre")
end <- j-1+which(grepl(";",asrlines[j:length(asrlines)],fixed=TRUE))[1]
if(is.na(end)) stop("Incomplete ASR Newick statement")
s <- paste(asrlines[j:end],collapse=" ")
s <- sub("^.*?=\\s*","",s,perl=TRUE)
s <- sub(";.*$",";",s)
s <- sub("^\\s*\\[&[RU]\\]\\s*","",s,perl=TRUE)
# Remove reconstructed copy-number suffixes; retain CAFE's actual IDs.
s <- gsub("(<[0-9]+>)_[0-9]+(?:\\.[0-9]+)?\\*?","\\1",s,perl=TRUE)
s <- gsub("\\*","",s)
asr <- read.tree(text=s)
stopifnot(inherits(asr,"phylo"),Ntip(asr)==n,asr$Nnode==tr$Nnode)
get_id <- function(x) {
  if(any(!grepl("<[0-9]+>",x))) stop("Missing node IDs in ASR tree")
  as.integer(sub(".*<([0-9]+)>.*","\\1",x))
}
ids <- get_id(c(asr$tip.label,asr$node.label))
stopifnot(length(ids)==nt,!anyDuplicated(ids))
asr$tip.label <- sub("<[0-9]+>.*$","",asr$tip.label)
stopifnot(setequal(asr$tip.label,tr$tip.label))
keys <- function(t) {
  n <- Ntip(t); ch <- split(t$edge[,2],t$edge[,1])
  desc <- function(k) if(k<=n) t$tip.label[k] else unlist(lapply(ch[[as.character(k)]],desc),use.names=FALSE)
  vapply(seq_len(n+t$Nnode),function(k) paste(sort(desc(k)),collapse=","),"")
}
k <- keys(tr); ak <- keys(asr)
stopifnot(!anyDuplicated(ak),!anyDuplicated(k),setequal(k,ak))
mapped_ids <- ids[match(k,ak)]
caf <- read.delim(file.path(full,"Base_clade_results.txt"),check.names=FALSE,comment.char="",quote="")
names(caf) <- trimws(names(caf)); names(caf)[1] <- "Taxon"
stopifnot(all(c("Taxon","Increase","Decrease") %in% names(caf)))
caf$id <- ifelse(grepl("<[0-9]+>",caf$Taxon),sub(".*<([0-9]+)>.*","\\1",caf$Taxon),caf$Taxon)
caf$id <- suppressWarnings(as.integer(caf$id))
stopifnot(!anyNA(caf$id),!anyDuplicated(caf$id),
  setequal(caf$id,mapped_ids[-root]),nrow(caf)==54)
for(z in c("Increase","Decrease")) {
  caf[[z]] <- as.numeric(caf[[z]])
  stopifnot(all(is.finite(caf[[z]])),all(caf[[z]]>=0),all(caf[[z]]==floor(caf[[z]])))
}
ind <- match(mapped_ids,caf$id)
# Validate any tip names supplied in clade summary against the ASR mapping.
ti <- ind[seq_len(n)]
named <- grepl("^T[0-9]+<",caf$Taxon[ti])
stopifnot(all(sub("<.*$","",caf$Taxon[ti][named])==tr$tip.label[named]))
tip_genome <- mp$Genome[match(tr$tip.label,mp$CAFE_Taxon)]
stopifnot(!anyNA(tip_genome),!anyDuplicated(tip_genome))
ann <- data.frame(Tree_Node=seq_len(nt),CAFE_ID=mapped_ids,
  Genome=c(tip_genome,rep("",nt-n)),Descendant_CAFE_Taxa=k,
  Increase=caf$Increase[ind],Decrease=caf$Decrease[ind],
  Branch_status=ifelse(seq_len(nt)==root,"ROOT_NO_INCOMING_BRANCH","VALIDATED"))
# Cross-check the previous validated annotations; neither input nor original figure is altered.
old <- read.delim(file.path(oldout,"CAFE_Node_Annotations.tsv"),
                  check.names=FALSE,comment.char="",quote="")
stopifnot(nrow(old)==nt,!anyDuplicated(old$CAFE_ID),setequal(old$CAFE_ID,ann$CAFE_ID))
m <- match(ann$CAFE_ID,old$CAFE_ID)
stopifnot(identical(as.character(ann$Descendant_CAFE_Taxa),as.character(old$Descendant_CAFE_Taxa[m])),
          isTRUE(all.equal(ann$Increase,old$Increase[m])),
          isTRUE(all.equal(ann$Decrease,old$Decrease[m])))

# Verify the 29 original labels (without reading the entire family-count matrix).
original <- strsplit(readLines(file.path(run,"01_input/Audited_Counts_29.tsv"),n=1L),
                     "\t",fixed=TRUE)[[1]][-1]
representative <- "Bipsor_ND90Pr"
duplicate <- "Bipsor_ND90Pr.ref"
stopifnot(length(original)==29L,!anyDuplicated(original),
          setequal(original,c(tip_genome,duplicate)),
          sum(tip_genome==representative)==1L)
rep_tip <- match(representative,tip_genome)

# Determine the same tip order as the original chronogram.
tf <- tempfile(fileext=".pdf")
pdf(tf)
plot.phylo(tr,use.edge.length=TRUE,show.tip.label=FALSE,show.node.label=FALSE,no.margin=TRUE)
p <- get("last_plot.phylo",envir=ape:::.PlotPhyloEnv)
dev.off(); unlink(tf)
ord <- order(p$yy[seq_len(n)],decreasing=TRUE)
stopifnot(length(ord)==28L)
# Give each of the 29 original labels its own vertical slot.
# ND90Pr and ND90Pr.ref share ONE fitted branch, ONE pie and ONE displayed estimate.
# The representative branch is positioned at the midpoint of the two name rows.
display <- append(tip_genome[ord],duplicate,after=match(rep_tip,ord))
stopifnot(length(display)==29L,setequal(display,original))
W <- 14; H <- 12
name_y <- setNames(seq(11.55,1.05,length.out=29),display)
y <- rep(NA_real_,nt)
y[seq_len(n)] <- name_y[tip_genome]
y[rep_tip] <- mean(name_y[c(representative,duplicate)])
children <- split(tr$edge[,2],tr$edge[,1])
assign_y <- function(j) {
  if(j<=n) return(y[j])
  z <- vapply(children[[as.character(j)]],assign_y,numeric(1))
  y[j] <<- mean(z)
  y[j]
}
assign_y(root)
stopifnot(all(is.finite(y)))
# Linear chronogram coordinates. No branch lengths or topology are changed.
depth <- node.depth.edgelength(tr)
tree_l <- .35; tree_r <- 7.25
x <- tree_l+(tree_r-tree_l)*depth/max(depth[seq_len(n)])
stopifnot(all(abs(x[seq_len(n)]-tree_r)<1e-6))
tip_pie_x <- 9.05
tip_value_x <- 9.33
name_x <- 10.62
expcol <- "#E64B35"; concol <- "#35AFC5"
branchcol <- "#343434"; textcol <- "#282828"; leadercol <- "#8B8B8B"
internal <- setdiff(seq.int(n+1L,nt),root)
stopifnot(length(internal)==26L)
branch <- do.call(rbind,lapply(seq_len(nrow(tr$edge)),function(i){
  a<-tr$edge[i,1];b<-tr$edge[i,2]; c(x[a],y[b],x[b],y[b])
}))
vert <- do.call(rbind,lapply(as.integer(names(children)),function(a){
  b<-children[[as.character(a)]];c(x[a],min(y[b]),x[a],max(y[b]))
}))
lines4 <- rbind(branch,vert)
fmt <- function(i) paste0("+",format(ann$Increase[i],big.mark=",",trim=TRUE,
  scientific=FALSE)," / -",format(ann$Decrease[i],big.mark=",",trim=TRUE,scientific=FALSE))
# Data-driven, collision-aware placement. Prefer nearby labels; reserve a clear
# fallback lane for genuinely crowded clades, without masking any tree branch.
boxes_overlap <- function(a,b) {
  a[1]<b[2] && a[2]>b[1] && a[3]<b[4] && a[4]>b[3]
}
hits_tree <- function(b) {
  any(apply(lines4,1,function(s)
    max(s[1],s[3])>=b[1] && min(s[1],s[3])<=b[2] &&
    max(s[2],s[4])>=b[3] && min(s[2],s[4])<=b[4]))
}
layout_labels <- function(){
  r <- .095; pad <- .025
  taken <- list()
  # Approximate circles conservatively with a small padded box.
  pies <- lapply(internal,function(j)c(x[j]-r-pad,x[j]+r+pad,y[j]-r-pad,y[j]+r+pad))
  allowed <- function(box){
    box[1]>=.12 && box[2]<=8.70 && box[3]>=.87 && box[4]<=11.78 &&
    !hits_tree(box) &&
    !any(vapply(c(pies,taken),function(b) boxes_overlap(box,b),logical(1)))
  }
  # Place crowded labels first using local internal-node density.
  density <- vapply(internal,function(j)sum(abs(x[internal]-x[j])<1.1 &
                                             abs(y[internal]-y[j])<.45),numeric(1))
  processing <- internal[order(-density,-x[internal])]
  placements <- list()
  for(j in processing) {
    lab <- fmt(j)
    tw <- strwidth(lab,cex=.88); th <- strheight(lab,cex=.88)
    cand <- expand.grid(dx=c(.17,.30,.48,.72,1.02,1.35),
                        dy=c(0,.12,-.12,.24,-.24,.36,-.36,.50,-.50,.68,-.68),
                        side=c(1,-1))
    # Avoid far-away labels unless necessary.
    score <- sqrt(cand$dx^2+cand$dy^2)+ifelse(cand$side<0,.24,0)+.30*abs(cand$dy)
    cand <- cand[order(score),]
    found <- FALSE
    for(i in seq_len(nrow(cand))){
      q <- cand[i,]
      lx <- if(q$side==1) x[j]+q$dx else x[j]-q$dx-tw
      ly <- y[j]+q$dy
      b <- c(lx-pad,lx+tw+pad,ly-th/2-pad,ly+th/2+pad)
      # Keep the right-hand lane available for emergency placements.
      if(b[2]<=7.33 && allowed(b)){
        found <- TRUE; break
      }
    }
    if(!found){
      # 26 label slots in a branch-free lane. Choose closest available one.
      slots <- seq(1.12,11.52,length.out=28)
      for(ly in slots[order(abs(slots-y[j]))]){
        lx <- 7.48
        b <- c(lx-pad,lx+tw+pad,ly-th/2-pad,ly+th/2+pad)
        if(allowed(b)){found<-TRUE;break}
      }
    }
    if(!found) stop("Cannot place annotation without overlap for CAFE node ",ann$CAFE_ID[j])
    taken[[length(taken)+1L]] <- b
    placements[[as.character(j)]] <- c(x=lx,y=ly,width=tw,height=th,
      fallback=as.numeric(lx>=7.48))
  }
  mat <- do.call(rbind,placements[as.character(internal)])
  rownames(mat) <- as.character(internal)
  mat
}
pie <- function(cx,cy,a,b,r){
  if(a+b==0){
    symbols(cx,cy,circles=r,inches=FALSE,add=TRUE,fg="#777777",bg="white",lwd=.8)
    return(invisible(NULL))
  }
  end <- 2*pi*a/(a+b)
  wedge <- function(lo,hi,col){
    if(hi<=lo) return(invisible(NULL))
    t <- seq(lo,hi,length.out=100)
    polygon(c(cx,cx+r*cos(t)),c(cy,cy+r*sin(t)),col=col,border=NA)
  }
  wedge(0,end,expcol); wedge(end,2*pi,concol)
  if(a>0&&b>0){
    segments(cx,cy,cx+r,cy,col="white",lwd=.6)
    segments(cx,cy,cx+r*cos(end),cy+r*sin(end),col="white",lwd=.6)
  }
  t<-seq(0,2*pi,length.out=100)
  lines(cx+r*cos(t),cy+r*sin(t),col="white",lwd=.6)
}
# No top title, subtitle, metadata, or legend; bottom legend only.
# Positioned in physical inches to maintain round pies in all output formats.
draw <- function(){
  par(mar=c(0,0,0,0),xpd=FALSE,family="serif")
  plot.new()
  plot.window(xlim=c(0,W),ylim=c(0,H),xaxs="i",yaxs="i",asp=1)
  pos <- layout_labels()
  # Connect labels with short neutral leader lines; tree strokes remain crisp.
  for(j in internal){
    b<-pos[as.character(j),]
    target_x<-if(b["x"]>x[j]) b["x"]-.025 else b["x"]+b["width"]+.025
    dx<-target_x-x[j]; dy<-b["y"]-y[j]; d<-sqrt(dx*dx+dy*dy)
    if(d>.095) segments(x[j]+.095*dx/d,y[j]+.095*dy/d,target_x,b["y"],col=leadercol,lwd=.55)
  }
  segments(lines4[,1],lines4[,2],lines4[,3],lines4[,4],col=branchcol,lwd=1.35,lend=1)
  for(j in internal){
    b<-pos[as.character(j),]
    pie(x[j],y[j],ann$Increase[j],ann$Decrease[j],.095)
    text(b["x"],b["y"],fmt(j),adj=c(0,.5),cex=.88,col=textcol)
  }
  # Terminal pies and values have one row per fitted taxon, never a duplicated estimate.
  for(j in seq_len(n)){
    pie(tip_pie_x,y[j],ann$Increase[j],ann$Decrease[j],.135)
    text(tip_value_x,y[j],fmt(j),adj=c(0,.5),cex=1.03,col=textcol)
    if(j!=rep_tip){
      text(name_x,y[j],tip_genome[j],adj=c(0,.5),cex=1.07,col=textcol)
    } else {
      # Bracket explicitly links two display labels to the single representative.
      a<-name_y[representative]; b<-name_y[duplicate]
      bx<-name_x-.18
      segments(bx,b,bx,a,col="#737373",lwd=.9)
      segments(bx,a,bx+.10,a,col="#737373",lwd=.9)
      segments(bx,b,bx+.10,b,col="#737373",lwd=.9)
      text(name_x,a,representative,adj=c(0,.5),cex=1.07,col=textcol)
      text(name_x,b,paste0(duplicate,"*"),adj=c(0,.5),cex=1.07,col=textcol)
    }
  }
  # Bottom legend and concise scientific caption, outside tree area.
  legend(W/2,.78,xjust=.5,yjust=1,legend=c("Expansion","Contraction"),
         fill=c(expcol,concol),border=NA,bty="n",horiz=TRUE,cex=1.02,x.intersp=.7)
  text(W/2,.30,
    "* ND90Pr.ref shares the ND90Pr display position; only ND90Pr was fitted. 28 fitted taxa, 29 labels.",
    cex=.76,col="#4F4F4F")
  text(W/2,.12,"Relative chronogram (root age = 1); pies show reconstructed change in family counts, not significance.",
    cex=.76,col="#4F4F4F")
  invisible(pos)
}
# Record exact original and displayed label provenance.
display_rows <- data.frame(Display_order=seq_along(display),Genome=display,
  Modeled_taxon=ifelse(display==duplicate,representative,display),
  Status=ifelse(display==duplicate,"DISPLAY_ONLY_REFERENCE","FITTED"))
ix <- match(display,tip_genome)
display_rows$CAFE_ID <- ann$CAFE_ID[ix]
display_rows$Increase <- ann$Increase[ix]
display_rows$Decrease <- ann$Decrease[ix]
stopifnot(sum(!is.na(display_rows$CAFE_ID))==28,
          all(is.na(display_rows[display==duplicate,c("CAFE_ID","Increase","Decrease")])))
write.table(display_rows,file.path(out,"Display_29_Isolates.tsv"),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
write.table(ann,file.path(out,"Validated_54_Branch_Annotations.tsv"),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
stem <- "Bipolaris29_CAFE5_Publication"
for(ext in c("pdf","png","tiff")){
  dest <- file.path(out,paste0(stem,".",ext))
  if(ext=="pdf") pdf(dest,width=W,height=H,family="Times",pointsize=12)
  else if(ext=="png") png(dest,width=W,height=H,units="in",res=600,pointsize=12)
  else tiff(dest,width=W,height=H,units="in",res=600,compression="lzw",pointsize=12)
  placement <- tryCatch(draw(),finally=dev.off())
  if(ext=="pdf"){
    write.table(data.frame(Tree_Node=internal,CAFE_ID=ann$CAFE_ID[internal],placement),
      file.path(out,"Internal_Label_Layout.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
  }
  stopifnot(file.info(dest)$size>1000)
}
writeLines(c(
  "All 29 isolate labels displayed.",
  "28 fitted terminal taxa and 26 fitted internal incoming branches. Root has no incoming branch.",
  "ND90Pr.ref remains a display-only reference; no independent CAFE estimate was assigned.",
  "Original clade mapping and counts cross-validated; input topology and linear relative-time branch lengths preserved.",
  "No biological reanalysis performed; original files unchanged.",
  "Pies are constant size and represent proportions of reconstructed expanded/contracted families."
),file.path(out,"Figure_Methods.txt"))
# Save the exact script and a separate checksum manifest for the revised plot.
argv <- commandArgs(FALSE)
script <- sub("^--file=","",grep("^--file=",argv,value=TRUE)[1])
if(!is.na(script)) stopifnot(file.copy(script,file.path(out,basename(script))))
files <- sort(list.files(out,full.names=FALSE))
if(nzchar(Sys.which("sha256sum"))){
  oldwd <- getwd(); setwd(out)
  status <- system2("sha256sum",shQuote(files),stdout="SHA256SUMS.txt")
  if(status != 0) stop("Plot checksum generation failed")
  stopifnot(system2("sha256sum",c("-c","SHA256SUMS.txt"))==0)
  setwd(oldwd)
}
cat("\nREVISED PUBLICATION FIGURE: COMPLETE\n")
cat("Original isolate labels: 29\nFitted CAFE5 taxa: 28\nValidated branches: 54\n")
cat("One representative pie for ND90Pr / ND90Pr.ref display group.\n")
cat("Revised figures: ",out,"\n",sep="")
