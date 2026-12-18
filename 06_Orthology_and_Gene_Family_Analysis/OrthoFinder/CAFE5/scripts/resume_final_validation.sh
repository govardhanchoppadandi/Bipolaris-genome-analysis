

cat > "$RUN/00_scripts/plot_cafe5.R" <<'RS'
# Independently rerunnable: Rscript plot_cafe5.R RUN_DIR [FEATURES.tsv]
# Features.tsv must contain Genome and the columns in the emitted template.
library(ape)
args <- commandArgs(TRUE)
if(length(args)<1) stop("Supply run directory")
run <- normalizePath(args[1])
full <- file.path(run,"04_CAFE5")
out <- file.path(run,"05_figures")
dir.create(out,showWarnings=FALSE)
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
write.table(ann,file.path(out,"CAFE_Node_Annotations.tsv"),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
write.table(ann[seq_len(n),c("Genome","CAFE_ID","Increase","Decrease")],
  file.path(out,"CAFE_Tip_Changes.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
cat("CAFE IDs mapped by rooted descendant clades: 54/54 incoming branches PASS\n")

# Derive actual display order from the input chronogram rather than spreadsheet order.
pdf(temp <- tempfile(fileext=".pdf"))
plot.phylo(tr,use.edge.length=TRUE,show.tip.label=FALSE,show.node.label=FALSE,no.margin=TRUE)
p <- get("last_plot.phylo",envir=ape:::.PlotPhyloEnv); dev.off(); unlink(temp)
yy <- p$yy; y <- .075+(yy-min(yy[1:n]))/diff(range(yy[1:n]))*.79
xx <- p$xx/max(p$xx); od <- order(y[1:n],decreasing=TRUE)
stopifnot(length(xx)==nt,length(y)==nt,all(diff(y[od])<0))
settings <- read.delim(file.path(run,"06_summary/Settings.tsv"),header=FALSE,sep="\t")
mode <- settings$V2[settings$V1=="Mode"]
unit <- settings$V2[settings$V1=="Time_unit"]
rel <- mode=="exploratory"
fit <- readLines(file.path(run,"06_summary/CAFE5_Fit_Summary.txt"))
subline <- paste(grep("^Evaluated families:|^Estimated lambda:",fit,value=TRUE),collapse="  |  ")
featcols <- c("Genome_size_Mb","TE","RIP","LRAR","TE_RIP_overlap","Total_BGC",
              "NRPS","PKS","Hybrid","Terpene","Other_BGC","GH","GT","CE","PL","AA","CBM")
template <- data.frame(Genome=tip_genome[od])
for(nm in featcols) template[[nm]] <- NA_real_
write.table(template,file.path(out,"Genome_Features_Template.tsv"),sep="\t",quote=FALSE,row.names=FALSE,na="")
integrated <- length(args)>=2
if(integrated) {
  feat <- read.delim(args[2],check.names=FALSE,na.strings=c("","NA"))
  stopifnot(all(c("Genome",featcols)%in%names(feat)),!anyDuplicated(feat$Genome),
    !anyNA(feat$Genome),all(tip_genome%in%feat$Genome),all(feat$Genome%in%c(mp$Genome,"Bipsor_ND90Pr.ref")))
  feat <- feat[match(tip_genome,feat$Genome),c("Genome",featcols)]
  stopifnot(identical(feat$Genome,tip_genome))
  for(nm in featcols) {
    raw <- feat[[nm]]; v <- suppressWarnings(as.numeric(raw))
    if(any(!is.na(raw)&!is.finite(v))||any(v<0,na.rm=TRUE))stop("Invalid feature column: ",nm)
    feat[[nm]] <- v
  }
  for(nm in c("TE","RIP","LRAR","TE_RIP_overlap")) stopifnot(all(feat[[nm]]<=100,na.rm=TRUE))
  anti <- c("NRPS","PKS","Hybrid","Terpene","Other_BGC")
  dbc <- c("GH","GT","CE","PL","AA","CBM")
  for(nm in c("Total_BGC",anti,dbc)) stopifnot(all(feat[[nm]]==floor(feat[[nm]]),na.rm=TRUE))
  both <- complete.cases(feat[,c("Total_BGC",anti)])
  stopifnot(all(rowSums(feat[both,anti,drop=FALSE])==feat$Total_BGC[both]))
  write.csv(cbind(ann[od,c("Genome","CAFE_ID","Increase","Decrease")],feat[od,featcols]),
    file.path(out,"Integrated_Genome_Features_Data.csv"),row.names=FALSE,na="NA")
}
expcol <- "#E64B35"; concol <- "#35AFC5"
draw_pie <- function(x,y,a,b,r=.007) {
  # Match physical circle dimensions on wide devices.
  u <- par("usr"); pin <- par("pin"); ry <- r*(pin[1]/diff(u[1:2]))/(pin[2]/diff(u[3:4]))
  if(a+b==0) {symbols(x,y,circles=r,inches=FALSE,add=TRUE,fg="#A0A0A0",bg="white");return()}
  q<-2*pi*a/(a+b)
  sector<-function(l,h,col) {
    if(h<=l)return(invisible(NULL))
    t<-seq(l,h,length.out=80); polygon(c(x,x+r*cos(t)),c(y,y+ry*sin(t)),border="white",col=col,lwd=.5)
  }
  sector(0,q,expcol);sector(q,2*pi,concol)
}
fmt <- function(i) paste0("+",format(ann$Increase[i],big.mark=",",trim=TRUE)," / -",format(ann$Decrease[i],big.mark=",",trim=TRUE))
draw <- function(){
  par(mar=c(1,1,1,1),xpd=NA,family="sans")
  plot.new();plot.window(xlim=c(0,1),ylim=c(0,1),xaxs="i",yaxs="i")
  text(.02,.975,"Bipolaris | Gene-family expansion and contraction",font=2,adj=0,cex=1.35)
  text(.02,.94,paste0(subline," | 28 modeled isolates"),adj=0,cex=.83)
  text(.02,.915,if(rel) "EXPLORATORY: midpoint root, uncalibrated relative chronogram (root age = 1)" else paste("Calibrated chronogram; time units:",unit),adj=0,cex=.78,col="#555555")
  # Linear x coordinate: no nonlinear warping or alteration of fitted times.
  tree_end <- if(integrated) .19 else .36
  x <- .025+xx*(tree_end-.025)
  for(i in seq_len(nrow(tr$edge))) {
    a<-tr$edge[i,1]; b<-tr$edge[i,2]
    segments(x[a],y[b],x[b],y[b],col="#333333",lwd=1.1)
  }
  for(a in unique(tr$edge[,1])) {
    b<-tr$edge[tr$edge[,1]==a,2]
    segments(x[a],min(y[b]),x[a],max(y[b]),col="#333333",lwd=1.1)
  }
  ints<-setdiff((n+1):nt,root)
  # One separated annotation lane for internal nodes, preserving each pie at its node.
  ints<-ints[order(y[ints])]
  label_y<-seq(.075,.865,length.out=length(ints))
  valx<-if(integrated) .205 else .395
  piex<-if(integrated) .285 else .58
  tx<-if(integrated) .30 else .61
  nx<-if(integrated) .365 else .75
  text(valx,.89,"Internal + / -",adj=0,font=2,cex=.75)
  text(piex,.89,"Tips",font=2,cex=.75)
  text(nx,.89,"Genome",adj=0,font=2,cex=.75)
  for(i in seq_along(ints)) {
    k<-ints[i];segments(x[k]+.004,y[k],valx-.004,label_y[i],col="#BBBBBB",lwd=.55)
    text(valx,label_y[i],fmt(k),adj=c(0,.5),cex=.72)
  }
  for(k in ints) draw_pie(x[k],y[k],ann$Increase[k],ann$Decrease[k],r=if(integrated).0035 else .005)
  for(k in seq_len(n)) {
    draw_pie(piex,y[k],ann$Increase[k],ann$Decrease[k],r=if(integrated).004 else .007)
    text(tx,y[k],fmt(k),adj=c(0,.5),cex=.75)
    text(nx,y[k],tip_genome[k],adj=c(0,.5),cex=.78)
  }
  legend(.02,.052,c("Expansion","Contraction"),fill=c(expcol,concol),border=NA,bty="n",horiz=TRUE,cex=.75,x.intersp=.6)
  text(.02,.015,"Pie sectors: reconstructed counts of families changing on an incoming branch (not significance). No root pie; no independent ND90Pr.ref branch.",adj=0,cex=.66,col="#555555")
  if(integrated) {
    panels<-list("Genome\nMb"="Genome_size_Mb","TE %"="TE","RIP %"="RIP","LRAR %"="LRAR","TE-RIP %"="TE_RIP_overlap","Total\nBGC"="Total_BGC","antiSMASH"=anti,"dbCAN"=dbc)
    palette<-list("#355C8A","#7B3FA1","#E89A2B","#009E73","#777777","#333333",
      c("#D73027","#4575B4","#984EA3","#4DAF4A","#F0A202"),
      c("#2C7FB8","#7FCDBB","#F03B20","#88419D","#FDAE61","#41AB5D"))
    starts<-seq(.535,.945,length.out=8); width<-.047; h<-.016
    for(j in seq_along(panels)) {
      mtx<-as.matrix(feat[,panels[[j]],drop=FALSE])
      totals<-rowSums(mtx); mx<-max(c(1,totals[is.finite(totals)]))
      if(j%in%2:5) mx<-100
      x0<-starts[j]; text(x0+width/2,.89,names(panels)[j],cex=.68,font=2)
      for(i in seq_len(n)) {
        rect(x0,y[i]-h/2,x0+width,y[i]+h/2,col="#F0F0F0",border=NA)
        if(anyNA(mtx[i,])) {text(x0+width/2,y[i],"NA",cex=.55,col="#777777");next}
        pos<-x0
        for(v in seq_len(ncol(mtx))) {
          end<-pos+width*mtx[i,v]/mx
          rect(pos,y[i]-h/2,end,y[i]+h/2,col=palette[[j]][v],border=NA)
          pos<-end
        }
      }
      text(x0,.055,"0",cex=.54);text(x0+width,.055,format(round(mx,1),trim=TRUE),cex=.54)
    }
    legend(.53,.045,c("NRPS","PKS","Hybrid","Terpene","Other"),fill=palette[[7]],border=NA,bty="n",horiz=TRUE,cex=.58)
    legend(.77,.045,dbc,fill=palette[[8]],border=NA,bty="n",horiz=TRUE,cex=.58)
  }
}
stem <- if(integrated) "Bipolaris28_CAFE5_Integrated" else "Bipolaris28_CAFE5_Expansion_Contraction"
w <- if(integrated) 32 else 19
for(ext in c("pdf","png","tiff")) {
  file<-file.path(out,paste0(stem,".",ext))
  if(ext=="pdf") pdf(file,width=w,height=15)
  else if(ext=="png") png(file,width=w,height=15,units="in",res=350)
  else tiff(file,width=w,height=15,units="in",res=350,compression="lzw")
  draw();dev.off()
}
cat("R figures and annotation tables generated.\n")
RS
"${RS[@]}" "$RUN/00_scripts/plot_cafe5.R" "$RUN"
sha256sum -c "$RUN/03_QC/Source_SHA256SUMS.txt"
cat > "$RUN/06_summary/METHODS_AND_LIMITATIONS.md" <<EOF
# Bipolaris CAFE5 — gene-family size evolution
Mode: $MODE. Branch-time units: $TIME_UNIT.

- 29 proteomes and 13,832 membership-audited orthogroups were checked against per-genome totals. Counts were reconstructed from actual gene membership. Original GeneCount discrepancies are retained separately.
- The verified 28-taxon WAG+FC+I+R3 RAxML-NG reference topology was used. ND90Pr.ref was omitted from the model because its concatenated sequence matches ND90Pr; copy-number differences remain documented. No merging, artificial terminal branch or independently inferred 29th CAFE taxon.
- Exploratory mode uses midpoint rooting and correlated-rate chronos smoothing ($CHRONOS_SMOOTH), with root age fixed at 1. This is a sensitivity-dependent relative chronogram, NOT an absolute divergence-time estimate. In calibrated mode the supplied calibration and real-time units must be scientifically justified independently.
- Families absent on either side of the selected root were excluded under the ancestral-presence assumption. Families with more than $MAX_COPIES copies in any modeled genome were set aside to reduce numerical instability; all exclusions and original counts are retained. Constant families remain eligible. Unassigned proteins are not families.
- Base model: one shared birth/death rate, fitted lambda and Poisson root distribution; nominal family-level threshold 0.05. BH q-values are separate exploratory adjustments across reported families.
- Finite fitted score and positive lambda are necessary checks, not proof of optimizer convergence or biological adequacy. Examine CAFE log and test alternative roots, chronogram smoothing, count caps, annotation error model and rate heterogeneity before final biological claims. Earlier phylogeny had low support at some branches, very low gene concordance and formal bootstrap nonconvergence.
- Pies show inferred changes for modeled families, not counts of statistically significant branches. IDs are mapped to exact descendant clades using CAFE ASR labels. Tree x coordinates are linear in model time. Missing genome feature measurements must not be silently treated as zeros.
- No original biological input or Git repository was modified. This run is separate from earlier OrthoFinder analysis.
- References: https://github.com/hahnlab/CAFE5 and https://github.com/hahnlab/CAFE5/blob/master/docs/tutorial/tutorial.md
EOF
find "$FULL" -maxdepth 1 -type f -printf '%s bytes\t%f\n' | sort > "$RUN/06_summary/CAFE5_Output_Inventory.tsv"
(
  cd "$RUN"
  find 00_scripts 01_input 02_tree 03_QC 04_CAFE5 05_figures 06_summary -type f -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS.txt
  sha256sum -c SHA256SUMS.txt > CHECKSUM_VALIDATION.log
)
echo "===== CAFE5 OUTPUT AND FIGURE VALIDATION COMPLETE ====="
cat "$RUN/06_summary/CAFE5_Fit_Summary.txt"
echo "Mode: $MODE; original inputs unchanged."
echo "Outputs: $RUN"
echo "Review optimizer, rooting, dating assumptions and sensitivity before publication."
