library(ape)
library(phangorn)
a <- commandArgs(TRUE)
ref <- a[1]; run <- a[2]; mode <- a[3]; calibrated <- a[4]; smooth <- as.numeric(a[5])
stopifnot(is.finite(smooth),smooth>0)
mp <- read.delim(file.path(run,"01_input/Taxon_Map.tsv"),check.names=FALSE)
orig <- read.tree(ref)
check <- function(t, rooted=FALSE, ultrametric=FALSE) {
  stopifnot(inherits(t,"phylo"),Ntip(t)==28,!anyDuplicated(t$tip.label),
    setequal(t$tip.label,mp$Genome),is.binary(t),
    length(t$edge.length)==nrow(t$edge),all(is.finite(t$edge.length)),all(t$edge.length>0))
  if(rooted) stopifnot(is.rooted(t),t$Nnode==27)
  if(ultrametric) stopifnot(is.ultrametric(t,tol=1e-8))
}
# Compare unrooted splits independently of edge order and root.
du <- function(t) {
  n <- Ntip(t); children <- split(t$edge[,2],t$edge[,1])
  descendants <- function(k) if(k<=n) t$tip.label[k] else unlist(lapply(children[[as.character(k)]],descendants),use.names=FALSE)
  v <- vapply(t$edge[,2],function(k){
    x <- sort(descendants(k)); y <- sort(setdiff(t$tip.label,x))
    if(min(length(x),length(y))<2) return("")
    p <- paste(x,collapse=","); q <- paste(y,collapse=",")
    if(length(x)<length(y)||(length(x)==length(y)&&p<q)) p else q
  },"")
  sort(unique(v[nzchar(v)]))
}
check(orig); original_splits <- du(orig); stopifnot(length(original_splits)==25)
if(mode=="exploratory") {
  orig$node.label <- NULL; orig$root.edge <- NULL
  tr <- phangorn::midpoint(orig)
  check(tr,TRUE); stopifnot(identical(du(tr),original_splits))
  write.tree(tr,file.path(run,"02_tree/Bipolaris28_midpoint_rooted.nwk"),digits=16)
  # Relative dating only: enforce root age 1 with a correlated-rates penalized likelihood model.
  ca <- makeChronosCalib(tr,node="root",age.min=1,age.max=1)
  tr <- withCallingHandlers(chronos(tr,lambda=smooth,model="correlated",calibration=ca),
    warning=function(w) {
      if(grepl("converg|iteration limit|false convergence",conditionMessage(w),ignore.case=TRUE))
        stop("chronos optimization warning: ",conditionMessage(w))
    })
  cat("chronos fit diagnostics:\n"); print(tr)
} else {
  tr <- read.tree(calibrated)
}
check(tr,TRUE,TRUE); stopifnot(identical(du(tr),original_splits))
depth <- node.depth.edgelength(tr)[seq_len(28)]
cat("Root-to-tip min/max:",range(depth),"\n")
cat("Positive branch range:",range(tr$edge.length),"\n")
cat("Minimum / total root height:",min(tr$edge.length)/mean(depth),"\n")
if(mode=="exploratory") stopifnot(max(abs(depth-1))<1e-7)
tr$node.label <- NULL; tr$root.edge <- NULL
write.tree(tr,file.path(run,"02_tree/Bipolaris28_ultrametric.nwk"),digits=16)
tr$tip.label <- mp$CAFE_Taxon[match(tr$tip.label,mp$Genome)]
dest <- file.path(run,"02_tree/Bipolaris28_CAFE5_ultrametric.nwk")
write.tree(tr,dest,digits=16)
test <- read.tree(dest)
stopifnot(is.rooted(test),is.binary(test),is.ultrametric(test,tol=1e-8),
  all(test$edge.length>0),setequal(test$tip.label,mp$CAFE_Taxon))
root <- setdiff(test$edge[,1],test$edge[,2]); stopifnot(length(root)==1)
children <- split(test$edge[,2],test$edge[,1])
tips <- function(k) if(k<=28) test$tip.label[k] else unlist(lapply(children[[as.character(k)]],tips),use.names=FALSE)
groups <- children[[as.character(root)]]; stopifnot(length(groups)==2)
a1 <- tips(groups[1]); a2 <- tips(groups[2])
write.table(data.frame(CAFE_Taxon=c(a1,a2),Root_side=rep(1:2,c(length(a1),length(a2)))),
  file.path(run,"03_QC/Root_Clades.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(data.frame(CAFE_Taxon=test$tip.label,Root_to_tip=node.depth.edgelength(test)[1:28]),
  file.path(run,"03_QC/Tree_Tip_Depths.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
cat("Tree QC PASS: 28 tips; 27 internal nodes; 54 branches; same 25 unrooted splits.\n")
