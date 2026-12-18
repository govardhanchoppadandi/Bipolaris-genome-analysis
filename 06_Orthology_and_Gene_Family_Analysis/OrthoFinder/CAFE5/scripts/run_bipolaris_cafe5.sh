#!/usr/bin/env bash
# Bipolaris CAFE5, independent of previous OrthoFinder/RAxML files.
# Usage: EXPLORATORY=1 bash run_bipolaris_cafe5.sh
# PREPARE_ONLY=1 prepares/audits the inputs without fitting CAFE.
# Optional: CALIBRATED_TREE=/absolute/path/tree.nwk TIME_UNIT=Myr
#           CALIBRATION_NOTES=/absolute/path/justification.txt
#           CHRONOS_SMOOTH=1 MAX_COPIES=99 THREADS=4
set -euo pipefail
BASE="${BASE:-/mnt/d/Bipolaris_genomes/ORTHOFINDER}"
RES="$BASE/OrthoFinder_29genomes_chunked_2026/OrthoFinder_Fresh_Run/Results_Dec02"
STATS="$BASE/Bipolaris29_COMPARATIVE_GENOMICS/02_pan_proteome/Per_Genome_Statistics.tsv"
REF="$BASE/Bipolaris29_PHYLOGENOMICS/06_raxml/10_FINAL_PHYLOGENOMICS/02_reference_tree/Best_ML.nwk"
MEM="$RES/Orthogroups/Orthogroups.tsv"
RAW="$RES/Orthogroups/Orthogroups.GeneCount.tsv"
THREADS="${THREADS:-4}"
MAX_COPIES="${MAX_COPIES:-99}"
CHRONOS_SMOOTH="${CHRONOS_SMOOTH:-1}"
PREPARE_ONLY="${PREPARE_ONLY:-0}"
CALIBRATED_TREE="${CALIBRATED_TREE:-}"
TIME_UNIT="${TIME_UNIT:-relative-root-height-1}"
CALIBRATION_NOTES="${CALIBRATION_NOTES:-}"
EXPLORATORY="${EXPLORATORY:-0}"
[[ "$THREADS" =~ ^[1-9][0-9]*$ && "$MAX_COPIES" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid threads/copy cap"; exit 1; }
[[ "$PREPARE_ONLY" == 0 || "$PREPARE_ONLY" == 1 ]] || exit 1
if [[ -n "$CALIBRATED_TREE" ]]; then
  test -s "$CALIBRATED_TREE"
  test -s "$CALIBRATION_NOTES"
  [[ "$TIME_UNIT" != relative-root-height-1 && -n "$TIME_UNIT" ]] || { echo "Specify real dating units"; exit 1; }
  MODE=calibrated
else
  [[ "$EXPLORATORY" == 1 ]] || { echo "No calibrated tree supplied. Set EXPLORATORY=1 to explicitly run relative-time analysis."; exit 1; }
  MODE=exploratory
  TIME_UNIT=relative-root-height-1
fi
for f in "$MEM" "$RAW" "$STATS" "$REF"; do test -s "$f" || { echo "Missing: $f"; exit 1; }; done
echo "d4ed937ebb0a503b0e0da542a97e39eb07e77a378047c0647cee0659a90c0fba  $REF" | sha256sum -c -
command -v python3 >/dev/null
# Find R with ape and phangorn and CAFE5 without changing existing environments.
RS=()
CAFE=()
if [[ -n "${R_BIN:-}" ]]; then RS=("$R_BIN")
else
  for root in "$HOME/miniconda3" "$HOME/conda" "$HOME/miniforge3"; do
    for env in "$root"/envs/{cafe5,orthofinder_clean,bipolaris_downstream,bipolaris_of313}; do
      if [[ -x "$root/bin/conda" && -x "$env/bin/Rscript" ]] &&
         "$root/bin/conda" run -p "$env" Rscript -e 'stopifnot(requireNamespace("ape",quietly=TRUE), requireNamespace("phangorn",quietly=TRUE))' >/dev/null 2>&1; then
        RS=("$root/bin/conda" run --no-capture-output -p "$env" Rscript); break 2
      fi
    done
  done
  if (( ! ${#RS[@]} )) && command -v Rscript >/dev/null; then RS=(Rscript); fi
fi
(( ${#RS[@]} )) || { echo "Rscript with ape and phangorn required. See installation instruction."; exit 1; }
"${RS[@]}" -e 'stopifnot(requireNamespace("ape",quietly=TRUE),requireNamespace("phangorn",quietly=TRUE));cat("R packages PASS\n")'
if [[ -n "${CAFE_BIN:-}" ]]; then CAFE=("$CAFE_BIN")
else
  for root in "$HOME/miniconda3" "$HOME/conda" "$HOME/miniforge3"; do
    for env in "$root"/envs/{cafe5,orthofinder_clean,bipolaris_downstream,bipolaris_of313}; do
      if [[ -x "$root/bin/conda" && -x "$env/bin/cafe5" ]]; then
        CAFE=("$root/bin/conda" run --no-capture-output -p "$env" cafe5); break 2
      fi
    done
  done
  if (( ! ${#CAFE[@]} )) && command -v cafe5 >/dev/null; then CAFE=(cafe5); fi
fi
if [[ "$PREPARE_ONLY" == 0 ]]; then
  (( ${#CAFE[@]} )) || { echo "CAFE5 not available. Install in separate environment."; exit 1; }
fi
HOMEOUT="$BASE/Bipolaris29_CAFE5"
mkdir -p "$HOMEOUT"
RUN=$(mktemp -d "$HOMEOUT/Run_$(date -u +%Y%m%d_%H%M%SZ)_XXXXXX")
mkdir -p "$RUN"/{00_scripts,01_input,02_tree,03_QC,05_figures,06_summary}
cp -- "$0" "$RUN/00_scripts/run_bipolaris_cafe5.sh"
exec > >(tee "$RUN/pipeline.log") 2>&1
trap 'rc=$?; if ((rc!=0)); then echo "STOPPED (exit $rc). Evidence retained: $RUN"; fi' EXIT
echo "===== BIPOLARIS CAFE5 ====="
echo "$RUN"; date -u; free -h; df -h "$RUN"
printf 'Mode\t%s\nTime_unit\t%s\nThreads\t%s\nMax_copies\t%s\nChronos_smoothing\t%s\n' "$MODE" "$TIME_UNIT" "$THREADS" "$MAX_COPIES" "$CHRONOS_SMOOTH" > "$RUN/06_summary/Settings.tsv"
inputs=("$MEM" "$RAW" "$STATS" "$REF")
if [[ "$MODE" == calibrated ]]; then inputs+=("$CALIBRATED_TREE" "$CALIBRATION_NOTES"); cp "$CALIBRATION_NOTES" "$RUN/06_summary/Calibration_Notes.txt"; fi
sha256sum "${inputs[@]}" > "$RUN/03_QC/Source_SHA256SUMS.txt"
"${RS[@]}" -e 'library(ape);library(phangorn);sessionInfo()' > "$RUN/06_summary/R_environment.txt"
if (( ${#CAFE[@]} )); then
  "${CAFE[@]}" --help > "$RUN/06_summary/CAFE5_help.txt" 2>&1 || true
  "${CAFE[@]}" --version > "$RUN/06_summary/CAFE5_version.txt" 2>&1 || true
fi

cat > "$RUN/00_scripts/audit_membership.py" <<'PY'
import csv, sys
from pathlib import Path
mem, raw, stats, run = map(Path, sys.argv[1:])
qc, inp = run/'03_QC', run/'01_input'
def need(x,msg):
    if not x: raise ValueError(msg)
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f,delimiter='\t')
        fields=reader.fieldnames
        need(fields and len(fields)==len(set(fields)),f'Bad header {p}')
        rows=list(reader)
        need(all(None not in r and None not in r.values() for r in rows),f'Ragged rows {p}')
    return fields,rows
def write(p,header,rows):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header);w.writerows(rows)
_,stat=read(stats)
genomes=[r['Genome'] for r in stat]
need(len(genomes)==len(set(genomes))==29,'Expected 29 unique proteome labels')
keep=[g for g in genomes if g!='Bipsor_ND90Pr.ref']
need(len(keep)==28 and 'Bipsor_ND90Pr' in keep,'ND90Pr labels changed')
ali={g:f'T{i+1:02}' for i,g in enumerate(keep)}
fields,rows=read(mem)
need(set(fields)=={'Orthogroup',*genomes},'Membership columns differ from audit')
need(len(rows)==13832,'Expected exactly 13832 audited membership rows')
seen={g:set() for g in genomes}; counts={}
for row in rows:
    og=row['Orthogroup']
    need(og and og not in counts,'Repeated/blank orthogroup')
    ar=[]
    for g in genomes:
        genes=[x.strip() for x in row[g].split(',') if x.strip()]
        need(len(genes)==len(set(genes)) and not seen[g].intersection(genes),f'Duplicate member {og} {g}')
        seen[g].update(genes);ar.append(len(genes))
    need(sum(ar)>0,f'Empty orthogroup {og}')
    counts[og]=ar
need(sum(len(s) for s in seen.values())==305585,'Assigned protein count mismatch')
for i,r in enumerate(stat):
    g=genomes[i]
    need(len(seen[g])==int(r['Assigned_proteins']),f'Assigned count mismatch {g}')
    need(sum(v[i]>0 for v in counts.values())==int(r['Orthogroups_present']),f'Occupancy mismatch {g}')
    need(int(r['Total_proteins'])==int(r['Assigned_proteins'])+int(r['Unassigned_proteins']),f'Accounting mismatch {g}')
need(sum(int(r['Total_proteins']) for r in stat)==308532,'Input total mismatch')
need(sum(int(r['Unassigned_proteins']) for r in stat)==2947,'Unassigned total mismatch')
# Original GeneCount is archived, not silently treated as the audited matrix.
rf,rr=read(raw)
need(set(rf)=={'Orthogroup','Total',*genomes},'Unexpected GeneCount columns')
original={}
for r in rr:
    og=r['Orthogroup']; need(og and og not in original,'Duplicate raw OG')
    v=[int(r[g]) for g in genomes]; need(min(v)>=0 and sum(v)==int(r['Total']),f'Bad raw count {og}')
    original[og]=v
diff=[]
for og in sorted(set(original)|set(counts)):
    if og not in counts or og not in original:
        diff.append([og,'RAW_ONLY' if og in original else 'AUDITED_ONLY','','',''])
    else:
        for g,a,b in zip(genomes,original[og],counts[og]):
            if a!=b: diff.append([og,'COUNT_DIFFERENCE',g,a,b])
write(qc/'Original_vs_Membership_Counts.tsv',['Orthogroup','Status','Genome','Original_count','Audited_count'],diff)
write(inp/'Audited_Counts_29.tsv',['Orthogroup',*genomes],([og,*v] for og,v in counts.items()))
idx=[genomes.index(g) for g in keep]; a=genomes.index('Bipsor_ND90Pr'); b=genomes.index('Bipsor_ND90Pr.ref')
write(qc/'ND90Pr_Copy_Number_Differences.tsv',['Orthogroup','ND90Pr','ND90Pr.ref'],([og,v[a],v[b]] for og,v in counts.items() if v[a]!=v[b]))
write(inp/'Taxon_Map.tsv',['Genome','CAFE_Taxon'],ali.items())
write(inp/'Audited_Counts_28.tsv',['Orthogroup',*[ali[g] for g in keep]],([og,*[v[i] for i in idx]] for og,v in counts.items()))
print(f'Membership QC PASS: {len(counts)} groups, 305585 assigned proteins, 29 input labels.')
print(f'Raw vs audited matrix discrepancies: {len(diff)} records (separate report).')
print('CAFE input: ND90Pr retained, ND90Pr.ref excluded; no counts merged or imputed.')
PY
python3 "$RUN/00_scripts/audit_membership.py" "$MEM" "$RAW" "$STATS" "$RUN"

cat > "$RUN/00_scripts/prepare_tree.R" <<'RS'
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
RS
"${RS[@]}" "$RUN/00_scripts/prepare_tree.R" "$REF" "$RUN" "$MODE" "$CALIBRATED_TREE" "$CHRONOS_SMOOTH"

cat > "$RUN/00_scripts/filter_families.py" <<'PY'
import csv,sys
from pathlib import Path
from collections import Counter
run=Path(sys.argv[1]); cap=int(sys.argv[2]); inp=run/'01_input'; qc=run/'03_QC'
def read(p):
    with p.open(newline='') as f:
        r=csv.DictReader(f,delimiter='\t');return r.fieldnames,list(r)
def write(p,head,rows):
    with p.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(head);w.writerows(rows)
_,cl=read(qc/'Root_Clades.tsv'); side={r['CAFE_Taxon']:int(r['Root_side']) for r in cl}
head,rows=read(inp/'Audited_Counts_28.tsv'); taxa=head[1:]
if len(side)!=28 or set(side)!=set(taxa) or set(side.values())!={1,2}:raise ValueError('Root partition does not match counts')
kept=[]; excluded=[]; audit=[]; summary=Counter()
for r in rows:
    v=[int(r[t]) for t in taxa]; a=sum(int(r[t]) for t in taxa if side[t]==1); b=sum(int(r[t]) for t in taxa if side[t]==2)
    # Root-spanning families are eligible under the no-innovation assumption.
    reasons=[]
    if not sum(v):reasons.append('ABSENT_AFTER_PRUNING')
    if not a or not b:reasons.append('ABSENT_ONE_OR_BOTH_ROOT_SIDES')
    if max(v)>cap:reasons.append('LARGE_FAMILY')
    status=';'.join(reasons) if reasons else 'INCLUDED'
    summary[status]+=1
    audit.append([r['Orthogroup'],sum(x>0 for x in v),max(v),a,b,status])
    entry=['(null)',r['Orthogroup'],*v]
    (excluded if reasons else kept).append(entry)
h=['Desc','Family ID',*taxa]
write(inp/'Bipolaris28_CAFE_input.txt',h,kept);write(inp/'Excluded_Families.tsv',h,excluded)
write(qc/'Family_Filter_Audit.tsv',['Orthogroup','Occupancy','Max_count','Root_side_1_copies','Root_side_2_copies','Status'],audit)
write(qc/'Filter_Summary.tsv',['Status','Families'],sorted(summary.items()))
if not kept or len(kept)+len(excluded)!=13832:raise ValueError('Invalid filtering accounting')
print(f'CAFE input: {len(kept)} eligible families, {len(excluded)} excluded. Maximum per-taxon family size: {cap}.')
for k,v in sorted(summary.items()): print(k,v)
PY
python3 "$RUN/00_scripts/filter_families.py" "$RUN" "$MAX_COPIES"
sha256sum -c "$RUN/03_QC/Source_SHA256SUMS.txt"
if [[ "$PREPARE_ONLY" == 1 ]]; then
  echo "INPUT PREPARATION COMPLETE — no CAFE5 fitting performed"
  echo "Outputs: $RUN"
  exit 0
fi
echo "===== RUN CAFE5 BASE MODEL ====="
FULL="$RUN/04_CAFE5"
cmd=("${CAFE[@]}" -i "$RUN/01_input/Bipolaris28_CAFE_input.txt" -t "$RUN/02_tree/Bipolaris28_CAFE5_ultrametric.nwk" -o "$FULL" -p -P 0.05 -c "$THREADS")
printf '%q ' "${cmd[@]}" > "$RUN/06_summary/CAFE5_command.txt"; printf '\n' >> "$RUN/06_summary/CAFE5_command.txt"
if "${cmd[@]}" 2>&1 | tee "$RUN/CAFE5_execution.log"; then
  echo "CAFE5 process exited successfully"
else
  rc=$?; echo "CAFE5 failed: $rc"; exit "$rc"
fi
for f in Base_results.txt Base_family_results.txt Base_family_likelihoods.txt Base_asr.tre Base_clade_results.txt Base_change.tab Base_count.tab; do
  test -s "$FULL/$f" || { echo "Missing/empty CAFE result: $f"; exit 1; }
done
cat "$FULL/Base_results.txt"

cat > "$RUN/00_scripts/check_results.py" <<'PY'
import csv,sys,re,math
from pathlib import Path
run=Path(sys.argv[1]); full=run/'04_CAFE5'; inp=run/'01_input'; qc=run/'03_QC'
s=(full/'Base_results.txt').read_text()
def val(pattern,positive=False):
    m=re.search(pattern,s,re.I|re.M)
    if not m: raise ValueError('Missing fitted parameter: '+pattern)
    v=float(m.group(1))
    if not math.isfinite(v) or (positive and v<=0):raise ValueError('Non-finite/nonpositive result')
    return v
score=val(r'^\s*Model\s+Base\s+Result\s*:\s*(\S+)')
lam=val(r'^\s*Lambda\s*:\s*(\S+)',True)
with (inp/'Bipolaris28_CAFE_input.txt').open() as f:
    eligible={r['Family ID'] for r in csv.DictReader(f,delimiter='\t')}
lines=[x.strip() for x in (full/'Base_family_results.txt').read_text().splitlines() if x.strip()]
# Documented CAFE5 format: family ID, p-value, significant y/n.
result={}
for line in lines[1:]:
    parts=line.split()
    if len(parts)<3:raise ValueError('Unexpected family results row: '+line)
    og,p,flag=parts[:3]; p=float(p)
    if og not in eligible or og in result or not 0<=p<=1 or flag.lower() not in {'y','n'}:
        raise ValueError('Invalid family result: '+line)
    result[og]=(p,flag.lower())
if not result:raise ValueError('No evaluated family rows')
with (qc/'CAFE_Input_vs_Result.tsv').open('w') as f:
    f.write('Orthogroup\tP_value\tCAFE_significant\tStatus\n')
    for og in sorted(eligible):
        if og in result: f.write(f'{og}\t{result[og][0]}\t{result[og][1]}\tEVALUATED\n')
        else: f.write(f'{og}\t\t\tNOT_REPORTED\n')
# BH across all evaluated families; raw CAFE flag retained, no branch-level FDR claim.
ranked=sorted(result,key=lambda og:result[og][0]); m=len(ranked); q={}
bound=1.
for j in range(m-1,-1,-1):
    og=ranked[j];bound=min(bound,result[og][0]*m/(j+1));q[og]=bound
with (run/'06_summary/Family_P_values_BH.tsv').open('w') as f:
    f.write('Orthogroup\tRaw_P\tCAFE_significant\tBH_Q\n')
    for og in ranked:f.write(f'{og}\t{result[og][0]}\t{result[og][1]}\t{q[og]:.12g}\n')
z=f'Model score: {score}\nEstimated lambda: {lam}\nSubmitted families: {len(eligible)}\nEvaluated families: {m}\nNot reported: {len(eligible)-m}\nNominal CAFE significant: {sum(flag=="y" for _,flag in result.values())}\nBH q<=0.05: {sum(x<=.05 for x in q.values())}\nFinite-fit check: PASS (does NOT prove optimizer convergence or model adequacy)\n'
(run/'06_summary/CAFE5_Fit_Summary.txt').write_text(z);print(z)
PY
python3 "$RUN/00_scripts/check_results.py" "$RUN"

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
