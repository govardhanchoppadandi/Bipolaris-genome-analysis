#!/usr/bin/env python3
"""Build a read-only, figure-free OrthoFinder GitHub submission package.
Python 3.9+; standard library only. Never launches biological analyses or git.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import math
import os
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath
import re
import shutil
import sys
import tempfile
import zipfile

PROJECTS = ('OrthoFinder_29genomes_chunked_2026','Bipolaris29_PHYLOGENOMICS','Bipolaris29_COMPARATIVE_GENOMICS')
PREVIOUS = 'Bipolaris29_GitHub_20261217_141107Z_hkfe53ay'
FINAL = 'FinalVerified_UFuH63'
BOOSTER = 'BoosterQC_Hakqcm'
GCF = 'Unrooted_GCF_DaTxDl'
EXPECTED_CATS = {'Core':(6314,187046),'Soft_core':(1712,48559),'Shell':(3046,62451),'Cloud':(2702,7361),'Isolate_specific':(58,168)}
# Previously independently verified input and model hashes. Large inputs are
# hashed in place, not included in the public-facing archive.
KNOWN = {
 '07_Model_Comparison/00_input/Bipolaris28_Model_Test.fa':'6378bf981c3d24e500ae5ceaca69323c04ce238bbbc2c53f5afa67093f30c1cd',
 '07_Model_Comparison/00_input/Bipolaris28_Model_Test.nwk':'d6381bc6a44f2580e1996f3f041972ff0374145f1d0ee372549c23bbcc8dd60c',
 '07_Model_Comparison/04_MOOSE_2026/Bipolaris_MOOSE.raxml.moose.bestModel':'7efb07d6c127fc38861db24b24831409e504a7fd82e57999a8ca5fa2e3805b6e',
 '07_Model_Comparison/04_MOOSE_2026/Bipolaris_MOOSE.raxml.moose.json':'d8f367f80d6d8bacf5b5f08e73c911436b9efe371ecfe68c518f161df349e87e',
 '07_Model_Comparison/04_MOOSE_2026/Bipolaris_MOOSE.raxml.rba':'a1b611eaf89111c281b77e32531116b3d7193cc9b9e4c634a6307361623e61c3',
 '09_Adaptive_ML_WAG/Bipolaris28_Adaptive_ML_Run04.raxml.bestTree':'d4ed937ebb0a503b0e0da542a97e39eb07e77a378047c0647cee0659a90c0fba',
 '09_Adaptive_ML_WAG/Bipolaris28_Adaptive_ML_Run04.raxml.bestModel':'44c54eeeab079e0fbb8574e664bcec6f6a6ab0388f63945ea1f84243a412bcc1',
 '10_FINAL_PHYLOGENOMICS/02_reference_tree/Best_ML.nwk':'d4ed937ebb0a503b0e0da542a97e39eb07e77a378047c0647cee0659a90c0fba',
 '10_FINAL_PHYLOGENOMICS/02_reference_tree/Best_ML.model':'44c54eeeab079e0fbb8574e664bcec6f6a6ab0388f63945ea1f84243a412bcc1',
}
MAX_BYTES = 40*1024*1024
SOURCE_EXT = {'.sh','.bash','.py','.r','.rmd','.qmd','.pl','.awk','.smk','.nf','.jl','.ps1','.bat','.cmd'}
SOURCE_NAMES = {'Snakefile','Makefile','Dockerfile','environment.yml','environment.yaml','requirements.txt','pyproject.toml','nextflow.config'}
TABLE_EXT = {'.tsv','.csv','.txt','.json','.log','.md','.nwk','.newick','.tree','.tre','.nex','.model','.stat','.branch'}
PRUNE = {'WorkingDirectory','InputProteomes','OrthoFinder_Fresh_Run','Orthogroup_Sequences','Single_Copy_Orthologue_Sequences','MultipleSequenceAlignments','Orthologues','Gene_Trees','Resolved_Gene_Trees','__pycache__','node_modules','site-packages','conda-meta','venv'}
SECRET = re.compile(r"(?i)(gh[pousr]_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}|-----BEGIN (?:[A-Z]+ )?PRIVATE KEY-----|https?://[^/\s:@]+:[^/\s@]+@|\b(?:api[_-]?key|access[_-]?token|password|secret)\s*=\s*[\"'][^\"'\n]{8,})")

def need(condition,msg):
    if not condition: raise RuntimeError(msg)

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()

def read(p):
    return p.read_text(encoding='utf-8-sig')

def tsv(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def write_tsv(p,header,rows):
    p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header);w.writerows(rows)

def manifest(folder,filename,minimum=1):
    """Validate source manifest paths and hashes without permitting path escape."""
    entries={}
    folder=folder.resolve()
    for line in read(folder/filename).splitlines():
        if not line.strip():continue
        m=re.fullmatch(r'([0-9a-fA-F]{64}) [ *](.+)',line)
        need(m is not None,f'Malformed checksum line: {folder/filename}')
        h,rel=m.groups();rel=rel.replace('\\','/')
        pure=PurePosixPath(rel)
        need(not pure.is_absolute() and '..' not in pure.parts and ':' not in rel,f'Unsafe checksum path: {rel}')
        rel=pure.as_posix()
        p=folder/rel
        need(p.is_file() and not p.is_symlink() and p.resolve().is_relative_to(folder),f'Missing or unsafe manifest entry: {p}')
        need(rel not in entries,f'Duplicate manifest entry: {rel}')
        need(sha(p)==h.lower(),f'Checksum mismatch: {p}')
        entries[rel]=h.lower()
    need(len(entries)>=minimum,f'Unexpectedly short manifest: {folder/filename}')
    print(f'CHECKSUM PASS: {folder.name} ({len(entries)} files)',flush=True)
    return entries

def walk(folder,prune=PRUNE):
    if not folder.is_dir():return
    for root,dirs,names in os.walk(folder,followlinks=False):
        dirs[:]=sorted(d for d in dirs if not d.startswith('.') and d not in prune and not (Path(root)/d).is_symlink())
        for name in sorted(names):
            p=Path(root,name)
            if not name.startswith('.') and p.is_file() and not p.is_symlink():yield p

def table_candidate(p):
    nm=p.name.lower()
    if any(x in nm for x in ('.bootstrapmsa.','.tmp','.ckp','.rba','pipeline.lock')):return False
    return p.suffix.lower() in TABLE_EXT or nm.endswith(('.besttree','.bestmodel','.support','.supporttbe','.supportsh','.supportebg','.bootstraps'))

class Collector:
    def __init__(self,base,dest):
        self.base=base;self.dest=dest;self.records=[];self.skips=[];self.copied=set()
    def copy(self,p,rel,required=False,expected=None):
        p=Path(p);rel=Path(rel)
        need(not rel.is_absolute() and '..' not in rel.parts,f'Unsafe destination: {rel}')
        key=rel.as_posix()
        if key in self.copied:return
        def skip(reason):
            self.skips.append((str(p),key,reason))
            if required:raise RuntimeError(f'Required evidence {p}: {reason}')
        if not p.is_file():return skip('NOT_FOUND')
        if p.is_symlink():return skip('SYMLINK')
        if p.stat().st_size>MAX_BYTES:return skip('OVERSIZE_40_MIB; keep external')
        data=p.read_bytes()
        if b'\0' in data:return skip('BINARY_CONTENT')
        if SECRET.search(data.decode('utf-8',errors='replace')):return skip('POSSIBLE_CREDENTIAL; manual review')
        digest=hashlib.sha256(data).hexdigest()
        need(expected is None or expected==digest,f'Source changed after manifest verification: {p}')
        dest=self.dest/rel;dest.parent.mkdir(parents=True,exist_ok=True)
        need(not dest.exists(),f'Destination already exists: {dest}')
        dest.write_bytes(data)
        need(sha(dest)==digest==sha(p),f'Copy checksum mismatch: {p}')
        self.copied.add(key)
        original=str(p.relative_to(self.base)) if p.is_relative_to(self.base) else str(p)
        self.records.append((original,key,len(data),digest))
    def original(self,p,group,required=False):
        self.copy(p,Path(group)/p.relative_to(self.base),required)
    def snapshot(self,folder,filename,entries,dest):
        for name,h in entries.items():self.copy(folder/name,Path(dest)/name,True,h)
        self.copy(folder/filename,Path(dest)/filename,True)
        manifest(self.dest/dest,filename,len(entries))

def audit_inputs(base,previous,final,booster,gcf,res,out,rax):
    prev=manifest(previous,'SHA256SUMS',41)
    ff=manifest(final,'SHA256SUMS.txt',29)
    bb=manifest(booster,'SHA256SUMS.txt',10)
    required_final={'Bipolaris28_Best_ML.nwk','Bipolaris28_Best_Model.txt','Bipolaris28_FBP_1000.nwk','Bipolaris28_TBE_1000_Independent.nwk','Bipolaris28_SH_aLRT_1000.nwk','Bipolaris28_EBG.nwk','Bipolaris28_gCF_4872.nwk','Bipolaris29_Duplicate_Display_Only.nwk','Validated_1000_Bootstrap_Trees.nwk','Branch_Support_Comparison.tsv','Final_Phylogenomics_Summary.txt','Bootstrap_Convergence.log'}
    required_booster={'Bipolaris28_Booster_FBP1000.nwk','Bipolaris28_Booster_TBE1000.nwk','Booster_Branch_Validation.tsv','Bootstrap_Batch_Stability.tsv','Booster_Final_Validation.txt'}
    need(required_final<=set(ff),f'Final manifest lacks {required_final-set(ff)}')
    need(required_booster<=set(bb),f'Booster manifest lacks {required_booster-set(bb)}')
    message=read(booster/'Booster_Final_Validation.txt')
    need('TBE cross-validation: PASS' in message and 'FBP cross-validation: PASS' in message,'Booster validation not PASS')
    need('Original bootstrap convergence: NOT CONVERGED' in message,'Unexpected convergence status; review actual results')
    need(read(final/'Validated_1000_Bootstrap_Trees.nwk').count(';')==1000,'Expected 1000 tree terminators')
    need(read(gcf/'Unrooted_4872_Gene_Trees.nwk').count(';')==4872,'Expected 4872 gene-tree terminators')
    validation=tsv(gcf/'IQTree_gCF_Cross_Validation.tsv')
    need(len(validation)==25 and all(r['Status']=='PASS' for r in validation),'IQ-TREE gCF cross-validation not 25/25 PASS')
    branches=tsv(final/'Branch_Support_Comparison.tsv')
    need(len(branches)==25 and len({r['Branch'] for r in branches})==25,'Unexpected branch support table')
    checks=[]
    for rel,expected in KNOWN.items():
        p=rax/rel
        need(p.is_file() and sha(p)==expected,f'Known input/model checksum mismatch: {p}')
        checks.append((p.relative_to(base).as_posix(),expected,p.stat().st_size,'PASS'))
    if '10_FINAL_PHYLOGENOMICS/02_reference_tree/Best_ML.nwk' in KNOWN:
        need(sha(final/'Bipolaris28_Best_ML.nwk')==KNOWN['10_FINAL_PHYLOGENOMICS/02_reference_tree/Best_ML.nwk'],'Final reference tree changed')
    pan=tsv(out/'02_pan_proteome/Pan_Proteome_Summary.tsv')
    need(len(pan)==5 and {r['Category']:(int(r['Orthogroups']),int(r['Proteins'])) for r in pan}==EXPECTED_CATS,'Audited pan-proteome differs')
    gen=tsv(out/'02_pan_proteome/Per_Genome_Statistics.tsv')
    need(len(gen)==29 and len({r['Genome'] for r in gen})==29,'Expected 29 comparative genomes')
    need(sum(int(r['Assigned_proteins']) for r in gen)==305585 and sum(int(r['Total_proteins']) for r in gen)==308532,'Audited protein totals differ')
    dup=tsv(res/'Gene_Duplication_Events/Duplications.tsv')
    supports=[float(r['Support']) for r in dup]
    need(len(dup)==4853 and all(math.isfinite(x) and 0<=x<=1 for x in supports) and sum(x>=.98 for x in supports)==2316,'Recorded duplication counts differ')
    # Empty fields are counted for transparency only. No duplication pairs are constructed.
    blank=sum(not (r['Genes 1'] or '').strip() or not (r['Genes 2'] or '').strip() for r in dup)
    print(f'RECORDED RESULTS CHECK: PASS (1000 bootstrap trees, 4872 gene trees, 25 branches; {blank} duplication rows with at least one blank daughter)',flush=True)
    return prev,ff,bb,checks,blank

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--base',type=Path,default=Path(r'D:\Bipolaris_genomes\ORTHOFINDER') if os.name=='nt' else Path('/mnt/d/Bipolaris_genomes/ORTHOFINDER'))
    ap.add_argument('--previous-repo',type=Path)
    ap.add_argument('--output-parent',type=Path)
    args=ap.parse_args()
    base=args.base.resolve();project,work,out=(base/k for k in PROJECTS)
    previous=(args.previous_repo or base/PREVIOUS).resolve()
    res=project/'OrthoFinder_Fresh_Run/Results_Dec02';rax=work/'06_raxml';phy=out/'08_phylogenomics'
    final=phy/'07_final_trees'/FINAL;booster=phy/'07_final_trees'/BOOSTER;gcf=phy/'06_gCF'/GCF
    for p in (project,work,out,previous,res,final,booster,gcf):need(p.is_dir(),f'Missing project directory: {p}')
    parent=(args.output_parent or base).resolve()
    need(not any(parent.is_relative_to(p) for p in (project,work,out,previous)),'Choose an output folder outside the source project directories')
    prev,ff,bb,checks,blank=audit_inputs(base,previous,final,booster,gcf,res,out,rax)
    parent.mkdir(parents=True,exist_ok=True)
    stamp=datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%SZ')
    repo=Path(tempfile.mkdtemp(prefix=f'Bipolaris29_OrthoFinder_GitHub_FINAL_{stamp}_',dir=parent))
    print(f'Building: {repo}',flush=True)
    c=Collector(base,repo)
    c.snapshot(previous,'SHA256SUMS',prev,'historical_snapshot')
    c.snapshot(final,'SHA256SUMS.txt',ff,'results/phylogenomics/FinalVerified')
    c.snapshot(booster,'SHA256SUMS.txt',bb,'results/phylogenomics/BoosterQC')
    # gCF: named outputs and any accompanying small audit files, no rerun.
    required_gcf={'Unrooted_4872_Gene_Trees.nwk','Bipolaris_gCF.cf.tree','Bipolaris_gCF.cf.branch','Bipolaris_gCF.cf.stat','IQTree_gCF_Cross_Validation.tsv'}
    for name in sorted(required_gcf):c.copy(gcf/name,Path('results/phylogenomics/gCF')/name,True)
    for p in walk(gcf):
        if table_candidate(p) or p.suffix.lower() in SOURCE_EXT:c.copy(p,Path('results/phylogenomics/gCF')/p.relative_to(gcf))
    for m in ('SHA256SUMS.txt','SHA256SUMS'):
        if (gcf/m).is_file():
            entries=manifest(gcf,m)
            for name,h in entries.items():c.copy(gcf/name,Path('results/phylogenomics/gCF')/name,True,h)
            c.copy(gcf/m,Path('results/phylogenomics/gCF')/m,True)
            manifest(repo/'results/phylogenomics/gCF',m,len(entries))
            break
    # Current code, including saved recovery/finalization scripts, plus environment configs.
    for p in (project,work,out):
        for f in walk(p):
            if f.suffix.lower() in SOURCE_EXT or f.name in SOURCE_NAMES or (f.parent.name in {'00_scripts','scripts','Scripts'} and (f.suffix.lower() in {'.yml','.yaml','.json','.toml','.cfg','.ini'} or f.name.endswith('_explicit.txt'))):
                c.original(f,'current_source_snapshot')
    # Known primary result tables from OrthoFinder; full HOG and orthologue datasets
    # are intentionally left on disk. Raw statistics are preserved separately.
    for name in ('Orthogroups/Orthogroups.tsv','Orthogroups/Orthogroups.GeneCount.tsv','Orthogroups/Orthogroups_SingleCopyOrthologues.txt','Orthogroups/Orthogroups_UnassignedGenes.tsv','Comparative_Genomics_Statistics/Statistics_Overall.tsv','Comparative_Genomics_Statistics/Statistics_PerSpecies.tsv','Gene_Duplication_Events/Duplications.tsv'):
        c.copy(res/name,Path('results/orthofinder_original')/name,True)
    for d in ('Comparative_Genomics_Statistics','Gene_Duplication_Events','Species_Tree'):
        for p in walk(res/d):
            if table_candidate(p):c.copy(p,Path('results/orthofinder_original')/p.relative_to(res))
    # Audited comparative tables (usable later in R); no image/sequence files.
    for d in sorted(out.iterdir()):
        if d.is_dir() and re.match(r'^(0[1-7]|09|10|11)_',d.name):
            for p in walk(d):
                if table_candidate(p):c.copy(p,Path('results/comparative_genomics')/p.relative_to(out))
    for name in ('02_pan_proteome/Pan_Proteome_Summary.tsv','02_pan_proteome/Per_Genome_Statistics.tsv'):
        c.copy(out/name,Path('results/comparative_genomics')/name,True)
    # Model selection, preliminary/selected ML searches, sensitivity and alignment QC.
    for rel in ('07_Model_Comparison/04_MOOSE_2026','09_Adaptive_ML_WAG','10_FINAL_PHYLOGENOMICS/01_ML_comparison','10_FINAL_PHYLOGENOMICS/02_reference_tree','10_FINAL_PHYLOGENOMICS/03_QC_sensitivity'):
        for p in walk(rax/rel):
            if table_candidate(p):c.copy(p,Path('results/phylogenomics/model_and_ML')/p.relative_to(rax))
    for rel in ('07_Model_Comparison/04_MOOSE_2026/Bipolaris_MOOSE.raxml.moose.bestModel','07_Model_Comparison/04_MOOSE_2026/Bipolaris_MOOSE.raxml.moose.json','07_Model_Comparison/04_MOOSE_2026/Bipolaris_MOOSE.raxml.log','10_FINAL_PHYLOGENOMICS/01_ML_comparison/Adaptive_ML_Ranking.tsv','10_FINAL_PHYLOGENOMICS/01_ML_comparison/RF_Distance_Matrix.tsv'):
        c.copy(rax/rel,Path('results/phylogenomics/model_and_ML')/rel,True)
    c.copy(rax/'07_Model_Comparison/00_input/Bipolaris28_Model_Test.nwk','results/phylogenomics/model_and_ML/07_Model_Comparison/00_input/Bipolaris28_Model_Test.nwk',True)
    for d in (work/'08_statistics',work/'10_checkpoints',work/'09_logs',out/'12_logs',phy/'01_bootstrap_batches',phy/'05_gene_trees',phy/'06_gCF'):
        # Exclude per-locus trees in arbitrary folders; collect only audit/report or bootstrap batch logs.
        if d==phy/'06_gCF':
            roots=[p for p in d.iterdir() if p.is_dir() and p.name.startswith('Polytomy_Audit_')] if d.is_dir() else []
            candidates=(p for root in roots for p in walk(root))
        elif d==phy/'05_gene_trees':
            candidates=(p for p in d.iterdir() if p.is_file()) if d.is_dir() else ()
        elif d==phy/'01_bootstrap_batches':
            candidates=(p for p in d.iterdir() if p.is_file() and re.fullmatch(r'Bootstrap_\d{3}\.raxml\.(log|bootstraps)',p.name)) if d.is_dir() else ()
        else:candidates=walk(d)
        for p in candidates:
            if table_candidate(p) or p.suffix.lower() in SOURCE_EXT:c.original(p,'audit_and_run_records')
    docs=repo/'docs';docs.mkdir(exist_ok=True)
    write_tsv(docs/'Verified_Input_Model_SHA256.tsv',['Original_path','SHA256','Bytes','Status'],checks)
    write_tsv(docs/'Source_Inventory.tsv',['Original_path','Repository_path','Bytes','SHA256'],c.records)
    write_tsv(docs/'Skipped_Files_Review.tsv',['Original_path','Intended_repository_path','Reason'],c.skips)
    (repo/'README.md').write_text(f"""# OrthoFinder comparative genomics and phylogenomics of Bipolaris

This module is independent of the OrthoVenn3 analysis in the parent repository.
It preserves saved analysis code, documented original commands, model-selection
evidence, validated outputs, and comparative tables for 29 input proteomes.
Figures are intentionally deferred for later R plotting.

## Contents
- `historical_snapshot/`: byte-for-byte previous source and methods snapshot,
  including historical 950/1000 bootstrap status. That earlier status is superseded
  by the current 1000/1000 evidence. See its `docs/METHODS_QC_MODEL_SELECTION.md`
  and `validation/verify_bipolaris_model_selection.py`.
- `current_source_snapshot/`: current saved scripts, preserving project-relative paths.
- `results/orthofinder_original/`: original OrthoFinder tables; not the reconciled audited totals.
- `results/comparative_genomics/`: audited pan-proteome, distribution, copy number,
  overlap and accumulation tables where present, for subsequent R plotting.
- `results/phylogenomics/`: MOOSE model selection and ML search logs, final
  trees, 1000 conventional bootstrap trees, Booster and gCF cross-validation.
- `audit_and_run_records/`: selected existing QC reports, logs and checkpoints.
- `docs/FINAL_RESULTS_AND_LIMITATIONS.md`: current results, methods and caveats.
- `docs/Source_Inventory.tsv`, `docs/Skipped_Files_Review.tsv`: provenance and exclusions.
- `SHA256SUMS`: package integrity manifest.

## Current scientific status
See the final results document. Maximum likelihood used 28 nonredundant taxa
from 29 labeled proteomes. Branch supports are not all strong; formal bootstrap
convergence was not reached. Biological rooting was not established.

## Reproducibility
The original code is unchanged and may use local WSL paths/checkpoints.
Do not run historical scripts as a single pipeline without inspecting them.
Full input proteomes, sequence alignments, binary alignment files, bootstrap
replicate alignments and complete per-locus/HOG/orthologue datasets are not
included. Original input/model hashes are in `docs/Verified_Input_Model_SHA256.tsv`.
The historical methods and command notes distinguish saved source from
reconstructed invocations; terminal commands never saved may be missing.
Add exact accession information, permitted dataset links, citations and license
before public release. No GitHub login credentials should be uploaded.

Verify before editing: `sha256sum -c SHA256SUMS`.

Snapshot UTC: {stamp}. The generator copied existing results only. No biological
analysis, plotting, Git commit, or push was performed.
""",encoding='utf-8')
    (docs/'FINAL_RESULTS_AND_LIMITATIONS.md').write_text(f"""# Current final results and limitations

This document supersedes earlier snapshot progress statements. Original
historical documents and scripts are unchanged.

| Analysis | Verified or recorded outcome |
|---|---|
| Comparative inputs | 29 labeled proteomes, 308,532 proteins |
| Membership-audited orthogroups | 13,832; 305,585 assigned proteins, 2,947 unassigned |
| Pan-proteome | Core 6,314; soft core 1,712; shell 3,046; cloud 2,702; isolate-specific 58 |
| Supermatrix | 4,997 concatenated loci; 2,449,500 effective amino-acid sites |
| Inferred taxa | 28; ND90Pr.ref identical to ND90Pr in supermatrix; 29-label tree is display-only |
| MOOSE (RAxML-NG 2.0.3) | WAG+FC+I+R3; BIC 20358324.054072; 15 evaluated candidates after heuristic screening of 60 initial candidates |
| Adaptive ML | Four searches; Run04 selected by maximum recorded likelihood (-10178480.327950) |
| Conventional FBP | 1000 bootstrap trees, validated; 25 internal branches |
| TBE | Independent transfer-distance calculation agrees with Booster (maximum discrepancy 0.00003333 percentage points) |
| SH-aLRT | 1000 resamples, topology validation PASS |
| EBG | Topology validation PASS; not a bootstrap replicate count |
| gCF | 4,872 validated gene trees, 125 loci excluded; 25/25 branches cross-validated |
| Duplication events | 4,853 recorded; 2,316 at support >= 0.98; {blank} rows contain at least one blank daughter field |
| Plots | Deferred for R; no figure generated by this packaging script |

## Caveats
- The original OrthoFinder counts differ from membership-audited counts.
  They are kept in separate directories, not silently combined.
- Formal autoMRE bootstopping at cutoff 0.03 did NOT converge after 1000
  trees. The first versus last 500 FBP estimates differ by at most 3.8
  percentage points; this is descriptive stability, not formal convergence.
- The original RAxML-NG and IQ-TREE TBE support-mapping outputs disagreed
  with independently calculated TBE. Use Booster-validated TBE, not these
  alternative values. Diagnostic outputs retained; software cause unresolved.
- SH-aLRT and gCF are distinct metrics. gCF is low on many edges and gene
  trees contain polytomies. Root representations were normalized without
  artificially resolving polytomies. Low gCF alone does not establish
  biological discordance.
- No independently inferred placement/support for the duplicate ND90Pr.ref.
  A biological root and external-input analyses are not certified.
- Duplication support is the OrthoFinder event statistic. Missing daughter
  fields are reported, not imputed. Future Circos/R plots must distinguish
  recorded events, gene-pair links and genomic coordinates. No synteny or
  statistically inferred gene-family expansion follows from these events alone.
- Package verification establishes source integrity and consistency with the
  recorded results, not biological model adequacy or publication approval.
""",encoding='utf-8')
    (repo/'.gitignore').write_text('__pycache__/\n*.py[cod]\n.env\n.env.*\n*.pem\n*.key\n*.fasta\n*.faa\n*.fa\n*.fna\n*.phy\n*.rba\n*.ckp\n*.TMP\n*.bootstrapMSA.*\n',encoding='utf-8')
    (repo/'.gitattributes').write_text('# Preserve bytes for SHA256 verification.\n* -text\n',encoding='utf-8')
    shutil.copyfile(Path(__file__).resolve(),repo/'finalize_bipolaris_github.py')
    files=sorted(p for p in repo.rglob('*') if p.is_file())
    (repo/'SHA256SUMS').write_bytes(''.join(f'{sha(p)}  {p.relative_to(repo).as_posix()}\n' for p in files).encode())
    manifest(repo,'SHA256SUMS',len(files))
    zip_path=repo.with_suffix('.zip')
    with zipfile.ZipFile(zip_path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(repo.rglob('*')):
            if p.is_file():z.write(p,f'{repo.name}/{p.relative_to(repo).as_posix()}')
    with zipfile.ZipFile(zip_path) as z:
        need(z.testzip() is None,'ZIP CRC error')
        for p in repo.rglob('*'):
            if p.is_file():
                need(hashlib.sha256(z.read(f'{repo.name}/{p.relative_to(repo).as_posix()}')).hexdigest()==sha(p),f'ZIP SHA256 mismatch: {p}')
    print(f'FINAL GITHUB PACKAGE: PASS\nFiles verified: {len(files)}\nSkipped candidates: {len(c.skips)} (see report)\nRepository folder: {repo}\nZIP archive: {zip_path}\nFigures deferred. No analysis rerun, no source edits, no GitHub push.',flush=True)

if __name__=='__main__': main()
