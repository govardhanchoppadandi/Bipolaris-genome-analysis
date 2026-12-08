from pathlib import Path
import pandas as pd
import gzip,re
from collections import defaultdict
BASE=Path('/mnt/d/Bipolaris_genomes')
OV=BASE/'Orthoven3'
OUT=OV/'final_results/06_Collinearity_and_Synteny/03_Macrosynteny/Plot_Data'
GFF=OV/'result/50c893c4c1534328b9d5ae20c16bf832/format_gff'
ROOTS=[BASE/'Bipolaris',BASE/'ARI genomes']
def norm(s): return re.sub(r'[^a-z0-9]','',str(s).lower())
def lengths(p):
    d={}; name=None
    with (gzip.open(p,'rt') if p.suffix=='.gz' else p.open()) as f:
        for line in f:
            if line.startswith('>'):
                name=line[1:].split()[0]
                if name in d: raise ValueError('Duplicate sequence ID '+name)
                d[name]=0
            elif name is not None: d[name]+=len(''.join(line.split()))
    return d
meta=pd.read_excel(BASE/'bipolaris.xlsx',dtype=str).fillna('')
meta.columns=meta.columns.str.strip()
meta=meta[meta['Organism Scientific Name'].str.strip()=='Bipolaris sorokiniana']
rows=[]; report=[]
for g in sorted(GFF.glob('*.gff3')):
    if g.stem=='all': continue
    sp=g.stem; ext=defaultdict(int)
    for line in g.open():
        if not line.strip() or line.startswith('#'): continue
        c,_,s,e,_=line.rstrip('\n').split('\t'); ext[c.split('|',1)[1]]=max(ext[c.split('|',1)[1]],int(e))
    aliases={norm(sp),norm(sp.removeprefix('Bipsor_'))}
    if sp=='Bipsor__Sacc': aliases.add(norm('Bipsor_(Sacc.)_Shoemaker'))
    m=meta[meta['Rename_genome'].map(norm).isin(aliases)]
    dirs=set(); accs=set()
    for a in m['Assembly Accession']:
        a=a.strip()
        if re.fullmatch(r'GC[AF]_\d+\.\d+',a): accs.add(a)
    for root in ROOTS:
        for p in root.iterdir():
            if p.is_dir() and (p.name in accs or norm(p.name) in aliases): dirs.add(p)
    candidates=[]
    for d in sorted(dirs):
        for p in sorted(d.iterdir()):
            n=p.name.lower().removesuffix('.gz')
            if p.is_file() and (n.endswith('_genomic.fna') and not n.startswith('cds') or n.endswith('.scaffolds.fasta') or n in {'genome.fa','genome.fasta','genome.fna',d.name.lower()+'.fasta'}): candidates.append(p)
    valid=[]
    for p in candidates:
        ls=lengths(p)
        if all(c in ls and ls[c]>=e for c,e in ext.items()): valid.append((p,ls))
    status='MATCHED' if len(valid)==1 else 'UNRESOLVED' if not valid else 'MULTIPLE_MATCHES'
    if len(valid)>1 and all(x[1]==valid[0][1] for x in valid): status='EQUIVALENT_LENGTHS'; valid.sort(key=lambda x: (str(x[0]).startswith(str(ROOTS[1])),str(x[0])))
    if status in {'MATCHED','EQUIVALENT_LENGTHS'}:
        p,ls=valid[0]
        for c,l in ls.items(): rows.append(dict(Genome=sp,Scaffold=sp+'|'+c,Length_bp=l,Annotated=c in ext,Assembly=str(p)))
        chosen=str(p)
    else: chosen=''
    report.append(dict(Genome=sp,Metadata_matches=len(m),Accessions=';'.join(sorted(accs)),Status=status,Chosen=chosen,Candidates=';'.join(map(str,candidates)),Valid_candidates=';'.join(str(x[0]) for x in valid)))
    print(sp,status,chosen,flush=True)
OUT.mkdir(parents=True,exist_ok=True)
pd.DataFrame(report).to_csv(OUT/'assembly_match_report.tsv',sep='\t',index=False)
pd.DataFrame(rows,columns=['Genome','Scaffold','Length_bp','Annotated','Assembly']).to_csv(OUT/'verified_scaffold_lengths.tsv',sep='\t',index=False)
print('Resolved:',sum(r['Status'] in {'MATCHED','EQUIVALENT_LENGTHS'} for r in report),'/',len(report))
