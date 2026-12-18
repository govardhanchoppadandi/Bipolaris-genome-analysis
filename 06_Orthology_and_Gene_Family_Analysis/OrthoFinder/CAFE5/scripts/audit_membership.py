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
