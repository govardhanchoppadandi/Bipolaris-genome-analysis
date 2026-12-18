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
