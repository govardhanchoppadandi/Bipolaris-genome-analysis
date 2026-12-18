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
score=val(r'^\s*Model\s+Base\s+(?:Result|Final\s+Likelihood\s+\(-lnL\))\s*:\s*(\S+)')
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
