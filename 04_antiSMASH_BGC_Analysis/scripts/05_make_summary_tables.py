#!/usr/bin/env python3
"""Plain Excel workbook using verified extraction status; missing is not zero."""
import csv,sys,re
from pathlib import Path
from collections import Counter
from openpyxl import Workbook
from openpyxl.utils import get_column_letter
from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE
base=Path(sys.argv[1]); s=base/"summary"
def read(name):
    with (s/name).open() as f:
        r=csv.DictReader(f,delimiter="\t");return r.fieldnames,list(r)
fields,rows=read("all_regions.tsv"); status_fields,status=read("extraction_status.tsv")
for r in rows:
    for k in ("From","To","Region_Size_bp"): r[k]=int(r[k])
    r["Region_Size_kb"]=float(r["Region_Size_kb"])
summary=[]
for item in status:
    genome=item["Genome"]; rr=[r for r in rows if r["Genome"]==genome]
    out={"Genome":genome,"Status":item["Extraction_Status"]}
    if item["Extraction_Status"]=="COMPLETE":
        n=len(rr); known=[r for r in rr if r["Most_Similar_Known_Structure"]]
        sizes=[r["Region_Size_kb"] for r in rr]
        out.update(Total_Regions=n,NRPS_Regions=sum("NRPS" in r["Functional_Category"] for r in rr),PKS_Regions=sum("PKS" in r["Functional_Category"] for r in rr),Terpene_Regions=sum("Terpene" in r["Functional_Category"] for r in rr),Other_Regions=sum(not any(c in r["Functional_Category"] for c in ("NRPS","PKS","Terpene")) for r in rr),High_Confidence=sum(r["Similarity_Confidence"].lower()=="high" for r in rr),Medium_Confidence=sum(r["Similarity_Confidence"].lower()=="medium" for r in rr),Low_Confidence=sum(r["Similarity_Confidence"].lower()=="low" for r in rr),Regions_with_Known_Structure=len(known),Known_Structure_Percentage=round(100*len(known)/n,2) if n else None,Total_Region_Size_kb=round(sum(sizes),3),Mean_Region_Size_kb=round(sum(sizes)/n,3) if n else None,Largest_Region_kb=max(sizes,default=None),Region_Type_Summary="; ".join(f"{k}={v}" for k,v in Counter(r["Type"] for r in rr).items()),Known_Structures="; ".join(sorted({r["Most_Similar_Known_Structure"] for r in known})))
    summary.append(out)
headers=["Genome","Status","Total_Regions","NRPS_Regions","PKS_Regions","Terpene_Regions","Other_Regions","High_Confidence","Medium_Confidence","Low_Confidence","Regions_with_Known_Structure","Known_Structure_Percentage","Total_Region_Size_kb","Mean_Region_Size_kb","Largest_Region_kb","Region_Type_Summary","Known_Structures"]
wb=Workbook();wb.remove(wb.active)
def sheet(name, cols, data):
    ws=wb.create_sheet(name);ws.append(cols)
    for r in data:
        ws.append([r.get(k) for k in cols])
        for cell in ws[ws.max_row]:
            if isinstance(cell.value,str):
                value=ILLEGAL_CHARACTERS_RE.sub("",cell.value)
                if len(value)>32767: value=value[:32740]+" [see TSV for full text]"
                cell.value=value;cell.data_type="s"
    ws.freeze_panes="A2";ws.auto_filter.ref=ws.dimensions
sheet("Summary",headers,summary);sheet("All_Regions",fields,rows)
sheet("Known_Structures",fields,[r for r in rows if r["Most_Similar_Known_Structure"]])
sheet("High_Confidence",fields,[r for r in rows if r["Similarity_Confidence"].lower()=="high"])
sheet("Medium_Low",fields,[r for r in rows if r["Similarity_Confidence"].lower() in {"medium","low"}])
sheet("Extraction_Status",status_fields,status)
for item in status:
    name=re.sub(r'[\\/*?:\[\]]','_',item["Genome"])[:31]; original=name; i=1
    while name in wb.sheetnames: i+=1; name=original[:27]+"_"+str(i)
    sheet(name,fields,[r for r in rows if r["Genome"]==item["Genome"]])
with (s/"genome_summary.tsv").open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=headers,delimiter="\t");w.writeheader();w.writerows(summary)
wb.save(s/"Bipolaris_antiSMASH_Results.xlsx")
