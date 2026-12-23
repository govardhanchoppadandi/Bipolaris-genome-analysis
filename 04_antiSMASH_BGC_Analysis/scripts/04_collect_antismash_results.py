#!/usr/bin/env python3
"""Extract actual overview rows; preserve raw KnownClusterBlast hit data separately."""
import argparse, csv, json, re
from pathlib import Path
from bs4 import BeautifulSoup

FIELDS = ["Genome","Contig","Region","Type","Functional_Category","From","To","Region_Size_bp","Region_Size_kb","Similarity_Confidence","Most_Similar_Known_Structure","MIBiG_accessions"]
HIT_FIELDS = ["Genome","Contig","Region_Number","Rank","Reference","Similarity_Percent","Raw_Ranking_JSON"]

def clean(s): return " ".join(s.split())
def categories(kind):
    classes=[c for c in ("NRPS","PKS","Terpene","Siderophore","Metallophore","Isocyanide","Indole","RiPP") if c.lower() in kind.lower()]
    return "; ".join(classes or ["Other"])
def extract(genome, directory):
    candidates=list(directory.glob("*.json"))
    parsed=[]
    for path in candidates:
        obj=json.loads(path.read_text())
        if isinstance(obj,dict) and isinstance(obj.get("records"),list): parsed.append(obj)
    if len(parsed)!=1: raise ValueError("Expected exactly one antiSMASH records JSON")
    data=parsed[0]
    if str(data.get("version","")) != "8.0.4": raise ValueError("Unexpected/missing JSON version")
    records=data["records"]; ids={r["id"] for r in records}
    soup=BeautifulSoup((directory/"index.html").read_text(),"html.parser")
    rows=[]; seen=set(); hits=[]
    for table in soup.find_all("table"):
        headers=[clean(c.get_text(" ",strip=True)).lower() for c in table.find_all("th")]
        if not {"region","type","from","to"}.issubset(headers): continue
        # Recover record identifier only from an exact matching preceding text node.
        contig=""
        for node in table.find_all_previous(string=True):
            if clean(str(node)) in ids: contig=clean(str(node)); break
        for tr in table.find_all("tr"):
            cells=tr.find_all("td",recursive=False)
            if not cells: continue
            vals=[clean(c.get_text(" ",strip=True)) for c in cells]
            match=re.fullmatch(r"Region\s+(\d+)\.(\d+)",vals[0],re.I)
            if not match: continue
            name=vals[0]; kind=vals[1]
            a=int(vals[2].replace(",","")); b=int(vals[3].replace(",",""))
            if b<a: raise ValueError(f"Invalid coordinates {name}")
            conf=vals[4] if len(vals)>4 else ""
            known=vals[5] if len(vals)>5 else ""
            ids_found=sorted(set(re.findall(r"BGC\d+",str(tr))))
            key=name
            if key in seen: raise ValueError(f"Duplicate region {name}")
            seen.add(key)
            rows.append(dict(zip(FIELDS,[genome,contig,name,kind,categories(kind),a,b,b-a+1,(b-a+1)/1000,conf,known,";".join(ids_found)])))
    # Independently count region features from the JSON records, if present.
    if all(isinstance(r.get("features"),list) for r in records):
        expected=sum(f.get("type")=="region" for r in records for f in r["features"])
        if expected!=len(rows): raise ValueError(f"HTML/JSON region count mismatch: {len(rows)} vs {expected}")
    elif not rows:
        raise ValueError("No extracted regions; cannot distinguish zero from parse failure")
    # Export the original ranking payload and only explicitly supplied similarity percentages.
    for record in records:
        module=record.get("modules",{}).get("antismash.modules.clusterblast",{})
        known=module.get("knowncluster",{}) or {}
        for region in known.get("results",[]):
            number=region.get("region_number",region.get("region",""))
            for rank,item in enumerate(region.get("ranking",[]),1):
                parts=[item] if isinstance(item,dict) else item if isinstance(item,list) else []
                dicts=[p for p in parts if isinstance(p,dict)]
                accession=next((d.get("accession") for d in dicts if d.get("accession")),"")
                similarity=next((d[k] for d in dicts for k in ("similarity_percentage","similarity_percent") if k in d),"")
                hits.append(dict(zip(HIT_FIELDS,[genome,record["id"],number,rank,accession,similarity,json.dumps(item,ensure_ascii=False,separators=(",",":"))])))
    return rows,hits

def write(path, fields, rows):
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t");w.writeheader();w.writerows(rows)

def main():
    p=argparse.ArgumentParser();p.add_argument("base",type=Path);a=p.parse_args()
    summary=a.base/"summary";summary.mkdir(exist_ok=True)
    with (summary/"run_status.tsv").open() as f: status=list(csv.DictReader(f,delimiter="\t"))
    regions=[];hits=[];report=[]
    for entry in status:
        genome=entry["Genome"]
        if entry["Status"]!="COMPLETE":
            report.append({"Genome":genome,"Extraction_Status":entry["Status"],"Regions":"","Note":""});continue
        try:
            r,h=extract(genome,a.base/"results"/genome)
            regions.extend(r);hits.extend(h)
            report.append({"Genome":genome,"Extraction_Status":"COMPLETE","Regions":len(r),"Note":"" if all(x["Contig"] for x in r) else "Some contigs unresolved; inspect HTML"})
        except (OSError,ValueError,TypeError,KeyError,IndexError) as exc:
            report.append({"Genome":genome,"Extraction_Status":"PARSE_ERROR","Regions":"","Note":str(exc)})
    write(summary/"all_regions.tsv",FIELDS,regions)
    write(summary/"knownclusterblast_rankings.tsv",HIT_FIELDS,hits)
    write(summary/"extraction_status.tsv",["Genome","Extraction_Status","Regions","Note"],report)
    print(f"Extracted {len(regions)} regions and {len(hits)} ranking rows; inspect extraction_status.tsv")
    return any(r["Extraction_Status"]=="PARSE_ERROR" for r in report)
if __name__=="__main__": raise SystemExit(main())
