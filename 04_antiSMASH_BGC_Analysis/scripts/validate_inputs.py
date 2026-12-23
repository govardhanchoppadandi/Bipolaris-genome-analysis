import csv, sys
from pathlib import Path
from Bio import SeqIO
mapping, fasta_dir, gff_dir, output = map(Path, sys.argv[1:])
with mapping.open() as f: pairs = list(csv.DictReader(f, delimiter="\t"))
results=[]
for row in pairs:
    lengths={}; invalid=duplicates=cds=malformed=bad=0; ids=set(); sources=set()
    try:
        for rec in SeqIO.parse(fasta_dir / row["FASTA"], "fasta"):
            duplicates += rec.id in lengths
            lengths[rec.id]=len(rec.seq)
            invalid += bool(set(str(rec.seq).upper())-set("ACGTRYSWKMBDHVN"))
        with (gff_dir / row["GFF3"]).open() as f:
            for line in f:
                if line.startswith("##FASTA"): break
                if not line.strip() or line.startswith("#"): continue
                fields=line.rstrip("\r\n").split("\t")
                if len(fields)!=9: malformed+=1; continue
                seqid,source,kind=fields[:3]; ids.add(seqid)
                if kind=="CDS": cds+=1; sources.add(source)
                try:
                    a,b=map(int,fields[3:5])
                    bad += a<1 or b<a or (seqid in lengths and b>lengths[seqid])
                except ValueError: malformed+=1
        status="PASS" if lengths and cds and not (ids-set(lengths) or malformed or bad or duplicates or invalid) else "FAIL"
    except (OSError, ValueError) as exc:
        print(row["Genome"],exc,file=sys.stderr); status="FAIL"
    results.append([row["Genome"],len(lengths),sum(lengths.values()),cds,len(ids-set(lengths)),bad,malformed,duplicates,invalid,";".join(sorted(sources)),status])
    print(row["Genome"],status,"CDS segments:",cds,flush=True)
with output.open("w",newline="") as f:
    w=csv.writer(f,delimiter="\t");w.writerow(["Genome","Contigs","Genome_bp","CDS_segments","Unmatched_IDs","Invalid_coordinates","Malformed_rows","Duplicate_FASTA_IDs","Invalid_sequence_records","CDS_sources","Status"]);w.writerows(results)
raise SystemExit(any(r[-1]!="PASS" for r in results))
