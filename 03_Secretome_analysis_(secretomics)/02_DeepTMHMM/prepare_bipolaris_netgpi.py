#!/usr/bin/env python3
"""Prepare full-length SP and SP+TM candidates; no NetGPI predictions yet."""
import argparse
import csv
from collections import Counter
from pathlib import Path
from Bio import SeqIO

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=Path("/mnt/d/Bipolaris_genomes"))
    args = parser.parse_args()
    base = args.base
    input_dir, signalp, output = (base / d for d in ("DeepTMHMM analysis", "SignalP analysis", "NetGPI analysis"))
    files = sorted(input_dir.glob("*/predicted_topologies.3line"))
    if len(files) != 29:
        raise SystemExit(f"Expected 29 isolates, found {len(files)}")
    output.mkdir(parents=True, exist_ok=True)
    summary = []
    for index, file in enumerate(files, 1):
        isolate = file.parent.name
        source = signalp / isolate / "signal_positive.faa"
        records = SeqIO.to_dict(SeqIO.parse(source, "fasta"))
        lines = file.read_text().splitlines()
        if not records or len(lines) % 3:
            raise ValueError(f"Invalid input: {isolate}")
        counts, seen, sp, sp_tm, combined = Counter(), set(), [], [], []
        for i in range(0, len(lines), 3):
            header, seq, topology = (line.strip() for line in lines[i:i+3])
            if not header.startswith(">"):
                raise ValueError(f"Invalid header: {header}")
            pid, label = header[1:].rsplit(" | ", 1)
            pid = pid.split()[0]
            if pid in seen or pid not in records or label not in {"SP", "SP+TM", "TM", "GLOB", "BETA"}:
                raise ValueError(f"Invalid ID/class: {isolate} {pid} {label}")
            seen.add(pid)
            if len(seq) != len(topology) or str(records[pid].seq).upper() != seq.upper():
                raise ValueError(f"Sequence/topology mismatch: {isolate} {pid}")
            counts[label] += 1
            if label == "SP":
                sp.append(records[pid]); combined.append(records[pid])
            elif label == "SP+TM":
                sp_tm.append(records[pid]); combined.append(records[pid])
        if seen != set(records):
            raise ValueError(f"SignalP and DeepTMHMM IDs differ: {isolate}")
        outdir = output / isolate
        outdir.mkdir(exist_ok=True)
        for filename, selections in (("SP_proteins.faa", sp), ("SP_TM_proteins.faa", sp_tm), ("NetGPI_input.faa", combined)):
            path = outdir / filename
            if path.exists():
                old = [(r.id, str(r.seq)) for r in SeqIO.parse(path, "fasta")]
                new = [(r.id, str(r.seq)) for r in selections]
                if old != new:
                    raise ValueError(f"Existing input differs, review before replacing: {path}")
            else:
                SeqIO.write(selections, path, "fasta")
        summary.append([isolate, len(records), counts["SP"], counts["SP+TM"], counts["TM"], counts["GLOB"], counts["BETA"], len(combined), len(records)-len(combined)])
        print(f"[{index}/29] {isolate} | SP={len(sp)} SP+TM={len(sp_tm)} NetGPI input={len(combined)} | VALIDATED")
    totals = [sum(r[i] for r in summary) for i in range(1,9)]
    with (output / "NetGPI_input_summary.tsv").open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["Isolate","SignalP_total","SP","SP_TM","TM","GLOB","BETA","NetGPI_input","Excluded"])
        writer.writerows(summary)
        writer.writerow(["TOTAL"] + totals)
    print("Isolates:", len(summary), "| SignalP:", totals[0], "| SP:", totals[1], "| SP+TM:", totals[2], "| NetGPI:", totals[6], "| Excluded:", totals[7])

if __name__ == "__main__":
    main()
