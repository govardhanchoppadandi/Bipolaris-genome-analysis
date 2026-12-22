#!/usr/bin/env python3
"""Validate SignalP 6 TSV predictions and extract/recover full-length SP proteins."""
import argparse
import os
import shutil
from datetime import datetime
from pathlib import Path
from collections import Counter

VALID = set("ACDEFGHIKLMNPQRSTVWYX")
EXTENSIONS = {".faa", ".fasta", ".fa"}

def clean_records(path):
    from Bio import SeqIO
    from Bio.Seq import Seq
    records = list(SeqIO.parse(path, "fasta"))
    if not records:
        raise ValueError(f"No FASTA records: {path}")
    seen, replacements = set(), Counter()
    modified = 0
    for record in records:
        if record.id in seen:
            raise ValueError(f"Duplicate FASTA ID: {record.id}")
        seen.add(record.id)
        original = str(record.seq).upper()
        if not original:
            raise ValueError(f"Empty protein: {record.id}")
        replacements.update(aa for aa in original if aa not in VALID)
        seq = "".join(aa if aa in VALID else "X" for aa in original)
        modified += seq != original
        record.seq = Seq(seq)
    return records, replacements, modified

def load_predictions(path):
    predictions = {}
    with open(path, encoding="utf-8") as handle:
        for number, raw in enumerate(handle, 1):
            line = raw.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split("\t")  # descriptions can contain spaces!
            if len(fields) < 4 or not fields[0].strip():
                raise ValueError(f"Invalid TSV row {number}: {path}")
            pid, label = fields[0].split()[0], fields[1].strip()
            if label not in {"SP", "OTHER"} or pid in predictions:
                raise ValueError(f"Unexpected/duplicate prediction at row {number}: {pid}")
            predictions[pid] = label
    return predictions

def record_map(records):
    return {r.id: str(r.seq) for r in records}

def selected_records(records, predictions):
    ids = {r.id for r in records}
    if ids != set(predictions):
        raise ValueError(f"Prediction IDs mismatch: missing={len(ids-set(predictions))}, extra={len(set(predictions)-ids)}")
    return [r for r in records if predictions[r.id] == "SP"]

def fasta_matches(path, expected):
    from Bio import SeqIO
    if not path.is_file():
        return False
    records = list(SeqIO.parse(path, "fasta"))
    return len(records) == len(expected) and record_map(records) == record_map(expected)

def write_checked(records, path):
    from Bio import SeqIO
    temp = path.with_name(path.name + ".tmp." + str(os.getpid()))
    SeqIO.write(records, temp, "fasta")
    if not fasta_matches(temp, records):
        raise ValueError(f"FASTA verification failed: {temp}")
    os.replace(temp, path)

def recover(base, out, repair, require_complete):
    from Bio import SeqIO
    summary = Counter()
    seen = set()
    for prot in sorted(base.iterdir()):
        if not prot.is_file() or prot.suffix.lower() not in EXTENSIONS:
            continue
        if prot.stem in seen:
            raise ValueError(f"Duplicate genome stem: {prot.stem}")
        seen.add(prot.stem)
        folder = out / prot.stem
        done = folder / "signalp.done"
        prediction = folder / "signalp" / "prediction_results.txt"
        output = folder / "signal_positive.faa"
        if not done.is_file() or not prediction.is_file():
            print(f"PENDING: {prot.stem}")
            summary["pending"] += 1
            continue
        try:
            metadata = done.read_text().splitlines()
            stat = prot.stat()
            if f"INPUT_SIZE={stat.st_size}" not in metadata or f"INPUT_MTIME={int(stat.st_mtime)}" not in metadata:
                raise ValueError("Original proteome size or mtime changed")
            records, _, _ = clean_records(prot)
            expected = selected_records(records, load_predictions(prediction))
            if fasta_matches(output, expected):
                print(f"VERIFIED: {prot.stem} | SP proteins: {len(expected)}")
                summary["verified"] += 1
            elif repair:
                previous = sum(1 for _ in SeqIO.parse(output, "fasta")) if output.exists() else 0
                if output.exists():
                    stamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
                    shutil.copy2(output, folder / f"signal_positive_backup_{stamp}.faa")
                write_checked(expected, output)
                print(f"RECOVERED: {prot.stem} | Previous: {previous} | Corrected: {len(expected)}")
                summary["recovered"] += 1
            else:
                print(f"MISMATCH: {prot.stem} | expected SP={len(expected)}")
                summary["failed"] += 1
        except Exception as exc:
            print(f"FAILED: {prot.stem} | {exc}")
            summary["failed"] += 1
    print("RECOVERY SUMMARY:", dict(summary), "Total:", len(seen))
    if not seen or summary["failed"] or (require_complete and (summary["pending"] or len(seen) != 29)):
        raise SystemExit(1)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    clean = sub.add_parser("clean")
    clean.add_argument("source", type=Path)
    clean.add_argument("destination", type=Path)
    extract = sub.add_parser("extract")
    extract.add_argument("source", type=Path)
    extract.add_argument("prediction", type=Path)
    extract.add_argument("destination", type=Path)
    audit = sub.add_parser("audit")
    audit.add_argument("--base", type=Path, default=Path("/mnt/d/Bipolaris_genomes/ALL BIPOLARIS.sorakaina_proteins"))
    audit.add_argument("--out", type=Path, default=Path("/mnt/d/Bipolaris_genomes/SignalP analysis"))
    audit.add_argument("--repair", action="store_true")
    audit.add_argument("--require-complete", action="store_true")
    args = parser.parse_args()
    if args.command == "audit":
        recover(args.base, args.out, args.repair, args.require_complete)
        return
    records, replacements, modified = clean_records(args.source)
    if args.command == "clean":
        write_checked(records, args.destination)
        print("FASTA validation successful")
        print("Input/validated proteins:", len(records))
        print("Modified proteins:", modified)
        print("Replacements:", dict(replacements))
        print("Total characters replaced:", sum(replacements.values()))
    else:
        selected = selected_records(records, load_predictions(args.prediction))
        write_checked(selected, args.destination)
        print("Input proteins:", len(records))
        print("Signal peptide-positive proteins:", len(selected))
        print("SignalP-positive FASTA created:", args.destination)

if __name__ == "__main__":
    main()
