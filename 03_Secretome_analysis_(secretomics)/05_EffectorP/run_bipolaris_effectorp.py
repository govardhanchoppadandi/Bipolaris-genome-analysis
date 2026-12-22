#!/usr/bin/env python3

import os
import sys
import csv
import re
import time
import fcntl
import hashlib
import shutil
import tempfile
from pathlib import Path

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


# ============================================================
# CONFIGURATION
# ============================================================

BASE = Path("/mnt/d/Bipolaris_genomes")

NETGPI_DIR = BASE / "NetGPI analysis"

INPUT_DIR = BASE / "TargetP and DeepLoc analysis"

OUTPUT_DIR = BASE / "EffectorP analysis"

EFFECTORP_DIR = Path(
    "/mnt/d/targetp and deeploc/EffectorP_3.0.0-beta"
)

EFFECTORP_SCRIPT = EFFECTORP_DIR / "EffectorP.py"

INPUT_NAME = "Extracellular_TargetP_SP_final.faa"

EXPECTED_GENOMES = 29

WAIT_FOR_INPUTS = os.environ.get(
    "WAIT_FOR_INPUTS", "1"
) == "1"

RESULTS_NAME = "EffectorP_fungal_results.tsv"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

CATEGORIES = {
    "cytoplasmic effector": "cytoplasmic",
    "apoplastic effector": "apoplastic",
    "apoplastic/cytoplasmic effector": "dual",
    "cytoplasmic/apoplastic effector": "dual",
    "non-effector": "non_effector"
}

FASTA_NAMES = {
    "cytoplasmic":
        "EffectorP_cytoplasmic_effectors.faa",

    "apoplastic":
        "EffectorP_apoplastic_effectors.faa",

    "dual":
        "EffectorP_dual_apoplastic_cytoplasmic_effectors.faa",

    "non_effector":
        "EffectorP_non_effectors.faa",

    "all_effectors":
        "EffectorP_all_effectors.faa"
}


# ============================================================
# FASTA VALIDATION
# ============================================================

def read_fasta(path):

    records = {}

    for record in SeqIO.parse(str(path), "fasta"):

        if record.id in records:
            raise RuntimeError(
                f"Duplicate protein ID: {record.id}"
            )

        if not record.seq:
            raise RuntimeError(
                f"Empty protein sequence: {record.id}"
            )

        records[record.id] = record

    return records


def sha256(path):

    return hashlib.sha256(
        path.read_bytes()
    ).hexdigest()


# ============================================================
# SOFTWARE FINGERPRINT
# ============================================================

def software_fingerprint():

    files = [
        EFFECTORP_SCRIPT,
        EFFECTORP_DIR / "functions.py",
        EFFECTORP_DIR / "weka-3-8-4/weka.jar"
    ]

    for folder in sorted(
        EFFECTORP_DIR.glob("TrainingData_*")
    ):

        files.extend(
            p for p in sorted(folder.rglob("*"))
            if p.is_file()
        )

    fingerprint = hashlib.sha256()

    for path in files:

        fingerprint.update(
            str(path.relative_to(EFFECTORP_DIR)).encode()
        )

        fingerprint.update(
            sha256(path).encode()
        )

    return fingerprint.hexdigest()


# ============================================================
# VALIDATE DEEPLOC + TARGETP INPUT
# ============================================================

def input_is_ready(genome, original_fasta):

    folder = INPUT_DIR / genome

    fasta = folder / INPUT_NAME

    table = folder / "Extracellular_TargetP_SP_final.csv"

    ids_file = folder / "Extracellular_TargetP_SP_final_ids.txt"

    if not all(
        p.is_file() for p in (fasta, table, ids_file)
    ):
        return False

    try:

        records = read_fasta(fasta)

        original = read_fasta(original_fasta)

        ids = [
            x.strip()
            for x in ids_file.read_text().splitlines()
            if x.strip()
        ]

        with table.open(newline="") as handle:

            table_ids = [
                row["Protein_ID"]
                for row in csv.DictReader(handle)
            ]

        if len(ids) != len(records):
            return False

        if len(table_ids) != len(records):
            return False

        if set(records) != set(ids):
            return False

        if set(records) != set(table_ids):
            return False

        for protein_id, record in records.items():

            if protein_id not in original:
                return False

            if record.seq != original[protein_id].seq:
                return False

        return True

    except Exception:

        return False


# ============================================================
# PARSE EFFECTORP PREDICTION TABLE
# ============================================================

def parse_results(path, expected_ids):

    predictions = {}

    header = None

    with path.open(encoding="utf-8") as handle:

        for line in handle:

            if not line.strip():
                continue

            fields = [
                field.strip()
                for field in line.rstrip("\r\n").split("\t")
            ]

            if header is None:

                names = [
                    field.lstrip("# ").lower()
                    for field in fields
                ]

                if (
                    "identifier" in names
                    and "prediction" in names
                ):

                    header = names

                    id_col = header.index("identifier")

                    prediction_col = header.index(
                        "prediction"
                    )

                continue

            if line.startswith("#"):
                continue

            if len(fields) != len(header):

                raise RuntimeError(
                    f"Malformed EffectorP row: {line[:100]}"
                )

            protein_id = fields[id_col]

            prediction = fields[prediction_col].lower()

            prediction = re.sub(
                r"\s+", " ", prediction
            )

            if prediction not in CATEGORIES:

                raise RuntimeError(
                    f"Unknown prediction: {prediction}"
                )

            if protein_id in predictions:

                raise RuntimeError(
                    f"Duplicate prediction: {protein_id}"
                )

            predictions[protein_id] = CATEGORIES[
                prediction
            ]

    if header is None:

        raise RuntimeError(
            "EffectorP prediction header not found."
        )

    if set(predictions) != set(expected_ids):

        missing = set(expected_ids) - set(predictions)

        extra = set(predictions) - set(expected_ids)

        raise RuntimeError(
            f"Protein ID mismatch: "
            f"missing={len(missing)}, extra={len(extra)}"
        )

    return predictions


# ============================================================
# CREATE CATEGORY FASTAS
# ============================================================

def create_outputs(folder, records, predictions):

    groups = {
        name: []
        for name in FASTA_NAMES
    }

    for protein_id, record in records.items():

        category = predictions[protein_id]

        groups[category].append(record)

        if category != "non_effector":

            groups["all_effectors"].append(record)

    for category, filename in FASTA_NAMES.items():

        path = folder / filename

        SeqIO.write(
            groups[category],
            str(path),
            "fasta"
        )

        saved = read_fasta(path)

        expected = {
            record.id: record
            for record in groups[category]
        }

        if set(saved) != set(expected):

            raise RuntimeError(
                f"FASTA ID validation failed: {filename}"
            )

        for protein_id in saved:

            if saved[protein_id].seq != expected[protein_id].seq:

                raise RuntimeError(
                    f"FASTA sequence validation failed: "
                    f"{protein_id}"
                )

    counts = {
        "Input_proteins": len(records),

        "All_effectors":
            len(groups["all_effectors"]),

        "Cytoplasmic_only":
            len(groups["cytoplasmic"]),

        "Apoplastic_only":
            len(groups["apoplastic"]),

        "Dual":
            len(groups["dual"]),

        "Non_effectors":
            len(groups["non_effector"])
    }

    if (
        counts["All_effectors"]
        + counts["Non_effectors"]
        != counts["Input_proteins"]
    ):

        raise RuntimeError(
            "Final protein count validation failed."
        )

    counts["Effector_percent"] = round(
        100 * counts["All_effectors"] / len(records),
        2
    ) if records else 0.0

    return counts


# ============================================================
# PROCESS ONE ISOLATE
# ============================================================

def process_genome(genome, fingerprint):

    input_fasta = INPUT_DIR / genome / INPUT_NAME

    final_folder = OUTPUT_DIR / genome

    records = read_fasta(input_fasta)

    signature = (
        sha256(input_fasta)
        + "\n"
        + fingerprint
        + "\n"
        + "fungal_mode"
    )

    marker = final_folder / "provenance.txt"

    results = final_folder / RESULTS_NAME

    print("Input proteins:", len(records))

    predictions = None

    # Validate existing prediction before reuse

    if marker.is_file() and results.is_file():

        try:

            if marker.read_text().strip() == signature:

                predictions = parse_results(
                    results,
                    records.keys()
                )

        except Exception:

            predictions = None

    if predictions is not None:

        print("ALREADY COMPLETED: Reusing validated result.")

        counts = create_outputs(
            final_folder,
            records,
            predictions
        )

    else:

        # Preserve previous results until new results validate

        work = Path(
            tempfile.mkdtemp(
                prefix=f".{genome}_pending_",
                dir=str(OUTPUT_DIR)
            )
        )

        clean_fasta = work / "EffectorP_input.faa"

        results = work / RESULTS_NAME

        # Use ID-only headers for prediction.
        # Original sequences and full headers are retained
        # when creating final category FASTAs.

        SeqIO.write(
            [
                SeqRecord(
                    record.seq,
                    id=record.id,
                    description=""
                )
                for record in records.values()
            ],
            str(clean_fasta),
            "fasta"
        )

        if records:

            command = [
                sys.executable,
                "-u",
                str(EFFECTORP_SCRIPT),

                "-i",
                str(clean_fasta),

                "-f",

                "-o",
                str(results)
            ]

            print("Running EffectorP 3.0 fungal mode...")
            print("Prediction time limit: UNLIMITED")

            import subprocess

            subprocess.run(
                command,
                cwd=str(EFFECTORP_DIR),
                check=True
            )

        else:

            results.write_text(
                "# Identifier\tCytoplasmic effector\t"
                "Apoplastic effector\tNon-effector\t"
                "Prediction\n"
            )

        predictions = parse_results(
            results,
            records.keys()
        )

        counts = create_outputs(
            work,
            records,
            predictions
        )

        (work / "provenance.txt").write_text(
            signature + "\n"
        )

        if final_folder.exists():

            backup = OUTPUT_DIR / (
                f".{genome}_backup_{time.time_ns()}"
            )

            final_folder.rename(backup)

        work.rename(final_folder)

    # Write individual summary

    with (final_folder / "EffectorP_summary.txt").open("w") as f:

        f.write(f"Genome: {genome}\n")

        f.write("EffectorP 3.0 beta — fungal mode\n")

        for key, value in counts.items():

            f.write(f"{key}: {value}\n")

    print()
    print("PROTEIN ID AND SEQUENCE VALIDATION SUCCESSFUL")

    for key, value in counts.items():

        print(f"{key}: {value}")

    print("COMPLETED:", genome)

    return counts


# ============================================================
# CONSOLIDATED SUMMARY
# ============================================================

def save_summary(rows):

    fields = [
        "Genome",
        "Status",
        "Input_proteins",
        "All_effectors",
        "Cytoplasmic_only",
        "Apoplastic_only",
        "Dual",
        "Non_effectors",
        "Effector_percent"
    ]

    destination = OUTPUT_DIR / "EffectorP_final_summary.tsv"

    temporary = OUTPUT_DIR / "EffectorP_final_summary.tmp"

    with temporary.open("w", newline="") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t"
        )

        writer.writeheader()

        writer.writerows(rows)

    temporary.replace(destination)


# ============================================================
# MAIN BATCH
# ============================================================

def main():

    if not EFFECTORP_SCRIPT.is_file():

        raise RuntimeError(
            f"EffectorP.py missing: {EFFECTORP_SCRIPT}"
        )

    if not shutil.which("java"):

        raise RuntimeError("Java not found.")

    if not (
        EFFECTORP_DIR / "weka-3-8-4/weka.jar"
    ).is_file():

        raise RuntimeError("WEKA not found.")

    original_inputs = {
        path.parent.name: path

        for path in sorted(
            NETGPI_DIR.glob("*/*_nonGPI.faa")
        )
    }

    if len(original_inputs) != EXPECTED_GENOMES:

        raise RuntimeError(
            f"Expected 29 isolates, found "
            f"{len(original_inputs)}"
        )

    print("=" * 80)

    print("BIPOLARIS EFFECTORP 3.0 FUNGAL MODE")

    print("=" * 80)

    print("Genomes:", len(original_inputs))

    print("Input:", INPUT_DIR)

    print("Output:", OUTPUT_DIR)

    print("Time limit: UNLIMITED")

    # Wait for all 29 validated DeepLoc + TargetP inputs

    while True:

        ready = [
            genome
            for genome, fasta in original_inputs.items()

            if input_is_ready(genome, fasta)
        ]

        print(
            f"Validated DeepLoc + TargetP inputs: "
            f"{len(ready)}/{EXPECTED_GENOMES}"
        )

        if len(ready) == EXPECTED_GENOMES:

            break

        if not WAIT_FOR_INPUTS:

            raise RuntimeError(
                "DeepLoc + TargetP batch is incomplete."
            )

        print("Waiting 60 seconds for upstream results...")

        time.sleep(60)

    fingerprint = software_fingerprint()

    rows = []

    for number, genome in enumerate(
        sorted(original_inputs),
        start=1
    ):

        print()
        print("#" * 80)

        print(
            f"GENOME {number}/{EXPECTED_GENOMES}: {genome}"
        )

        print("#" * 80)

        try:

            counts = process_genome(
                genome,
                fingerprint
            )

            rows.append({
                "Genome": genome,
                "Status": "COMPLETED",
                **counts
            })

        except KeyboardInterrupt:

            print("Batch stopped by user.")

            save_summary(rows)

            return 130

        except Exception as error:

            print("FAILED:", genome)

            print("Reason:", error)

            rows.append({
                "Genome": genome,
                "Status": "FAILED"
            })

        save_summary(rows)

    completed = sum(
        row["Status"] == "COMPLETED"
        for row in rows
    )

    print()
    print("=" * 80)

    print("BIPOLARIS EFFECTORP FINAL SUMMARY")

    print("=" * 80)

    print("Total isolates:", EXPECTED_GENOMES)

    print("Validated:", completed)

    print("Failed:", EXPECTED_GENOMES - completed)

    print("Summary:", OUTPUT_DIR / "EffectorP_final_summary.tsv")

    print("Original input FASTAs preserved.")

    print("=" * 80)

    return 0 if completed == EXPECTED_GENOMES else 1


if __name__ == "__main__":

    lock_path = Path.home() / ".bipolaris_effectorp.lock"

    with lock_path.open("a") as lock:

        try:

            fcntl.flock(
                lock,
                fcntl.LOCK_EX | fcntl.LOCK_NB
            )

        except BlockingIOError:

            raise SystemExit(
                "ERROR: Another EffectorP batch is running."
            )

        raise SystemExit(main())

