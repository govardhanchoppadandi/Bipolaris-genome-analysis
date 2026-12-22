#!/usr/bin/env python3

import os
import re
import csv
import time
import fcntl
import hashlib
import shutil
import subprocess
import traceback

from pathlib import Path
from Bio import SeqIO


# ============================================================
# 1. CONFIGURATION
# ============================================================

BASE_DIR = Path("/mnt/d/Bipolaris_genomes")

INPUT_DIR = BASE_DIR / "NetGPI analysis"

OUTPUT_DIR = BASE_DIR / "TargetP and DeepLoc analysis"

DEEPLOC_EXE = os.environ.get(
    "DEEPLOC_EXE",
    "deeploc2"
)

TARGETP_EXE = os.environ.get(
    "TARGETP_EXE",
    "/mnt/d/targetp and deeploc/"
    "TargetP_local/targetp-2.0/bin/targetp"
)

MODEL = "Fast"

DEVICE = "cpu"

MAX_FILES = int(
    os.environ.get("MAX_FILES", "0")
)

EXPECTED_GENOMES = 29

SUMMARY_FILE = OUTPUT_DIR / "DeepLoc_TargetP_summary.tsv"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# ============================================================
# 2. PREVENT MULTIPLE BATCHES
# ============================================================

lock_file = open(
    OUTPUT_DIR / ".localization_batch.lock",
    "a"
)

try:

    fcntl.flock(
        lock_file,
        fcntl.LOCK_EX | fcntl.LOCK_NB
    )

except BlockingIOError:

    raise SystemExit(
        "ERROR: Another localization batch is running."
    )


# ============================================================
# 3. PREFLIGHT
# ============================================================

if MAX_FILES < 0:

    raise SystemExit("Invalid MAX_FILES")


if shutil.which(DEEPLOC_EXE) is None:

    raise SystemExit(
        f"ERROR: DeepLoc executable not found: {DEEPLOC_EXE}"
    )


if not Path(TARGETP_EXE).is_file():

    raise SystemExit(
        f"ERROR: TargetP executable not found: {TARGETP_EXE}"
    )


fasta_files = sorted(
    INPUT_DIR.glob("*/*_nonGPI.faa")
)

TOTAL = len(fasta_files)

print("=" * 80)
print("BIPOLARIS DEEPLOC 2.1 + TARGETP 2.0")
print("=" * 80)

print("Input:", INPUT_DIR)
print("Output:", OUTPUT_DIR)
print("DeepLoc:", DEEPLOC_EXE)
print("TargetP:", TARGETP_EXE)
print("Model:", MODEL)
print("Device:", DEVICE)
print("Genomes:", TOTAL)
print("MAX_FILES:", MAX_FILES)

if TOTAL != EXPECTED_GENOMES:

    raise SystemExit(
        f"ERROR: Expected {EXPECTED_GENOMES} nonGPI FASTAs, "
        f"found {TOTAL}. Complete NetGPI first."
    )


# ============================================================
# 4. INPUT VALIDATION
# ============================================================

def read_fasta(path):

    records = SeqIO.to_dict(
        SeqIO.parse(path, "fasta")
    )

    if not records:

        raise RuntimeError(
            f"Empty input FASTA: {path}"
        )

    for pid, record in records.items():

        if not record.seq:

            raise RuntimeError(
                f"Empty protein sequence: {pid}"
            )

    return records


def validate_ids(predictions, records):

    expected = set(records)

    observed = set(predictions)

    if expected != observed:

        raise RuntimeError(
            f"Protein ID mismatch. "
            f"Missing={len(expected-observed)}, "
            f"Unexpected={len(observed-expected)}"
        )


def fingerprint(path):

    return hashlib.sha256(
        path.read_bytes()
    ).hexdigest()


def verify_input(fasta, folder):

    digest = fingerprint(fasta)

    digest_file = folder / "input.sha256"

    if digest_file.exists():

        old = digest_file.read_text().strip()

        if old != digest:

            raise RuntimeError(
                "Input FASTA changed. Preserve old results "
                "and review before restarting."
            )

    else:

        if (
            (folder / "DeepLoc").exists()
            or (folder / "TargetP").exists()
        ):

            raise RuntimeError(
                "Existing results have no input fingerprint. "
                "Review before reusing."
            )

        digest_file.write_text(digest + "\n")


# ============================================================
# 5. PARSE DEEPLOC
# ============================================================

def parse_deeploc(csv_file, records):

    predictions = {}

    with open(
        csv_file,
        encoding="utf-8-sig",
        newline=""
    ) as handle:

        reader = csv.DictReader(handle)

        required = {
            "Protein_ID",
            "Localizations"
        }

        if not required.issubset(
            set(reader.fieldnames or [])
        ):

            raise RuntimeError(
                "Required DeepLoc columns are missing"
            )

        for row in reader:

            pid = row["Protein_ID"].strip().split()[0]

            if pid in predictions:

                raise RuntimeError(
                    f"Duplicate DeepLoc ID: {pid}"
                )

            row["Protein_ID"] = pid

            locations = {
                x.strip()
                for x in
                (row["Localizations"] or "").split("|")
            }

            row["DeepLoc_Extracellular"] = (
                "Extracellular" in locations
            )

            predictions[pid] = row

    validate_ids(predictions, records)

    return predictions


# ============================================================
# 6. PARSE TARGETP
# ============================================================

def parse_targetp(summary_file, records):

    predictions = {}

    with open(
        summary_file,
        encoding="utf-8"
    ) as handle:

        for raw in handle:

            line = raw.rstrip("\r\n")

            if not line.strip() or line.startswith("#"):

                continue

            # Prefer tab separation because FASTA descriptions
            # may contain spaces.

            fields = line.split("\t")

            if len(fields) < 5:

                fields = line.split(maxsplit=5)

            if len(fields) < 5:

                raise RuntimeError(
                    f"Invalid TargetP prediction: {line}"
                )

            pid = fields[0].strip().split()[0]

            prediction = fields[1].strip()

            if prediction not in {
                "SP", "mTP", "noTP", "OTHER"
            }:

                raise RuntimeError(
                    f"Unexpected TargetP classification: {prediction}"
                )

            if pid in predictions:

                raise RuntimeError(
                    f"Duplicate TargetP ID: {pid}"
                )

            noTP = float(fields[2])

            SP = float(fields[3])

            mTP = float(fields[4])

            cs_position = ""

            cs_probability = ""

            match = re.search(
                r"CS pos:\s*([0-9]+-[0-9]+)"
                r".*Pr:\s*([0-9.]+)",
                line
            )

            if match:

                cs_position = match.group(1)

                cs_probability = float(match.group(2))

            predictions[pid] = {

                "Protein_ID": pid,

                "TargetP_Prediction": prediction,

                "TargetP_noTP": noTP,

                "TargetP_SP": SP,

                "TargetP_mTP": mTP,

                "TargetP_CS_Position": cs_position,

                "TargetP_CS_Probability": cs_probability,

                "TargetP_SP_bool": prediction == "SP"
            }

    validate_ids(predictions, records)

    return predictions


# ============================================================
# 7. FIND VALID EXISTING RESULTS
# ============================================================

def find_valid_result(folder, pattern, parser, records):

    if not folder.exists():

        return None

    files = sorted(

        folder.glob(pattern),

        key=lambda path: path.stat().st_mtime,

        reverse=True
    )

    for path in files:

        try:

            result = parser(path, records)

            print("VALIDATED:", path)

            return path, result

        except Exception as exc:

            print(
                "INVALID RESULT:",
                path,
                "|",
                exc
            )

    return None


# ============================================================
# 8. PRESERVE INCOMPLETE OUTPUTS
# ============================================================

def prepare_output(folder):

    if folder.exists():

        backup = folder.with_name(

            folder.name
            + "_incomplete_"
            + str(time.time_ns())

        )

        folder.rename(backup)

        print(
            "Previous incomplete results preserved:",
            backup
        )

    folder.mkdir(
        parents=True,
        exist_ok=False
    )


# ============================================================
# 9. RUN DEEPLOC
# ============================================================

def run_deeploc(fasta, folder, records):

    existing = find_valid_result(

        folder,
        "*.csv",
        parse_deeploc,
        records

    )

    if existing:

        print("SKIP: DeepLoc already validated.")

        return existing

    prepare_output(folder)

    command = [

        DEEPLOC_EXE,

        "-f", str(fasta),

        "-o", str(folder),

        "-m", MODEL,

        "-d", DEVICE

    ]

    print("\nSTEP 1 — RUNNING DEEPLOC")

    print(command)

    # Local execution without a prediction time limit.

    subprocess.run(
        command,
        check=True
    )

    result = find_valid_result(

        folder,
        "*.csv",
        parse_deeploc,
        records

    )

    if result is None:

        raise RuntimeError(
            "DeepLoc failed output validation"
        )

    return result


# ============================================================
# 10. RUN TARGETP
# ============================================================

def run_targetp(fasta, folder, records, genome):

    existing = find_valid_result(

        folder,
        "*_summary.targetp2",
        parse_targetp,
        records

    )

    if existing:

        print("SKIP: TargetP already validated.")

        return existing

    prepare_output(folder)

    command = [

        TARGETP_EXE,

        "-fasta", str(fasta),

        "-format", "short",

        "-org", "non-pl",

        "-prefix", genome,

        "-verbose=false"

    ]

    print("\nSTEP 2 — RUNNING TARGETP")

    print(command)

    subprocess.run(

        command,

        cwd=str(folder),

        check=True

    )

    result = find_valid_result(

        folder,
        "*_summary.targetp2",
        parse_targetp,
        records

    )

    if result is None:

        raise RuntimeError(
            "TargetP failed output validation"
        )

    return result


# ============================================================
# 11. WRITE VALIDATED CSV
# ============================================================

def write_csv(path, rows, fields):

    tmp = path.with_name(path.name + ".tmp")

    with open(
        tmp,
        "w",
        newline="",
        encoding="utf-8"
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=fields
        )

        writer.writeheader()

        writer.writerows(rows)

    tmp.replace(path)


# ============================================================
# 12. WRITE VALIDATED FASTA
# ============================================================

def write_fasta(path, records, selected_ids):

    selected = [

        record

        for pid, record in records.items()

        if pid in selected_ids

    ]

    tmp = path.with_name(
        path.name + ".tmp"
    )

    SeqIO.write(

        selected,

        tmp,

        "fasta"

    )

    verified = SeqIO.to_dict(
        SeqIO.parse(tmp, "fasta")
    )

    if set(verified) != set(selected_ids):

        raise RuntimeError(
            f"FASTA ID verification failed: {path}"
        )

    for pid in verified:

        if str(verified[pid].seq) != str(records[pid].seq):

            raise RuntimeError(
                f"Sequence mismatch: {pid}"
            )

    tmp.replace(path)

    return len(verified)


# ============================================================
# 13. COMBINED RESULTS AND FASTA EXTRACTION
# ============================================================

def create_final_results(
    records,
    dl,
    tp,
    folder,
    genome
):

    validate_ids(dl, records)

    validate_ids(tp, records)

    combined = []

    extracellular = set()

    targetp_sp = set()

    final_ids = set()

    non_extracellular = set()

    non_extracellular_sp = set()

    for pid in records:

        row = {
            **dl[pid],
            **tp[pid]
        }

        combined.append(row)

        is_extra = row["DeepLoc_Extracellular"]

        is_sp = row["TargetP_SP_bool"]

        if is_extra:

            extracellular.add(pid)

        else:

            non_extracellular.add(pid)

        if is_sp:

            targetp_sp.add(pid)

        if is_extra and is_sp:

            final_ids.add(pid)

        if not is_extra and is_sp:

            non_extracellular_sp.add(pid)


    # --------------------------------------------------------
    # Verify mutually exclusive DeepLoc classifications
    # --------------------------------------------------------

    if extracellular & non_extracellular:

        raise RuntimeError(
            "Unexpected localization overlap"
        )

    if (
        extracellular | non_extracellular
    ) != set(records):

        raise RuntimeError(
            "Localization classification incomplete"
        )


    # --------------------------------------------------------
    # Complete prediction table
    # --------------------------------------------------------

    fields = list(combined[0].keys())

    write_csv(

        folder / "DeepLoc_TargetP_combined.csv",

        combined,

        fields

    )


    # --------------------------------------------------------
    # Original Fusarium selection:
    # Extracellular AND TargetP SP
    # --------------------------------------------------------

    final_rows = [

        row for row in combined

        if row["Protein_ID"] in final_ids

    ]

    write_csv(

        folder / "Extracellular_TargetP_SP_final.csv",

        final_rows,

        fields

    )

    write_fasta(

        folder / "Extracellular_TargetP_SP_final.faa",

        records,

        final_ids

    )


    # --------------------------------------------------------
    # Additional non-extracellular FASTA
    # --------------------------------------------------------

    write_fasta(

        folder / "NonExtracellular.faa",

        records,

        non_extracellular

    )


    # --------------------------------------------------------
    # Non-extracellular AND TargetP SP
    # --------------------------------------------------------

    write_fasta(

        folder / "NonExtracellular_TargetP_SP.faa",

        records,

        non_extracellular_sp

    )


    # --------------------------------------------------------
    # Protein ID list
    # --------------------------------------------------------

    (
        folder /
        "Extracellular_TargetP_SP_final_ids.txt"
    ).write_text(

        "".join(
            pid + "\n"
            for pid in sorted(final_ids)
        )

    )

    print("\nCOMPLETED:", genome)

    print("NonGPI input:", len(records))

    print("DeepLoc extracellular:", len(extracellular))

    print("TargetP SP:", len(targetp_sp))

    print("Extracellular + SP:", len(final_ids))

    print("NonExtracellular:", len(non_extracellular))

    print(
        "NonExtracellular + SP:",
        len(non_extracellular_sp)
    )

    return [

        genome,

        len(records),

        len(extracellular),

        len(targetp_sp),

        len(final_ids),

        len(non_extracellular),

        len(non_extracellular_sp),

        "COMPLETED"

    ]


# ============================================================
# 14. CONSOLIDATED SUMMARY
# ============================================================

HEADER = [

    "Genome",

    "NonGPI",

    "DeepLoc_Extracellular",

    "TargetP_SP",

    "Extracellular_TargetP_SP",

    "NonExtracellular",

    "NonExtracellular_TargetP_SP",

    "Status"

]


def update_summary(rows):

    tmp = SUMMARY_FILE.with_suffix(".tsv.tmp")

    with open(
        tmp,
        "w",
        newline="",
        encoding="utf-8"
    ) as handle:

        writer = csv.writer(

            handle,

            delimiter="\t"

        )

        writer.writerow(HEADER)

        writer.writerows(rows.values())

        completed = [

            row for row in rows.values()

            if row[-1] == "COMPLETED"

        ]

        writer.writerow(

            ["TOTAL_COMPLETED"]

            + [

                sum(int(row[i]) for row in completed)

                for i in range(1, 7)

            ]

            + [""]

        )

    tmp.replace(SUMMARY_FILE)


# ============================================================
# 15. MAIN BATCH
# ============================================================

rows = {}

for fasta in fasta_files:

    genome = fasta.parent.name

    records = read_fasta(fasta)

    rows[genome] = [

        genome,

        len(records),

        "", "", "", "", "",

        "PENDING"

    ]

completed = 0

newly_completed = 0

attempted = 0

failed = 0


for number, fasta in enumerate(
    fasta_files,
    start=1
):

    genome = fasta.parent.name

    folder = OUTPUT_DIR / genome

    folder.mkdir(exist_ok=True)

    print("\n" + "=" * 80)

    print(f"GENOME {number}/{TOTAL}: {genome}")

    print("=" * 80)

    try:

        records = read_fasta(fasta)

        verify_input(fasta, folder)

        deeploc_dir = folder / "DeepLoc"

        targetp_dir = folder / "TargetP"

        dl = find_valid_result(

            deeploc_dir,

            "*.csv",

            parse_deeploc,

            records

        )

        tp = find_valid_result(

            targetp_dir,

            "*_summary.targetp2",

            parse_targetp,

            records

        )

        already_valid = (
            dl is not None and tp is not None
        )

        if not already_valid:

            if MAX_FILES > 0 and attempted >= MAX_FILES:

                print("MAX_FILES test limit reached.")

                continue

            attempted += 1

            if dl is None:

                dl = run_deeploc(

                    fasta,

                    deeploc_dir,

                    records

                )

            if tp is None:

                tp = run_targetp(

                    fasta,

                    targetp_dir,

                    records,

                    genome

                )

        else:

            print(
                "Both predictions validated. "
                "No prediction rerun required."
            )

        rows[genome] = create_final_results(

            records,

            dl[1],

            tp[1],

            folder,

            genome

        )

        if already_valid:

            completed += 1

        else:

            newly_completed += 1

        update_summary(rows)

    except KeyboardInterrupt:

        print("\nBatch interrupted safely.")

        print("Completed results preserved.")

        break

    except Exception as exc:

        failed += 1

        rows[genome][-1] = "FAILED"

        print("FAILED:", genome)

        print("Reason:", exc)

        traceback.print_exc()

        update_summary(rows)

        print("Continuing to next isolate.")


# ============================================================
# 16. FINAL SUMMARY
# ============================================================

update_summary(rows)

print("\n" + "=" * 80)

print("BIPOLARIS DEEPLOC + TARGETP FINAL SUMMARY")

print("=" * 80)

print("Total genomes:", TOTAL)

print("Already completed:", completed)

print("Newly completed:", newly_completed)

print("Failed:", failed)

print(
    "Remaining:",
    TOTAL - completed - newly_completed
)

print("Summary:", SUMMARY_FILE)

print("Output:", OUTPUT_DIR)

print("Original NetGPI inputs preserved.")

print("=" * 80)

if failed:

    raise SystemExit(1)

