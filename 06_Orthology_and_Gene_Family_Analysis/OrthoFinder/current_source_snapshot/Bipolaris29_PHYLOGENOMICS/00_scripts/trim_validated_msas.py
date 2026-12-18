#!/usr/bin/env python3

import os
import csv
import hashlib
import subprocess

from pathlib import Path
from datetime import datetime
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from Bio import SeqIO

# ==========================================================
# BIPOLARIS 29 - CHUNK 14
# Restartable trimAl alignment trimming
# ==========================================================

WORK = Path(os.environ["WORK"])

TRIMAL = Path(os.environ["TRIMAL"])

INPUT = WORK / "02_alignments"
OUTPUT = WORK / "03_trimmed_alignments"
STATS = WORK / "08_statistics"
CHECK = WORK / "10_checkpoints"
LOGS = WORK / "09_logs" / "trimAl"

BATCH_CHECK = CHECK / "trimAl_batches"

WORKERS = 4
BATCH_SIZE = 100
METHOD = "-automated1"

OUTPUT.mkdir(parents=True, exist_ok=True)
LOGS.mkdir(parents=True, exist_ok=True)
BATCH_CHECK.mkdir(parents=True, exist_ok=True)

DONE = CHECK / "CHUNK14_COMPLETE.txt"

assert TRIMAL.is_file()
assert (CHECK / "CHUNK13D_COMPLETE.txt").is_file()

DONE.unlink(missing_ok=True)

# ==========================================================
# 1. LOAD VERIFIED DATASET
# ==========================================================

def read_list(path):
    return [
        line.strip()
        for line in path.read_text().splitlines()
        if line.strip()
    ]


taxa = read_list(
    STATS / "Verified_Taxa_Order.txt"
)

ogs = read_list(
    STATS / "Final_Validated_MSA_OGs.txt"
)

assert len(taxa) == len(set(taxa)) == 29
assert len(ogs) == len(set(ogs)) == 4997

with (STATS / "Final_MSA_Manifest.tsv").open() as handle:
    manifest = {
        row["Orthogroup"]: row
        for row in csv.DictReader(handle, delimiter="\t")
    }

assert set(manifest) == set(ogs)

print("=" * 65)
print("BIPOLARIS 29 - TRIMAL ALIGNMENT TRIMMING")
print("=" * 65)
print("Started:", datetime.now())
print("Taxa:", len(taxa))
print("Orthogroups:", len(ogs))
print("Method:", METHOD)
print("Workers:", WORKERS)
print("Batch size:", BATCH_SIZE)
print("trimAl:", TRIMAL)

# ==========================================================
# 2. ALIGNMENT VALIDATION
# ==========================================================

def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_alignment(path):

    records = list(
        SeqIO.parse(path, "fasta")
    )

    data = {
        record.id: str(record.seq).upper()
        for record in records
    }

    if len(records) != 29 or len(data) != 29:
        raise ValueError("Incorrect sequence count")

    if set(data) != set(taxa):
        raise ValueError("Taxon mismatch")

    lengths = {len(seq) for seq in data.values()}

    if len(lengths) != 1 or 0 in lengths:
        raise ValueError("Invalid alignment length")

    if any(not seq.replace("-", "") for seq in data.values()):
        raise ValueError("Empty protein after trimming")

    return data


def validate_trimmed(original, path):

    if not path.is_file():
        return False, "MISSING_FILE", {}

    try:
        trimmed = load_alignment(path)

        before = len(original[taxa[0]])
        after = len(trimmed[taxa[0]])

        if after > before:
            return False, "LENGTH_INCREASED", {}

        # Verify that trimmed columns are an ordered
        # subsequence of original alignment columns.

        source_columns = iter(zip(
            *(original[taxon] for taxon in taxa)
        ))

        trimmed_columns = zip(
            *(trimmed[taxon] for taxon in taxa)
        )

        for column in trimmed_columns:

            for candidate in source_columns:

                if candidate == column:
                    break

            else:
                return False, "COLUMN_MISMATCH", {}

        return True, "PASS", trimmed

    except Exception as exc:

        return False, str(exc), {}


def write_alignment(path, data):

    with path.open("w") as handle:

        for taxon in taxa:

            handle.write(f">{taxon}\n")

            seq = data[taxon]

            for start in range(0, len(seq), 80):

                handle.write(
                    seq[start:start+80] + "\n"
                )


# ==========================================================
# 3. TRIM INDIVIDUAL ORTHOGROUP
# ==========================================================

def trim_og(og):

    source = INPUT / f"{og}.fa"
    output = OUTPUT / f"{og}.fa"

    metadata = OUTPUT / f"{og}.trim_metadata.txt"

    temporary = OUTPUT / f"{og}.trim.tmp"
    standardized = OUTPUT / f"{og}.standard.tmp"

    source_hash = sha256(source)

    if source_hash != manifest[og]["SHA256"]:
        raise ValueError(f"Input checksum mismatch: {og}")

    original = load_alignment(source)

    signature = (
        f"{METHOD}\n"
        f"{source_hash}\n"
        f"{sha256(TRIMAL)}\n"
    )

    # Reuse only previously validated output
    # generated using the same input and method.

    if output.is_file() and metadata.is_file():

        valid, reason, trimmed = validate_trimmed(
            original, output
        )

        expected_metadata = signature + sha256(output) + "\n"

        if valid and metadata.read_text() == expected_metadata:

            return og, "REUSED_VALID_TRIM", ""

    temporary.unlink(missing_ok=True)
    standardized.unlink(missing_ok=True)

    command = [
        str(TRIMAL),
        "-in", str(source),
        "-out", str(temporary),
        METHOD,
        "-fasta"
    ]

    try:

        with (LOGS / f"{og}.log").open("w") as log:

            log.write("Command: " + " ".join(command) + "\n")
            log.flush()

            result = subprocess.run(
                command,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=False
            )

        if result.returncode != 0:

            return (
                og,
                "TRIMAL_FAILED",
                f"Exit code: {result.returncode}"
            )

        valid, reason, trimmed = validate_trimmed(
            original, temporary
        )

        if not valid:
            return og, "VALIDATION_FAILED", reason

        write_alignment(standardized, trimmed)

        valid, reason, _ = validate_trimmed(
            original, standardized
        )

        if not valid:
            return og, "OUTPUT_VALIDATION_FAILED", reason

        standardized.replace(output)

        metadata_tmp = metadata.with_suffix(".tmp")

        metadata_tmp.write_text(
            signature + sha256(output) + "\n"
        )

        metadata_tmp.replace(metadata)

        return og, "NEW_TRIMMED_MSA", ""

    finally:

        temporary.unlink(missing_ok=True)
        standardized.unlink(missing_ok=True)


# ==========================================================
# 4. PROCESS BATCHES
# ==========================================================

batches = [
    ogs[i:i+BATCH_SIZE]
    for i in range(0, len(ogs), BATCH_SIZE)
]

counts = Counter()
failures = []
processed = 0

print("\nTotal batches:", len(batches))

with (
    STATS / "CHUNK14_Trimming_Execution.tsv"
).open("w", newline="") as handle:

    writer = csv.writer(handle, delimiter="\t")

    writer.writerow([
        "Batch",
        "Orthogroup",
        "Status",
        "Message"
    ])

    with ThreadPoolExecutor(
        max_workers=WORKERS
    ) as executor:

        for batch_no, batch in enumerate(batches, 1):

            print(
                f"\n===== BATCH {batch_no}/{len(batches)} "
                f"({len(batch)} OGs) =====",
                flush=True
            )

            marker = (
                BATCH_CHECK /
                f"Batch_{batch_no:03d}_COMPLETE.txt"
            )

            marker.unlink(missing_ok=True)

            futures = {
                executor.submit(trim_og, og): og
                for og in batch
            }

            batch_failed = 0

            for future in as_completed(futures):

                og = futures[future]

                try:

                    og, status, message = future.result()

                except Exception as exc:

                    status = "ERROR"
                    message = str(exc)

                counts[status] += 1
                processed += 1

                writer.writerow([
                    batch_no,
                    og,
                    status,
                    message
                ])

                if status not in {
                    "NEW_TRIMMED_MSA",
                    "REUSED_VALID_TRIM"
                }:

                    failures.append(
                        (og, status, message)
                    )

                    batch_failed += 1

                    print(
                        f"FAILED: {og} {status} {message}",
                        flush=True
                    )

                if processed % 50 == 0 or processed == len(ogs):

                    handle.flush()

                    print(
                        f"[{processed}/{len(ogs)}] "
                        f"Trimmed={counts['NEW_TRIMMED_MSA']} "
                        f"Reused={counts['REUSED_VALID_TRIM']} "
                        f"Failed={len(failures)}",
                        flush=True
                    )

            handle.flush()

            if batch_failed == 0:

                marker.write_text(
                    f"Batch: {batch_no}\n"
                    f"Orthogroups: {len(batch)}\n"
                    f"Completed: {datetime.now()}\n"
                )

                print(f"Batch {batch_no}: COMPLETE")

# ==========================================================
# 5. FINAL VALIDATION AND STATISTICS
# ==========================================================

print("\n===== FINAL TRIMMED MSA VALIDATION =====")

valid_ogs = []
invalid_ogs = []
low_retention = []

total_before = 0
total_after = 0

gaps_before = 0
gaps_after = 0

variable_sites = 0
informative_sites = 0

with (
    STATS / "Trimmed_MSA_Manifest.tsv"
).open("w", newline="") as handle:

    writer = csv.writer(handle, delimiter="\t")

    writer.writerow([
        "Orthogroup",
        "Taxa",
        "Original_Length",
        "Trimmed_Length",
        "Removed_Columns",
        "Retention_Percentage",
        "Original_Gaps",
        "Trimmed_Gaps",
        "Variable_Sites",
        "Parsimony_Informative_Sites",
        "SHA256",
        "Status"
    ])

    for i, og in enumerate(ogs, 1):

        source = INPUT / f"{og}.fa"
        output = OUTPUT / f"{og}.fa"

        original = load_alignment(source)

        valid, reason, trimmed = validate_trimmed(
            original, output
        )

        if not valid:

            invalid_ogs.append((og, reason))
            continue

        valid_ogs.append(og)

        before = len(original[taxa[0]])
        after = len(trimmed[taxa[0]])

        retention = 100 * after / before

        if retention < 50:

            low_retention.append(
                (og, before, after, retention)
            )

        gb = sum(
            seq.count("-") for seq in original.values()
        )

        ga = sum(
            seq.count("-") for seq in trimmed.values()
        )

        variable = 0
        informative = 0

        standard_aa = set("ACDEFGHIKLMNPQRSTVWY")

        for column in zip(
            *(trimmed[taxon] for taxon in taxa)
        ):

            states = Counter(
                aa for aa in column
                if aa in standard_aa
            )

            if len(states) >= 2:
                variable += 1

            if sum(n >= 2 for n in states.values()) >= 2:
                informative += 1

        total_before += before
        total_after += after

        gaps_before += gb
        gaps_after += ga

        variable_sites += variable
        informative_sites += informative

        writer.writerow([
            og,
            29,
            before,
            after,
            before-after,
            f"{retention:.4f}",
            gb,
            ga,
            variable,
            informative,
            sha256(output),
            "PASS"
        ])

        if i % 100 == 0 or i == len(ogs):

            handle.flush()

            print(
                f"[{i}/{len(ogs)}] "
                f"Valid={len(valid_ogs)} "
                f"Invalid={len(invalid_ogs)}",
                flush=True
            )

# ==========================================================
# 6. SAVE QUALITY CONTROL REPORTS
# ==========================================================

(STATS / "Final_Trimmed_MSA_OGs.txt").write_text(
    "".join(f"{og}\n" for og in valid_ogs)
)

with (
    STATS / "CHUNK14_Failed_Orthogroups.tsv"
).open("w", newline="") as handle:

    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(["Orthogroup", "Status", "Message"])
    writer.writerows(failures)

with (
    STATS / "CHUNK14_Invalid_Trimmed_MSAs.tsv"
).open("w", newline="") as handle:

    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(["Orthogroup", "Reason"])
    writer.writerows(invalid_ogs)

with (
    STATS / "CHUNK14_Low_Retention_OGs.tsv"
).open("w", newline="") as handle:

    writer = csv.writer(handle, delimiter="\t")

    writer.writerow([
        "Orthogroup",
        "Original_Length",
        "Trimmed_Length",
        "Retention_Percentage"
    ])

    writer.writerows(low_retention)

actual_files = {
    path.name
    for path in OUTPUT.glob("OG*.fa")
}

expected_files = {
    f"{og}.fa" for og in ogs
}

unexpected = actual_files - expected_files

success = (
    len(valid_ogs) == 4997
    and not failures
    and not invalid_ogs
    and actual_files == expected_files
    and total_before == 2918195
    and gaps_before == 10244717
)

retention = (
    100 * total_after / total_before
    if total_before else 0
)

gap_before_pct = (
    100 * gaps_before / (29 * total_before)
    if total_before else 0
)

gap_after_pct = (
    100 * gaps_after / (29 * total_after)
    if total_after else 0
)

# ==========================================================
# 7. FINAL SUMMARY
# ==========================================================

lines = [
    "=" * 65,
    "BIPOLARIS 29 - TRIMAL FINAL SUMMARY",
    "=" * 65,
    f"Taxa: {len(taxa)}",
    f"Trimming method: {METHOD}",
    f"Input orthogroups: {len(ogs)}",
    f"New trimmed MSAs: {counts['NEW_TRIMMED_MSA']}",
    f"Reused trimmed MSAs: {counts['REUSED_VALID_TRIM']}",
    f"Valid trimmed MSAs: {len(valid_ogs)}",
    f"Invalid trimmed MSAs: {len(invalid_ogs)}",
    f"Execution failures: {len(failures)}",
    f"Unexpected FASTA files: {len(unexpected)}",
    f"Original alignment columns: {total_before}",
    f"Trimmed alignment columns: {total_after}",
    f"Removed columns: {total_before-total_after}",
    f"Column retention: {retention:.4f}%",
    f"Original gap percentage: {gap_before_pct:.4f}%",
    f"Trimmed gap percentage: {gap_after_pct:.4f}%",
    f"Variable sites: {variable_sites}",
    f"Parsimony-informative sites: {informative_sites}",
    f"OGs retaining less than 50% of columns: {len(low_retention)}",
    f"Final validation: {'PASS' if success else 'FAIL'}",
    f"Completed: {datetime.now()}",
    "Original untrimmed alignments unchanged.",
    "=" * 65
]

summary = "\n".join(lines) + "\n"

(STATS / "CHUNK14_Trimming_Summary.txt").write_text(
    summary
)

print()
print(summary)

if success:

    DONE.write_text(summary)

    print("CHUNK 14 SUCCESSFULLY COMPLETED.")

else:

    raise SystemExit(
        "CHUNK 14 incomplete. Review failure reports."
    )

