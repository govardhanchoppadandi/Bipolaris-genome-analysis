#!/usr/bin/env python3

import os
import csv
import shutil
import hashlib
import subprocess

from pathlib import Path
from datetime import datetime
from collections import Counter
from concurrent.futures import (
    ThreadPoolExecutor,
    as_completed
)
from Bio import SeqIO

# ==========================================================
# BIPOLARIS 29 - CHUNK 13D
# Restartable FAMSA alignment generation
# ==========================================================

WORK = Path(os.environ["WORK"])

STATS = WORK / "08_statistics"
CHECK = WORK / "10_checkpoints"
LOGS = WORK / "09_logs" / "FAMSA"

INPUT = WORK / "01_single_copy_orthologues"
OUTPUT = WORK / "02_alignments"

BATCH_CHECK = CHECK / "FAMSA_batches"

WORKERS = 4
THREADS_PER_JOB = 1
BATCH_SIZE = 100

LOGS.mkdir(parents=True, exist_ok=True)
OUTPUT.mkdir(parents=True, exist_ok=True)
BATCH_CHECK.mkdir(parents=True, exist_ok=True)

DONE = CHECK / "CHUNK13D_COMPLETE.txt"

assert (CHECK / "CHUNK12B_COMPLETE.txt").is_file()
assert (CHECK / "CHUNK13B_COMPLETE.txt").is_file()

FAMSA = shutil.which("famsa")

if FAMSA is None:
    raise RuntimeError("FAMSA is not installed.")

DONE.unlink(missing_ok=True)

# ==========================================================
# 1. LOAD ORTHOGROUP LISTS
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

all_ogs = read_list(
    STATS / "Recovered_SingleCopy_OGs.txt"
)

pending = read_list(
    STATS / "Pending_New_MSAs.txt"
)

recovered = read_list(
    STATS / "Validated_Existing_MSAs.txt"
)

assert len(taxa) == 29
assert len(set(taxa)) == 29

assert len(all_ogs) == 4997
assert len(set(all_ogs)) == 4997

assert len(pending) == 1962
assert len(recovered) == 3035

assert len(set(pending)) == len(pending)
assert len(set(recovered)) == len(recovered)

assert not set(pending) & set(recovered)

assert set(pending) | set(recovered) == set(all_ogs)

print("=" * 65)
print("BIPOLARIS 29 - FAMSA ALIGNMENT GENERATION")
print("=" * 65)
print("Started:", datetime.now())
print("Taxa:", len(taxa))
print("Total orthogroups:", len(all_ogs))
print("Recovered MSAs:", len(recovered))
print("Pending MSAs:", len(pending))
print("Parallel workers:", WORKERS)
print("Threads per FAMSA job:", THREADS_PER_JOB)
print("Batch size:", BATCH_SIZE)
print("FAMSA:", FAMSA)

# ==========================================================
# 2. INPUT AND OUTPUT VALIDATION
# ==========================================================

def load_input(og):

    path = INPUT / f"{og}.fa"

    records = list(
        SeqIO.parse(path, "fasta")
    )

    expected = {
        record.id: str(record.seq).upper()
        for record in records
    }

    if (
        len(records) != 29
        or len(expected) != 29
        or set(expected) != set(taxa)
    ):

        raise ValueError(
            f"Invalid input FASTA: {og}"
        )

    for taxon, seq in expected.items():

        if not seq or "-" in seq:

            raise ValueError(
                f"Invalid protein: {og}:{taxon}"
            )

    return expected


def validate_alignment(path, expected):

    if not path.is_file():

        return False, "MISSING_FILE", {}

    try:

        records = list(
            SeqIO.parse(path, "fasta")
        )

    except Exception as exc:

        return False, str(exc), {}

    if len(records) != 29:

        return False, "INCORRECT_SEQUENCE_COUNT", {}

    observed = {
        record.id: str(record.seq).upper()
        for record in records
    }

    if len(observed) != 29:

        return False, "DUPLICATE_HEADERS", {}

    if set(observed) != set(taxa):

        return False, "TAXON_MISMATCH", {}

    lengths = {
        len(seq)
        for seq in observed.values()
    }

    if len(lengths) != 1 or 0 in lengths:

        return False, "UNEQUAL_ALIGNMENT_LENGTH", {}

    for taxon in taxa:

        ungapped = observed[taxon].replace("-", "")

        if ungapped != expected[taxon]:

            return False, "PROTEIN_MISMATCH", {}

    return True, "PASS", observed


def write_standard_alignment(path, aligned):

    with path.open("w") as handle:

        for taxon in taxa:

            seq = aligned[taxon]

            handle.write(f">{taxon}\n")

            for start in range(0, len(seq), 80):

                handle.write(
                    seq[start:start+80] + "\n"
                )

# ==========================================================
# 3. ALIGN INDIVIDUAL ORTHOGROUP
# ==========================================================

def run_alignment(og):

    expected = load_input(og)

    source = INPUT / f"{og}.fa"
    output = OUTPUT / f"{og}.fa"

    valid, reason, aligned = validate_alignment(
        output, expected
    )

    # Restart protection:
    # Existing correct alignments are not regenerated.

    if valid:

        return og, "REUSED_VALID_MSA", ""

    temporary = OUTPUT / f"{og}.famsa.tmp"

    standardized = OUTPUT / f"{og}.standard.tmp"

    temporary.unlink(missing_ok=True)
    standardized.unlink(missing_ok=True)

    log_file = LOGS / f"{og}.log"

    command = [
        FAMSA,
        "-t",
        str(THREADS_PER_JOB),
        str(source),
        str(temporary)
    ]

    try:

        with log_file.open("w") as log:

            log.write(
                "Command: " + " ".join(command) + "\n"
            )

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
                "FAMSA_FAILED",
                f"Exit code: {result.returncode}"
            )

        valid, reason, aligned = validate_alignment(
            temporary, expected
        )

        if not valid:

            return og, "VALIDATION_FAILED", reason

        write_standard_alignment(
            standardized,
            aligned
        )

        valid, reason, _ = validate_alignment(
            standardized,
            expected
        )

        if not valid:

            return og, "OUTPUT_VALIDATION_FAILED", reason

        standardized.replace(output)

        return og, "NEW_FAMSA_MSA", ""

    finally:

        temporary.unlink(missing_ok=True)
        standardized.unlink(missing_ok=True)

# ==========================================================
# 4. BATCH PROCESSING
# ==========================================================

batches = [
    pending[i:i+BATCH_SIZE]
    for i in range(0, len(pending), BATCH_SIZE)
]

counts = Counter()
failures = []

processed = 0

print("\nTotal batches:", len(batches))

print("\n===== STARTING FAMSA BATCHES =====")

report = STATS / "CHUNK13D_FAMSA_Execution.tsv"

with report.open("w", newline="") as handle:

    writer = csv.writer(
        handle,
        delimiter="\t"
    )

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
                f"\n===== BATCH "
                f"{batch_no}/{len(batches)} "
                f"({len(batch)} OGs) =====",
                flush=True
            )

            marker = (
                BATCH_CHECK
                / f"Batch_{batch_no:03d}_COMPLETE.txt"
            )

            marker.unlink(missing_ok=True)

            futures = {
                executor.submit(run_alignment, og): og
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
                    "NEW_FAMSA_MSA",
                    "REUSED_VALID_MSA"
                }:

                    failures.append(
                        (og, status, message)
                    )

                    batch_failed += 1

                    print(
                        f"FAILED: {og} "
                        f"{status} {message}",
                        flush=True
                    )

                if processed % 10 == 0 or \
                   processed == len(pending):

                    handle.flush()

                    print(
                        f"[{processed}/{len(pending)}] "
                        f"New={counts['NEW_FAMSA_MSA']} "
                        f"Reused={counts['REUSED_VALID_MSA']} "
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

                print(
                    f"Batch {batch_no}: COMPLETE",
                    flush=True
                )

            else:

                print(
                    f"Batch {batch_no}: "
                    f"{batch_failed} failures",
                    flush=True
                )

# ==========================================================
# 5. SAVE FAILED ORTHOGROUPS
# ==========================================================

with (
    STATS / "CHUNK13D_Failed_Orthogroups.tsv"
).open("w", newline="") as handle:

    writer = csv.writer(
        handle,
        delimiter="\t"
    )

    writer.writerow([
        "Orthogroup",
        "Status",
        "Message"
    ])

    writer.writerows(failures)

# ==========================================================
# 6. FINAL VALIDATION OF ALL 4997 MSAS
# ==========================================================

print("\n===== FINAL VALIDATION OF ALL MSAS =====")

valid_ogs = []
invalid_ogs = []

total_columns = 0
total_gaps = 0
total_cells = 0
total_residues = 0

manifest = STATS / "Final_MSA_Manifest.tsv"

manifest_tmp = manifest.with_suffix(".tmp")

with manifest_tmp.open("w", newline="") as handle:

    writer = csv.writer(
        handle,
        delimiter="\t"
    )

    writer.writerow([
        "Orthogroup",
        "Sequence_Count",
        "Alignment_Length",
        "Gap_Count",
        "Gap_Percentage",
        "Ungapped_Residues",
        "SHA256",
        "Status"
    ])

    for i, og in enumerate(all_ogs, 1):

        expected = load_input(og)

        path = OUTPUT / f"{og}.fa"

        valid, reason, aligned = validate_alignment(
            path, expected
        )

        if valid:

            valid_ogs.append(og)

            length = len(
                next(iter(aligned.values()))
            )

            gaps = sum(
                seq.count("-")
                for seq in aligned.values()
            )

            cells = 29 * length

            residues = cells - gaps

            total_columns += length
            total_gaps += gaps
            total_cells += cells
            total_residues += residues

            writer.writerow([
                og,
                29,
                length,
                gaps,
                f"{100*gaps/cells:.4f}",
                residues,
                hashlib.sha256(
                    path.read_bytes()
                ).hexdigest(),
                "PASS"
            ])

        else:

            invalid_ogs.append((og, reason))

            writer.writerow([
                og,
                "",
                "",
                "",
                "",
                "",
                "",
                reason
            ])

        if i % 100 == 0 or i == len(all_ogs):

            handle.flush()

            print(
                f"[{i}/{len(all_ogs)}] "
                f"Valid={len(valid_ogs)} "
                f"Invalid={len(invalid_ogs)}",
                flush=True
            )

manifest_tmp.replace(manifest)

(STATS / "Final_Validated_MSA_OGs.txt").write_text(
    "".join(f"{og}\n" for og in valid_ogs)
)

with (
    STATS / "Final_Invalid_MSA_OGs.tsv"
).open("w", newline="") as handle:

    writer = csv.writer(
        handle,
        delimiter="\t"
    )

    writer.writerow([
        "Orthogroup",
        "Reason"
    ])

    writer.writerows(invalid_ogs)

# ==========================================================
# 7. FINAL SUMMARY
# ==========================================================

actual_files = {
    path.name
    for path in OUTPUT.glob("OG*.fa")
}

expected_files = {
    f"{og}.fa"
    for og in all_ogs
}

unexpected = actual_files - expected_files

gap_percentage = (
    100 * total_gaps / total_cells
    if total_cells else 0
)

success = (
    len(valid_ogs) == 4997
    and not invalid_ogs
    and not failures
    and not unexpected
    and total_residues == 74382938
    and actual_files == expected_files
)

lines = [
    "=" * 65,
    "BIPOLARIS 29 - FINAL MSA SUMMARY",
    "=" * 65,
    f"Taxa: {len(taxa)}",
    f"Total verified orthogroups: {len(all_ogs)}",
    f"Originally recovered MSAs: {len(recovered)}",
    f"Pending MSAs at start: {len(pending)}",
    f"New FAMSA MSAs: {counts['NEW_FAMSA_MSA']}",
    f"Reused pending MSAs: {counts['REUSED_VALID_MSA']}",
    f"Execution failures: {len(failures)}",
    f"Final validated MSAs: {len(valid_ogs)}",
    f"Final invalid MSAs: {len(invalid_ogs)}",
    f"Unexpected FASTA files: {len(unexpected)}",
    f"Total alignment columns: {total_columns}",
    f"Total alignment cells: {total_cells}",
    f"Total gap characters: {total_gaps}",
    f"Overall gap percentage: {gap_percentage:.4f}%",
    f"Total ungapped amino acid residues: {total_residues}",
    f"Expected amino acid residues: 74382938",
    f"Final validation: {'PASS' if success else 'FAIL'}",
    f"Completed: {datetime.now()}",
    "Original OrthoFinder files unchanged.",
    "=" * 65
]

summary = "\n".join(lines) + "\n"

(STATS / "CHUNK13D_Final_MSA_Summary.txt").write_text(
    summary
)

print()
print(summary)

if success:

    DONE.write_text(summary)

    print("CHUNK 13D SUCCESSFULLY COMPLETED.")

else:

    raise SystemExit(
        "CHUNK 13D incomplete. "
        "Review failure reports before trimming."
    )

