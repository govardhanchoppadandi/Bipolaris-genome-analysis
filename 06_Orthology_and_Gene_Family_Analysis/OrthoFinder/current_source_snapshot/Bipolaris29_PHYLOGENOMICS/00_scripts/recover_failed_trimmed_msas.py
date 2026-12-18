#!/usr/bin/env python3

import os
import csv
import hashlib
import subprocess

from pathlib import Path
from datetime import datetime
from Bio import SeqIO

WORK = Path(os.environ["WORK"])
TRIMAL = Path(os.environ["TRIMAL"])

INPUT = WORK / "02_alignments"
OUTPUT = WORK / "03_trimmed_alignments"
STATS = WORK / "08_statistics"
CHECK = WORK / "10_checkpoints"
LOGS = WORK / "09_logs/trimAl_recovery"

LOGS.mkdir(parents=True, exist_ok=True)

assert (CHECK / "CHUNK13D_COMPLETE.txt").is_file()

taxa = (
    STATS / "Verified_Taxa_Order.txt"
).read_text().splitlines()

assert len(taxa) == len(set(taxa)) == 29

with (
    STATS / "CHUNK14_Failed_Orthogroups.tsv"
).open() as handle:

    failed = [
        row["Orthogroup"]
        for row in csv.DictReader(handle, delimiter="\t")
    ]

assert set(failed) == {
    "OG0001808",
    "OG0001862",
    "OG0003424"
}

methods = [
    ["-gt", "0.8"],
    ["-gt", "0.7"],
    ["-gt", "0.5"],
    ["-gt", "0.3"],
    ["-gt", "0.1"],
    ["-noallgaps"]
]

def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_alignment(path):

    records = list(SeqIO.parse(path, "fasta"))

    data = {
        r.id: str(r.seq).upper()
        for r in records
    }

    return records, data


def validate(original, path):

    if not path.is_file():
        return False, "Missing output", {}

    records, trimmed = load_alignment(path)

    if len(records) != 29 or len(trimmed) != 29:

        missing = sorted(set(taxa) - set(trimmed))

        return (
            False,
            f"Sequence count={len(records)}; "
            f"Missing={','.join(missing)}",
            {}
        )

    if set(trimmed) != set(taxa):
        return False, "Taxon mismatch", {}

    lengths = {len(s) for s in trimmed.values()}

    if len(lengths) != 1 or 0 in lengths:
        return False, "Invalid alignment length", {}

    if any(
        not seq.replace("-", "")
        for seq in trimmed.values()
    ):
        return False, "All-gap sequence", {}

    source_columns = iter(zip(
        *(original[t] for t in taxa)
    ))

    for column in zip(
        *(trimmed[t] for t in taxa)
    ):

        for candidate in source_columns:

            if candidate == column:
                break

        else:
            return False, "Column mismatch", {}

    return True, "PASS", trimmed


print("=" * 65)
print("BIPOLARIS 29 - FAILED TRIMMING RECOVERY")
print("=" * 65)
print("Started:", datetime.now())
print("Failed orthogroups:", len(failed))

results = []
attempts = []

for og in failed:

    print(f"\n===== RECOVERING {og} =====")

    source = INPUT / f"{og}.fa"
    output = OUTPUT / f"{og}.fa"

    records, original = load_alignment(source)

    assert len(records) == len(original) == 29
    assert set(original) == set(taxa)

    before = len(original[taxa[0]])

    recovered = False

    for index, method in enumerate(methods, 1):

        method_name = " ".join(method)

        temporary = LOGS / f"{og}.attempt{index}.fa"

        temporary.unlink(missing_ok=True)

        command = [
            str(TRIMAL),
            "-in", str(source),
            "-out", str(temporary),
            *method,
            "-fasta"
        ]

        print("Testing:", method_name)

        with (
            LOGS / f"{og}.attempt{index}.log"
        ).open("w") as log:

            log.write(
                "Command: " + " ".join(command) + "\n"
            )

            log.flush()

            run = subprocess.run(
                command,
                stdout=log,
                stderr=subprocess.STDOUT
            )

        if run.returncode != 0:

            attempts.append([
                og, method_name,
                "FAIL", f"Exit code {run.returncode}"
            ])

            continue

        valid, reason, trimmed = validate(
            original, temporary
        )

        attempts.append([
            og, method_name,
            "PASS" if valid else "FAIL",
            reason
        ])

        if not valid:

            print("Rejected:", reason)

            continue

        after = len(trimmed[taxa[0]])

        standardized = OUTPUT / f"{og}.recovery.tmp"

        with standardized.open("w") as handle:

            for taxon in taxa:

                handle.write(f">{taxon}\n")

                seq = trimmed[taxon]

                for start in range(0, len(seq), 80):

                    handle.write(
                        seq[start:start+80] + "\n"
                    )

        valid, reason, _ = validate(
            original, standardized
        )

        if not valid:
            raise RuntimeError(reason)

        standardized.replace(output)

        metadata = OUTPUT / f"{og}.trim_metadata.txt"

        metadata.write_text(
            method_name + "\n"
            + sha256(source) + "\n"
            + sha256(TRIMAL) + "\n"
            + sha256(output) + "\n"
        )

        retention = 100 * after / before

        results.append([
            og,
            method_name,
            29,
            before,
            after,
            f"{retention:.4f}",
            sha256(output),
            "PASS"
        ])

        print("Recovery: PASS")
        print("Method:", method_name)
        print("Taxa: 29")
        print("Original columns:", before)
        print("Recovered columns:", after)
        print(f"Retention: {retention:.4f}%")

        recovered = True

        break

    if not recovered:

        results.append([
            og, "", "", before, "", "", "", "FAIL"
        ])

with (
    STATS / "CHUNK14F_Recovery_Attempts.tsv"
).open("w", newline="") as handle:

    writer = csv.writer(handle, delimiter="\t")

    writer.writerow([
        "Orthogroup",
        "Method",
        "Status",
        "Message"
    ])

    writer.writerows(attempts)

with (
    STATS / "CHUNK14F_Recovery_Results.tsv"
).open("w", newline="") as handle:

    writer = csv.writer(handle, delimiter="\t")

    writer.writerow([
        "Orthogroup",
        "Method",
        "Taxa",
        "Original_Length",
        "Trimmed_Length",
        "Retention_Percentage",
        "SHA256",
        "Status"
    ])

    writer.writerows(results)

passed = sum(row[-1] == "PASS" for row in results)

summary = (
    f"Failed orthogroups: {len(failed)}\n"
    f"Successfully recovered: {passed}\n"
    f"Unresolved orthogroups: {len(failed)-passed}\n"
    f"Completed: {datetime.now()}\n"
    "Original alignments unchanged.\n"
)

print("\n" + summary)

(STATS / "CHUNK14F_Recovery_Summary.txt").write_text(
    summary
)

if passed == len(failed):

    (CHECK / "CHUNK14F_COMPLETE.txt").write_text(
        summary
    )

    print("CHUNK 14F SUCCESSFULLY COMPLETED.")

else:

    raise SystemExit("Recovery incomplete.")

