#!/usr/bin/env python3

import os
import csv
import hashlib

from pathlib import Path
from datetime import datetime
from collections import Counter
from Bio import SeqIO

# ==========================================================
# BIPOLARIS 29 - CHUNK 14G
# Independent final trimming validation
# ==========================================================

WORK = Path(os.environ["WORK"])
TRIMAL = Path(os.environ["TRIMAL"])

INPUT = WORK / "02_alignments"
OUTPUT = WORK / "03_trimmed_alignments"
STATS = WORK / "08_statistics"
CHECK = WORK / "10_checkpoints"

DONE = CHECK / "CHUNK14_COMPLETE.txt"
FINAL_DONE = CHECK / "CHUNK14G_COMPLETE.txt"

assert (CHECK / "CHUNK13D_COMPLETE.txt").is_file()
assert (CHECK / "CHUNK14F_COMPLETE.txt").is_file()

DONE.unlink(missing_ok=True)
FINAL_DONE.unlink(missing_ok=True)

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

    original_manifest = {
        row["Orthogroup"]: row
        for row in csv.DictReader(handle, delimiter="\t")
    }

assert set(original_manifest) == set(ogs)

with (STATS / "CHUNK14F_Recovery_Results.tsv").open() as handle:

    recovery = {
        row["Orthogroup"]: row
        for row in csv.DictReader(handle, delimiter="\t")
    }

assert len(recovery) == 3

assert all(
    row["Status"] == "PASS"
    for row in recovery.values()
)

expected_methods = {
    "OG0001808": "-gt 0.1",
    "OG0001862": "-gt 0.1",
    "OG0003424": "-gt 0.3"
}

assert {
    og: row["Method"]
    for og, row in recovery.items()
} == expected_methods

print("=" * 65)
print("BIPOLARIS 29 - FINAL TRIMMED MSA VALIDATION")
print("=" * 65)
print("Started:", datetime.now())
print("Taxa:", len(taxa))
print("Orthogroups:", len(ogs))
print("Recovered trimming failures:", len(recovery))

# ==========================================================
# 2. VALIDATION FUNCTIONS
# ==========================================================

def sha256(path):

    return hashlib.sha256(
        path.read_bytes()
    ).hexdigest()


trimal_hash = sha256(TRIMAL)


def load_alignment(path):

    records = list(
        SeqIO.parse(path, "fasta")
    )

    data = {
        r.id: str(r.seq).upper()
        for r in records
    }

    if len(records) != 29 or len(data) != 29:
        raise ValueError("Incorrect sequence count")

    if set(data) != set(taxa):
        raise ValueError("Taxon mismatch")

    lengths = {
        len(seq) for seq in data.values()
    }

    if len(lengths) != 1 or 0 in lengths:
        raise ValueError("Invalid alignment length")

    if any(
        not seq.replace("-", "")
        for seq in data.values()
    ):
        raise ValueError("All-gap sequence")

    return data


def verify_columns(original, trimmed):

    source = iter(zip(
        *(original[t] for t in taxa)
    ))

    for column in zip(
        *(trimmed[t] for t in taxa)
    ):

        for candidate in source:

            if candidate == column:
                break

        else:
            return False

    return True


# ==========================================================
# 3. FINAL VALIDATION
# ==========================================================

valid = []
invalid = []

low_retention = []
taxon_qc = []

method_counts = Counter()

total_before = 0
total_after = 0

gaps_before = 0
gaps_after = 0

variable_total = 0
informative_total = 0

constant_total = 0
no_standard_aa_total = 0

standard_aa = set("ACDEFGHIKLMNPQRSTVWY")

manifest_path = (
    STATS / "Final_Trimmed_MSA_Manifest.tsv"
)

manifest_tmp = manifest_path.with_suffix(".tmp")

print("\n===== VALIDATING ALL TRIMMED MSAS =====")

with manifest_tmp.open("w", newline="") as handle:

    writer = csv.writer(handle, delimiter="\t")

    writer.writerow([
        "Orthogroup",
        "Trimming_Method",
        "Taxa",
        "Original_Length",
        "Trimmed_Length",
        "Removed_Columns",
        "Retention_Percentage",
        "Original_Gaps",
        "Trimmed_Gaps",
        "Trimmed_Gap_Percentage",
        "Variable_Sites",
        "Parsimony_Informative_Sites",
        "Constant_Observed_Sites",
        "No_Standard_AA_Sites",
        "Minimum_Taxon_Residues",
        "Minimum_Taxon_Occupancy",
        "Input_SHA256",
        "Output_SHA256",
        "Status"
    ])

    for i, og in enumerate(ogs, 1):

        try:

            source = INPUT / f"{og}.fa"
            output = OUTPUT / f"{og}.fa"

            metadata = (
                OUTPUT / f"{og}.trim_metadata.txt"
            )

            original = load_alignment(source)
            trimmed = load_alignment(output)

            source_hash = sha256(source)
            output_hash = sha256(output)

            if source_hash != original_manifest[og]["SHA256"]:
                raise ValueError("Original MSA checksum mismatch")

            method = expected_methods.get(
                og, "-automated1"
            )

            expected_metadata = (
                method + "\n"
                + source_hash + "\n"
                + trimal_hash + "\n"
                + output_hash + "\n"
            )

            if metadata.read_text() != expected_metadata:
                raise ValueError("Trimming metadata mismatch")

            if og in recovery:

                if output_hash != recovery[og]["SHA256"]:
                    raise ValueError("Recovery checksum mismatch")

            before = len(original[taxa[0]])
            after = len(trimmed[taxa[0]])

            if not 0 < after <= before:
                raise ValueError("Invalid trimmed length")

            if not verify_columns(original, trimmed):
                raise ValueError("Column preservation failed")

            retention = 100 * after / before

            gb = sum(
                seq.count("-")
                for seq in original.values()
            )

            ga = sum(
                seq.count("-")
                for seq in trimmed.values()
            )

            gap_pct = 100 * ga / (29 * after)

            variable = 0
            informative = 0
            constant = 0
            no_standard = 0

            for column in zip(
                *(trimmed[t] for t in taxa)
            ):

                states = Counter(
                    aa for aa in column
                    if aa in standard_aa
                )

                if not states:
                    no_standard += 1

                elif len(states) == 1:
                    constant += 1

                else:
                    variable += 1

                if sum(
                    n >= 2 for n in states.values()
                ) >= 2:

                    informative += 1

            residues = {
                taxon: sum(
                    aa in standard_aa
                    for aa in trimmed[taxon]
                )
                for taxon in taxa
            }

            min_residues = min(residues.values())

            min_occupancy = (
                100 * min_residues / after
            )

            if retention < 50:

                low_retention.append([
                    og,
                    method,
                    before,
                    after,
                    f"{retention:.4f}",
                    variable,
                    informative
                ])

            # Diagnostic flag only:
            # no automatic removal of sequences or OGs.

            for taxon, n in residues.items():

                occupancy = 100 * n / after

                if occupancy < 10 or n < 20:

                    taxon_qc.append([
                        og,
                        taxon,
                        after,
                        n,
                        f"{occupancy:.4f}"
                    ])

            total_before += before
            total_after += after

            gaps_before += gb
            gaps_after += ga

            variable_total += variable
            informative_total += informative
            constant_total += constant
            no_standard_aa_total += no_standard

            method_counts[method] += 1

            valid.append(og)

            writer.writerow([
                og,
                method,
                29,
                before,
                after,
                before-after,
                f"{retention:.4f}",
                gb,
                ga,
                f"{gap_pct:.4f}",
                variable,
                informative,
                constant,
                no_standard,
                min_residues,
                f"{min_occupancy:.4f}",
                source_hash,
                output_hash,
                "PASS"
            ])

        except Exception as exc:

            invalid.append((og, str(exc)))

            print(
                f"FAILED: {og}: {exc}",
                flush=True
            )

        if i % 100 == 0 or i == len(ogs):

            handle.flush()

            print(
                f"[{i}/{len(ogs)}] "
                f"Valid={len(valid)} "
                f"Invalid={len(invalid)}",
                flush=True
            )

manifest_tmp.replace(manifest_path)

# ==========================================================
# 4. SAVE FINAL QC REPORTS
# ==========================================================

def write_table(filename, header, rows):

    with (STATS / filename).open(
        "w", newline=""
    ) as handle:

        writer = csv.writer(
            handle, delimiter="\t"
        )

        writer.writerow(header)
        writer.writerows(rows)


write_table(
    "CHUNK14G_Invalid_MSAs.tsv",
    ["Orthogroup", "Reason"],
    invalid
)

write_table(
    "CHUNK14G_Low_Retention_OGs.tsv",
    [
        "Orthogroup",
        "Method",
        "Original_Length",
        "Trimmed_Length",
        "Retention_Percentage",
        "Variable_Sites",
        "Informative_Sites"
    ],
    low_retention
)

write_table(
    "CHUNK14G_Low_Taxon_Occupancy.tsv",
    [
        "Orthogroup",
        "Taxon",
        "Alignment_Length",
        "Standard_AA_Residues",
        "Occupancy_Percentage"
    ],
    taxon_qc
)

write_table(
    "CHUNK14G_Trimming_Method_Counts.tsv",
    ["Method", "Orthogroups"],
    sorted(method_counts.items())
)

(STATS / "Final_Trimmed_MSA_OGs.txt").write_text(
    "".join(f"{og}\n" for og in valid)
)

# ==========================================================
# 5. VERIFY COMPLETE DATASET
# ==========================================================

actual_files = {
    path.name
    for path in OUTPUT.glob("OG*.fa")
}

expected_files = {
    f"{og}.fa" for og in ogs
}

unexpected = actual_files - expected_files
missing = expected_files - actual_files

success = (
    len(valid) == 4997
    and not invalid
    and not unexpected
    and not missing
    and total_before == 2918195
    and total_after == 2449502
    and gaps_before == 10244717
    and method_counts == Counter({
        "-automated1": 4994,
        "-gt 0.1": 2,
        "-gt 0.3": 1
    })
    and (
        constant_total
        + variable_total
        + no_standard_aa_total
        == total_after
    )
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
# 6. FINAL SUMMARY AND CHECKPOINT
# ==========================================================

lines = [
    "=" * 65,
    "BIPOLARIS 29 - FINAL TRIMMING QC SUMMARY",
    "=" * 65,
    f"Taxa: {len(taxa)}",
    f"Input orthogroups: {len(ogs)}",
    f"Final valid trimmed MSAs: {len(valid)}",
    f"Invalid trimmed MSAs: {len(invalid)}",
    f"Missing FASTA files: {len(missing)}",
    f"Unexpected FASTA files: {len(unexpected)}",
    f"Total aligned sequences: {len(valid)*29}",
    "",
    "TRIMMING METHODS",
    f"automated1: {method_counts['-automated1']}",
    f"gt 0.1: {method_counts['-gt 0.1']}",
    f"gt 0.3: {method_counts['-gt 0.3']}",
    "",
    "ALIGNMENT STATISTICS",
    f"Original alignment columns: {total_before}",
    f"Trimmed alignment columns: {total_after}",
    f"Removed columns: {total_before-total_after}",
    f"Column retention: {retention:.4f}%",
    f"Original gap characters: {gaps_before}",
    f"Trimmed gap characters: {gaps_after}",
    f"Original gap percentage: {gap_before_pct:.4f}%",
    f"Trimmed gap percentage: {gap_after_pct:.4f}%",
    f"Variable sites: {variable_total}",
    f"Parsimony-informative sites: {informative_total}",
    f"Constant observed sites: {constant_total}",
    f"Sites without standard amino acids: {no_standard_aa_total}",
    "",
    "QUALITY CONTROL FLAGS",
    f"OGs retaining less than 50%: {len(low_retention)}",
    f"Low taxon occupancy records: {len(taxon_qc)}",
    f"OGs with low taxon occupancy: "
    f"{len(set(row[0] for row in taxon_qc))}",
    "",
    f"Final validation: {'PASS' if success else 'FAIL'}",
    f"Completed: {datetime.now()}",
    "No alignments modified during final validation.",
    "=" * 65
]

summary = "\n".join(lines) + "\n"

(STATS / "CHUNK14G_Final_Trimming_Summary.txt").write_text(
    summary
)

print()
print(summary)

if success:

    DONE.write_text(summary)
    FINAL_DONE.write_text(summary)

    print("CHUNK 14G SUCCESSFULLY COMPLETED.")
    print("Dataset ready for QC review and concatenation.")

else:

    raise SystemExit(
        "Final validation failed. Review QC reports."
    )

