#!/usr/bin/env python3

import os
import csv
import hashlib
from pathlib import Path
from collections import Counter
from datetime import datetime
from Bio import SeqIO

# ==========================================================
# BIPOLARIS 29 - CHUNK 13B
# Validate and recover existing multiple sequence alignments
# ==========================================================

WORK = Path(os.environ["WORK"])
RES = Path(os.environ["RES"])

STATS = WORK / "08_statistics"
CHECK = WORK / "10_checkpoints"

SCO = WORK / "01_single_copy_orthologues"
OUT = WORK / "02_alignments"

MSA = RES / "MultipleSequenceAlignments"

OUT.mkdir(parents=True, exist_ok=True)

DONE = CHECK / "CHUNK13B_COMPLETE.txt"

DONE.unlink(missing_ok=True)

assert (CHECK / "CHUNK12B_COMPLETE.txt").is_file()

print("=" * 65)
print("BIPOLARIS 29 - EXISTING MSA RECOVERY")
print("=" * 65)
print("Started:", datetime.now())

# ==========================================================
# 1. LOAD VERIFIED TAXA AND ORTHOGROUPS
# ==========================================================

taxa = [
    line.strip()
    for line in (
        STATS / "Verified_Taxa_Order.txt"
    ).read_text().splitlines()
    if line.strip()
]

ogs = [
    line.strip()
    for line in (
        STATS / "Recovered_SingleCopy_OGs.txt"
    ).read_text().splitlines()
    if line.strip()
]

assert len(taxa) == 29
assert len(set(taxa)) == 29

assert len(ogs) == 4997
assert len(set(ogs)) == 4997

print("Taxa:", len(taxa))
print("Verified orthogroups:", len(ogs))

# ==========================================================
# 2. LOAD GENOME-SPECIFIC PROTEIN MAPPING
# ==========================================================

protein_map = {}

with (
    STATS / "Recovered_Protein_Mapping.tsv"
).open() as handle:

    reader = csv.DictReader(
        handle,
        delimiter="\t"
    )

    for row in reader:

        og = row["Table_Orthogroup"]
        taxon = row["Taxon"]
        gene = row["Original_Protein_ID"]

        key = (og, taxon)

        if key in protein_map:
            raise ValueError(
                f"Duplicate protein mapping: {key}"
            )

        protein_map[key] = gene

assert len(protein_map) == 4997 * 29

print("Protein mappings:", len(protein_map))

# ==========================================================
# 3. VALIDATION FUNCTIONS
# ==========================================================

def ungap(sequence):

    return sequence.upper().replace("-", "")


def load_expected(og):

    records = list(
        SeqIO.parse(SCO / f"{og}.fa", "fasta")
    )

    expected = {
        record.id: str(record.seq).upper()
        for record in records
    }

    assert len(records) == 29
    assert set(expected) == set(taxa)

    return expected


def validate_standard_alignment(path, expected):

    if not path.is_file():

        return False, {}

    records = list(
        SeqIO.parse(path, "fasta")
    )

    if len(records) != 29:

        return False, {}

    observed = {
        record.id: str(record.seq).upper()
        for record in records
    }

    if len(observed) != 29:

        return False, {}

    if set(observed) != set(taxa):

        return False, {}

    lengths = {
        len(seq)
        for seq in observed.values()
    }

    if len(lengths) != 1 or 0 in lengths:

        return False, {}

    for taxon in taxa:

        if ungap(observed[taxon]) != expected[taxon]:

            return False, {}

    return True, observed


def validate_exported_alignment(path, og, expected):

    if not path.is_file():

        return False, "MISSING_MSA", {}

    records = list(
        SeqIO.parse(path, "fasta")
    )

    if len(records) != 29:

        return False, "INCORRECT_SEQUENCE_COUNT", {}

    lengths = {
        len(record.seq)
        for record in records
    }

    if len(lengths) != 1 or 0 in lengths:

        return False, "UNEQUAL_ALIGNMENT_LENGTH", {}

    # Construct expected exported FASTA identifiers.
    # Account for OrthoFinder's period-to-underscore
    # conversion in some taxon names.

    aliases = {}

    for taxon in taxa:

        gene = protein_map[(og, taxon)]

        names = {
            taxon,
            taxon.replace(".", "_")
        }

        for name in names:

            header = f"{name}_{gene}"

            aliases.setdefault(
                header, set()
            ).add(taxon)

    aligned = {}

    for record in records:

        seq = str(record.seq).upper()

        possible = aliases.get(
            record.id, set()
        )

        if not possible:

            return False, "HEADER_MISMATCH", {}

        matching = [
            taxon
            for taxon in possible
            if ungap(seq) == expected[taxon]
        ]

        if len(matching) != 1:

            return False, "PROTEIN_SEQUENCE_MISMATCH", {}

        taxon = matching[0]

        if taxon in aligned:

            return False, "DUPLICATE_TAXON", {}

        aligned[taxon] = seq

    if set(aligned) != set(taxa):

        return False, "MISSING_TAXON", {}

    return True, "PASS", aligned


def save_alignment(path, aligned):

    temp = path.with_suffix(".fa.tmp")

    with temp.open("w") as handle:

        for taxon in taxa:

            seq = aligned[taxon]

            handle.write(f">{taxon}\n")

            for start in range(0, len(seq), 80):

                handle.write(
                    seq[start:start+80] + "\n"
                )

    temp.replace(path)

# ==========================================================
# 4. VALIDATE EXISTING ALIGNMENTS
# ==========================================================

recovered = []
pending = []

status_counts = Counter()

report = STATS / "CHUNK13B_MSA_Validation.tsv"

temp_report = report.with_suffix(".tmp")

print("\n===== VALIDATING EXISTING MSAS =====")

with temp_report.open("w", newline="") as handle:

    writer = csv.writer(
        handle,
        delimiter="\t"
    )

    writer.writerow([
        "Orthogroup",
        "Status",
        "Sequence_Count",
        "Alignment_Length",
        "Gap_Percentage",
        "Output_SHA256"
    ])

    for i, og in enumerate(ogs, 1):

        expected = load_expected(og)

        output = OUT / f"{og}.fa"

        source = MSA / f"{og}.fa"

        valid, aligned = validate_standard_alignment(
            output, expected
        )

        if valid:

            status = "VALIDATED_EXISTING_OUTPUT"

        else:

            valid, status, aligned = (
                validate_exported_alignment(
                    source, og, expected
                )
            )

            if valid:

                save_alignment(output, aligned)

                valid, aligned = (
                    validate_standard_alignment(
                        output, expected
                    )
                )

                if not valid:

                    raise ValueError(
                        f"Output validation failed: {og}"
                    )

                status = "RECOVERED_ORTHOFINDER_MSA"

        status_counts[status] += 1

        if valid:

            recovered.append(og)

            length = len(
                next(iter(aligned.values()))
            )

            gaps = sum(
                seq.count("-")
                for seq in aligned.values()
            )

            gap_percentage = (
                100 * gaps / (29 * length)
            )

            writer.writerow([
                og,
                status,
                29,
                length,
                f"{gap_percentage:.4f}",
                hashlib.sha256(
                    output.read_bytes()
                ).hexdigest()
            ])

        else:

            pending.append(og)

            writer.writerow([
                og,
                status,
                "",
                "",
                "",
                ""
            ])

        if i % 100 == 0 or i == len(ogs):

            handle.flush()

            print(
                f"[{i}/{len(ogs)}] "
                f"Recovered={len(recovered)} "
                f"Pending={len(pending)}",
                flush=True
            )

temp_report.replace(report)

# ==========================================================
# 5. SAVE RECOVERED AND PENDING LISTS
# ==========================================================

assert len(recovered) + len(pending) == 4997

assert not set(recovered) & set(pending)

(STATS / "Validated_Existing_MSAs.txt").write_text(
    "".join(f"{og}\n" for og in recovered)
)

(STATS / "Pending_New_MSAs.txt").write_text(
    "".join(f"{og}\n" for og in pending)
)

# ==========================================================
# 6. FINAL SUMMARY
# ==========================================================

lines = [
    "=" * 65,
    "BIPOLARIS 29 - MSA RECOVERY SUMMARY",
    "=" * 65,
    f"Taxa: {len(taxa)}",
    f"Total verified orthogroups: {len(ogs)}",
    f"Validated existing MSAs: {len(recovered)}",
    f"Pending new MSAs: {len(pending)}",
    f"Recovery percentage: {100*len(recovered)/len(ogs):.4f}%",
    "",
    "VALIDATION STATUS COUNTS"
]

for status, count in sorted(status_counts.items()):

    lines.append(f"{status}: {count}")

lines.extend([
    "",
    f"Output directory: {OUT}",
    f"Completed: {datetime.now()}",
    "Original OrthoFinder files unchanged.",
    "=" * 65
])

summary = "\n".join(lines) + "\n"

(STATS / "CHUNK13B_MSA_Recovery_Summary.txt").write_text(
    summary
)

DONE.write_text(summary)

print()
print(summary)

