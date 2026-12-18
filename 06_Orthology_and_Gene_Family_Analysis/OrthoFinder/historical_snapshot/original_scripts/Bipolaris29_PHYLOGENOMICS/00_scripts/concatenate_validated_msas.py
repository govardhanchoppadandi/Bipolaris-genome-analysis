#!/usr/bin/env python3

import os
import csv
import hashlib

from pathlib import Path
from collections import Counter
from datetime import datetime
from Bio import SeqIO

WORK = Path(os.environ["WORK"])
STATS = WORK / "08_statistics"
INPUT = WORK / "03_trimmed_alignments"
OUTPUT = WORK / "04_concatenated_alignment"
PART = WORK / "05_partitions"
CHECK = WORK / "10_checkpoints"

DONE = CHECK / "CHUNK15_COMPLETE.txt"

assert (CHECK / "CHUNK14G_COMPLETE.txt").is_file()

DONE.unlink(missing_ok=True)

AA = set("ACDEFGHIKLMNPQRSTVWY")

def read_list(path):
    return [
        x.strip()
        for x in path.read_text().splitlines()
        if x.strip()
    ]

def read_tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write_tsv(path, header, rows):
    with path.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)

def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

taxa = read_list(STATS / "Verified_Taxa_Order.txt")

ogs = sorted(read_list(
    STATS / "Final_Trimmed_MSA_OGs.txt"
))

manifest = {
    r["Orthogroup"]: r
    for r in read_tsv(
        STATS / "Final_Trimmed_MSA_Manifest.tsv"
    )
}

assert len(taxa) == len(set(taxa)) == 29
assert len(ogs) == len(set(ogs)) == 4997
assert set(ogs) == set(manifest)
assert all(r["Status"] == "PASS"
           for r in manifest.values())

assert sum(
    int(r["Trimmed_Length"])
    for r in manifest.values()
) == 2449502

print("=" * 65)
print("BIPOLARIS 29 - SUPERMATRIX CONCATENATION")
print("=" * 65)
print("Started:", datetime.now())
print("Taxa:", len(taxa))
print("Orthogroups:", len(ogs))

# --------------------------------------------------
# QC FILTERS
# --------------------------------------------------

low_retention = {
    r["Orthogroup"]
    for r in read_tsv(
        STATS / "CHUNK14G_Low_Retention_OGs.tsv"
    )
}

low_occupancy = {
    r["Orthogroup"]
    for r in read_tsv(
        STATS / "CHUNK14G_Low_Taxon_Occupancy.tsv"
    )
}

alternative = {
    og for og, r in manifest.items()
    if r["Trimming_Method"] != "-automated1"
}

assert len(low_retention) == 230
assert len(low_occupancy) == 3
assert len(alternative) == 3

excluded = (
    low_retention | low_occupancy | alternative
)

assert excluded <= set(ogs)

filtered = [
    og for og in ogs
    if og not in excluded
]

exclusion_rows = []

for og in sorted(excluded):

    reasons = []

    if og in low_retention:
        reasons.append("LOW_RETENTION")

    if og in low_occupancy:
        reasons.append("LOW_OCCUPANCY")

    if og in alternative:
        reasons.append("ALTERNATIVE_TRIMMING")

    exclusion_rows.append([
        og,
        ";".join(reasons),
        manifest[og]["Trimmed_Length"]
    ])

write_tsv(
    STATS / "CHUNK15_QC_Excluded_Orthogroups.tsv",
    ["Orthogroup", "Reason", "Trimmed_Length"],
    exclusion_rows
)

print("Full dataset:", len(ogs))
print("QC-filtered dataset:", len(filtered))
print("Excluded orthogroups:", len(excluded))

# --------------------------------------------------
# LOAD AND VALIDATE ALIGNMENTS
# --------------------------------------------------

alignments = {}

print("\n===== VERIFYING INPUT ALIGNMENTS =====")

for i, og in enumerate(ogs, 1):

    path = INPUT / f"{og}.fa"

    row = manifest[og]

    assert sha256(path) == row["Output_SHA256"], og

    records = list(SeqIO.parse(path, "fasta"))

    data = {
        r.id: str(r.seq).upper()
        for r in records
    }

    assert len(records) == len(data) == 29, og
    assert set(data) == set(taxa), og

    length = int(row["Trimmed_Length"])

    assert all(
        len(s) == length
        for s in data.values()
    ), og

    assert all(
        s.replace("-", "")
        for s in data.values()
    ), og

    alignments[og] = data

    if i % 250 == 0 or i == len(ogs):
        print(
            f"[{i}/{len(ogs)}] Verified={i}",
            flush=True
        )

# --------------------------------------------------
# CONCATENATION
# --------------------------------------------------

def concatenate(dataset, selected):

    print(f"\n===== {dataset} =====")

    folder = OUTPUT / dataset
    pdir = PART / dataset

    folder.mkdir(parents=True, exist_ok=True)
    pdir.mkdir(parents=True, exist_ok=True)

    prefix = f"Bipolaris29_{dataset}"

    chunks = {t: [] for t in taxa}

    coordinates = []
    problematic = []

    start = 1

    for i, og in enumerate(selected, 1):

        data = alignments[og]
        row = manifest[og]

        length = int(row["Trimmed_Length"])
        end = start + length - 1

        for t in taxa:
            chunks[t].append(data[t])

        coordinates.append([
            og, start, end, length,
            row["Trimming_Method"],
            row["Variable_Sites"],
            row["Parsimony_Informative_Sites"]
        ])

        if int(row["No_Standard_AA_Sites"]):

            found = 0

            for pos, column in enumerate(
                zip(*(data[t] for t in taxa)), 1
            ):

                if not any(a in AA for a in column):

                    problematic.append([
                        og, pos,
                        start + pos - 1,
                        "".join(column)
                    ])

                    found += 1

            assert found == int(
                row["No_Standard_AA_Sites"]
            )

        start = end + 1

        if i % 500 == 0 or i == len(selected):
            print(
                f"[{i}/{len(selected)}] Columns={end}",
                flush=True
            )

    matrix = {
        t: "".join(chunks[t])
        for t in taxa
    }

    del chunks

    length = start - 1

    assert all(
        len(s) == length
        for s in matrix.values()
    )

    assert sum(r[3] for r in coordinates) == length

    previous = 0

    for r in coordinates:
        assert r[1] == previous + 1
        assert r[2] - r[1] + 1 == r[3]
        previous = r[2]

    assert previous == length

    # FASTA output

    fasta = folder / f"{prefix}.fa"
    temp = fasta.with_suffix(".fa.tmp")

    with temp.open("w") as f:

        for t in taxa:

            f.write(f">{t}\n")

            seq = matrix[t]

            for i in range(0, length, 80):
                f.write(seq[i:i+80] + "\n")

    temp.replace(fasta)

    # Relaxed PHYLIP output

    phylip = folder / f"{prefix}.phy"
    temp = phylip.with_suffix(".phy.tmp")

    with temp.open("w") as f:

        f.write(f"29 {length}\n")

        for t in taxa:
            f.write(f"{t} {matrix[t]}\n")

    temp.replace(phylip)

    # Verify FASTA and PHYLIP

    records = list(SeqIO.parse(fasta, "fasta"))

    assert [r.id for r in records] == taxa

    for r in records:
        assert str(r.seq) == matrix[r.id]

    with phylip.open() as f:

        assert f.readline().split() == [
            "29", str(length)
        ]

        for t in taxa:
            name, seq = f.readline().split()
            assert name == t
            assert seq == matrix[t]

        assert not f.read().strip()

    # Gene coordinates

    write_tsv(
        pdir / f"{prefix}_Coordinates.tsv",
        [
            "Orthogroup", "Start", "End", "Length",
            "Trimming_Method", "Variable_Sites",
            "Parsimony_Informative_Sites"
        ],
        coordinates
    )

    # Candidate RAxML-NG partition file

    with (
        pdir / f"{prefix}_LG_G4_Partitions.txt"
    ).open("w") as f:

        for og, first, last, *_ in coordinates:
            f.write(
                f"LG+G4, {og} = {first}-{last}\n"
            )

    (folder / "Included_Orthogroups.txt").write_text(
        "".join(og + "\n" for og in selected)
    )

    # Taxon statistics

    taxon_rows = []
    total_gaps = 0
    total_standard = 0
    total_other = 0
    alphabet = Counter()

    for t in taxa:

        counts = Counter(matrix[t])

        alphabet.update(counts)

        gaps = counts.get("-", 0)

        standard = sum(
            counts.get(a, 0) for a in AA
        )

        other = length - gaps - standard

        total_gaps += gaps
        total_standard += standard
        total_other += other

        taxon_rows.append([
            t, length, standard, gaps, other,
            f"{100*gaps/length:.6f}",
            f"{100*standard/length:.6f}"
        ])

    write_tsv(
        folder / f"{prefix}_Taxon_Statistics.tsv",
        [
            "Taxon", "Alignment_Length",
            "Standard_AA", "Gap_Characters",
            "Other_Characters", "Gap_Percentage",
            "Standard_AA_Occupancy"
        ],
        taxon_rows
    )

    write_tsv(
        folder / f"{prefix}_Character_Counts.tsv",
        ["Character", "Count"],
        sorted(alphabet.items())
    )

    write_tsv(
        folder / f"{prefix}_No_Standard_AA_Sites.tsv",
        [
            "Orthogroup", "Local_Position",
            "Supermatrix_Position", "Column_Characters"
        ],
        problematic
    )

    variable = sum(
        int(manifest[og]["Variable_Sites"])
        for og in selected
    )

    informative = sum(
        int(manifest[og]["Parsimony_Informative_Sites"])
        for og in selected
    )

    constant = sum(
        int(manifest[og]["Constant_Observed_Sites"])
        for og in selected
    )

    no_standard = sum(
        int(manifest[og]["No_Standard_AA_Sites"])
        for og in selected
    )

    cells = length * 29

    assert total_gaps == sum(
        int(manifest[og]["Trimmed_Gaps"])
        for og in selected
    )

    assert total_standard + total_other + total_gaps == cells

    assert constant + variable + no_standard == length

    assert len(problematic) == no_standard

    if dataset == "Full_Dataset":

        assert len(selected) == 4997
        assert length == 2449502
        assert total_gaps == 2166526
        assert variable == 276886
        assert informative == 70970
        assert constant == 2172614
        assert no_standard == 2

    else:

        assert set(selected) == set(ogs) - excluded

    summary = "\n".join([
        "=" * 65,
        f"BIPOLARIS 29 - {dataset}",
        "=" * 65,
        "Taxa: 29",
        f"Orthogroups: {len(selected)}",
        f"Alignment length: {length}",
        f"Total alignment cells: {cells}",
        f"Standard amino acid residues: {total_standard}",
        f"Gap characters: {total_gaps}",
        f"Other characters: {total_other}",
        f"Gap percentage: {100*total_gaps/cells:.6f}%",
        f"Constant observed sites: {constant}",
        f"Variable sites: {variable}",
        f"Parsimony-informative sites: {informative}",
        f"Sites without standard amino acids: {no_standard}",
        f"Partitions: {len(coordinates)}",
        f"FASTA SHA256: {sha256(fasta)}",
        f"PHYLIP SHA256: {sha256(phylip)}",
        "FASTA validation: PASS",
        "PHYLIP validation: PASS",
        "Partition coordinate validation: PASS",
        f"Completed: {datetime.now()}",
        "=" * 65
    ]) + "\n"

    (folder / f"{prefix}_Summary.txt").write_text(summary)

    print(summary)

    return [
        dataset, 29, len(selected), length,
        cells, total_gaps,
        f"{100*total_gaps/cells:.6f}",
        variable, informative, constant,
        no_standard, "PASS"
    ]

# --------------------------------------------------
# GENERATE BOTH DATASETS
# --------------------------------------------------

results = [
    concatenate("Full_Dataset", ogs),
    concatenate("QC_Filtered_Dataset", filtered)
]

write_tsv(
    STATS / "CHUNK15_Supermatrix_Comparison.tsv",
    [
        "Dataset", "Taxa", "Orthogroups",
        "Alignment_Length", "Alignment_Cells",
        "Gap_Characters", "Gap_Percentage",
        "Variable_Sites",
        "Parsimony_Informative_Sites",
        "Constant_Observed_Sites",
        "No_Standard_AA_Sites", "Status"
    ],
    results
)

summary = (
    "BIPOLARIS 29 - CHUNK 15 COMPLETE\n"
    "Taxa: 29\n"
    f"Full dataset orthogroups: {len(ogs)}\n"
    f"Full dataset sites: {results[0][3]}\n"
    f"QC-filtered orthogroups: {len(filtered)}\n"
    f"QC-filtered sites: {results[1][3]}\n"
    f"Unique excluded orthogroups: {len(excluded)}\n"
    "FASTA validation: PASS\n"
    "PHYLIP validation: PASS\n"
    "Partition coordinate validation: PASS\n"
    "Final validation: PASS\n"
    f"Completed: {datetime.now()}\n"
    "Original trimmed alignments unchanged.\n"
)

(STATS / "CHUNK15_Final_Summary.txt").write_text(summary)

DONE.write_text(summary)

print(summary)

print("CHUNK 15 SUCCESSFULLY COMPLETED.")

