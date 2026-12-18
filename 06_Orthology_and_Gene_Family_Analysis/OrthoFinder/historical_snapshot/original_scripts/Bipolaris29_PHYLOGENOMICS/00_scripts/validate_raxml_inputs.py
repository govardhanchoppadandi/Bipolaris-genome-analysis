#!/usr/bin/env python3

import os
import csv
import hashlib

from pathlib import Path
from datetime import datetime
from collections import Counter
from Bio import SeqIO

WORK = Path(os.environ["WORK"])

STATS = WORK / "08_statistics"
CHECK = WORK / "10_checkpoints"
ALIGN = WORK / "04_concatenated_alignment"
PART = WORK / "05_partitions"

assert (CHECK / "CHUNK15_COMPLETE.txt").is_file()

DONE = CHECK / "CHUNK16C_COMPLETE.txt"
DONE.unlink(missing_ok=True)

AA = set("ACDEFGHIKLMNPQRSTVWY")

taxa = (
    STATS / "Verified_Taxa_Order.txt"
).read_text().splitlines()

assert len(taxa) == len(set(taxa)) == 29

datasets = {
    "Full_Dataset": {
        "ogs": 4997,
        "sites": 2449502,
        "gaps": 2166526,
        "other": 213,
        "sha256": (
            "60566c70ff12c677f730817ad7d6f77c470"
            "c18db166c54b52d317c0e495c93cb"
        )
    },
    "QC_Filtered_Dataset": {
        "ogs": 4763,
        "sites": 2392065,
        "gaps": 2111792,
        "other": 210,
        "sha256": (
            "0151fc1d88edb4cd34e11680809380699"
            "39c09647068e203ab78113e39a2ca99"
        )
    }
}

def read_tsv(path):
    with path.open() as handle:
        return list(
            csv.DictReader(handle, delimiter="\t")
        )

def sha256(path):
    return hashlib.sha256(
        path.read_bytes()
    ).hexdigest()

results = []
characters = []
identical_pairs = []

print("=" * 65)
print("BIPOLARIS 29 - RAXML INPUT VALIDATION")
print("=" * 65)
print("Started:", datetime.now())

for dataset, expected in datasets.items():

    print(f"\n===== {dataset} =====")

    prefix = f"Bipolaris29_{dataset}"

    folder = ALIGN / dataset

    fasta = folder / f"{prefix}.fa"
    phylip = folder / f"{prefix}.phy"

    pdir = PART / dataset

    coordinate_file = (
        pdir / f"{prefix}_Coordinates.tsv"
    )

    partition_file = (
        pdir / f"{prefix}_LG_G4_Partitions.txt"
    )

    # ----------------------------------------------
    # Verify FASTA checksum
    # ----------------------------------------------

    assert sha256(fasta) == expected["sha256"]

    print("FASTA checksum: PASS")

    records = list(
        SeqIO.parse(fasta, "fasta")
    )

    assert len(records) == 29
    assert [r.id for r in records] == taxa

    data = {
        r.id: str(r.seq).upper()
        for r in records
    }

    assert len(data) == 29

    length = expected["sites"]

    assert all(
        len(seq) == length
        for seq in data.values()
    )

    print("Taxon count: PASS")
    print("Sequence lengths: PASS")

    # ----------------------------------------------
    # Compare PHYLIP against FASTA
    # ----------------------------------------------

    with phylip.open() as handle:

        assert handle.readline().split() == [
            "29", str(length)
        ]

        for taxon in taxa:

            name, sequence = (
                handle.readline().split()
            )

            assert name == taxon
            assert sequence == data[taxon]

        assert not handle.read().strip()

    print("FASTA-PHYLIP equivalence: PASS")

    # ----------------------------------------------
    # Validate partition coordinates
    # ----------------------------------------------

    rows = read_tsv(coordinate_file)

    assert len(rows) == expected["ogs"]

    included = (
        folder / "Included_Orthogroups.txt"
    ).read_text().splitlines()

    assert len(included) == len(set(included))

    assert [
        r["Orthogroup"] for r in rows
    ] == included

    previous = 0
    expected_lines = []

    for row in rows:

        og = row["Orthogroup"]
        start = int(row["Start"])
        end = int(row["End"])
        size = int(row["Length"])

        assert start == previous + 1
        assert end - start + 1 == size
        assert size > 0

        expected_lines.append(
            f"LG+G4, {og} = {start}-{end}"
        )

        previous = end

    assert previous == length

    actual_lines = [
        line.strip()
        for line in partition_file.read_text().splitlines()
        if line.strip()
    ]

    assert actual_lines == expected_lines

    print("Partition count:", len(rows))
    print("Partition coverage: 100%")
    print("Partition overlaps: 0")
    print("Partition gaps: 0")
    print("Partition validation: PASS")

    # ----------------------------------------------
    # Inspect character alphabet
    # ----------------------------------------------

    alphabet = Counter()

    for seq in data.values():
        alphabet.update(seq)

    standard = sum(
        alphabet.get(a, 0)
        for a in AA
    )

    gaps = alphabet.get("-", 0)

    other = sum(
        n for a, n in alphabet.items()
        if a not in AA and a != "-"
    )

    assert gaps == expected["gaps"]
    assert other == expected["other"]

    assert standard + gaps + other == 29 * length

    for char, count in sorted(alphabet.items()):

        category = (
            "STANDARD_AA" if char in AA
            else "GAP" if char == "-"
            else "NONSTANDARD"
        )

        characters.append([
            dataset, char, count, category
        ])

    print("Nonstandard characters:", other)

    print(
        "Nonstandard alphabet:",
        {
            a: n for a, n in alphabet.items()
            if a not in AA and a != "-"
        }
    )

    # ----------------------------------------------
    # Detect identical concatenated sequences
    # ----------------------------------------------

    identical = 0

    for i, first in enumerate(taxa):

        for second in taxa[i+1:]:

            if data[first] == data[second]:

                identical_pairs.append([
                    dataset, first, second
                ])

                identical += 1

    print("Identical taxon pairs:", identical)

    results.append([
        dataset,
        29,
        len(rows),
        length,
        gaps,
        other,
        identical,
        "PASS"
    ])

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
    "CHUNK16C_Input_Validation.tsv",
    [
        "Dataset",
        "Taxa",
        "Partitions",
        "Alignment_Length",
        "Gap_Characters",
        "Nonstandard_Characters",
        "Identical_Taxon_Pairs",
        "Status"
    ],
    results
)

write_table(
    "CHUNK16C_Character_Audit.tsv",
    [
        "Dataset",
        "Character",
        "Count",
        "Category"
    ],
    characters
)

write_table(
    "CHUNK16C_Identical_Taxa.tsv",
    [
        "Dataset",
        "Taxon_1",
        "Taxon_2"
    ],
    identical_pairs
)

summary = (
    "BIPOLARIS 29 - CHUNK 16C COMPLETE\n"
    "Datasets validated: 2\n"
    "Taxa per dataset: 29\n"
    "Full partitions: 4997\n"
    "QC partitions: 4763\n"
    "FASTA checksum validation: PASS\n"
    "FASTA-PHYLIP equivalence: PASS\n"
    "Partition coordinate validation: PASS\n"
    "Character audit: COMPLETE\n"
    "Identical taxon audit: COMPLETE\n"
    "Structural validation: PASS\n"
    "RAxML-NG compatibility: PENDING\n"
    f"Completed: {datetime.now()}\n"
    "Original supermatrices unchanged.\n"
)

(STATS / "CHUNK16C_Validation_Summary.txt").write_text(
    summary
)

DONE.write_text(summary)

print()
print(summary)

