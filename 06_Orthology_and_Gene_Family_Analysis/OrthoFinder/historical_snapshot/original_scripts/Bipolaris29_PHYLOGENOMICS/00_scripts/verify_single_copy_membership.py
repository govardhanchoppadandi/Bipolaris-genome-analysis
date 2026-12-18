#!/usr/bin/env python3

import os
import csv
from pathlib import Path
from collections import Counter, defaultdict
from datetime import datetime
from Bio import SeqIO

RES = Path(os.environ["RES"])
WORK = Path(os.environ["WORK"])
INPUT = Path(os.environ["INPUT"])

STATS = WORK / "08_statistics"
CHECK = WORK / "10_checkpoints"

OGDIR = RES / "Orthogroups"
SCO = RES / "Single_Copy_Orthologue_Sequences"

DONE = CHECK / "CHUNK11D_COMPLETE.txt"
DONE.unlink(missing_ok=True)

print("=" * 65)
print("BIPOLARIS 29 - MEMBERSHIP VERIFICATION")
print("=" * 65)
print("Started:", datetime.now())

# ==========================================================
# 1. LOAD TAXA
# ==========================================================

taxa = []

for line in (
    RES / "WorkingDirectory/SpeciesIDs.txt"
).read_text().splitlines():

    if line.strip():
        idx, filename = line.split(":", 1)
        taxa.append(Path(filename.strip()).stem)

assert len(taxa) == 29
assert len(set(taxa)) == 29

print("Taxa:", len(taxa))

# ==========================================================
# 2. LOAD ORIGINAL SINGLE-COPY LIST
# ==========================================================

listed = set(
    line.strip()
    for line in (
        OGDIR / "Orthogroups_SingleCopyOrthologues.txt"
    ).read_text().splitlines()
    if line.strip()
)

print("Original listed OGs:", len(listed))

# ==========================================================
# 3. LOAD ORIGINAL PROTEOMES
# ==========================================================

proteomes = {}

# Index protein ID + sequence against genome identity.

sequence_index = defaultdict(set)

duplicate_ids = []

print("\n===== INDEXING ORIGINAL PROTEOMES =====")

for i, taxon in enumerate(taxa, 1):

    path = INPUT / f"{taxon}.faa"

    if not path.is_file():
        raise FileNotFoundError(path)

    proteins = {}

    for record in SeqIO.parse(path, "fasta"):

        gene = record.id
        seq = str(record.seq).upper()

        if gene in proteins:
            duplicate_ids.append((taxon, gene))

        proteins[gene] = seq

        sequence_index[(gene, seq)].add(taxon)

    proteomes[taxon] = proteins

    print(
        f"[{i}/29] {taxon}: "
        f"{len(proteins)} proteins",
        flush=True
    )

if duplicate_ids:
    raise ValueError(
        f"Duplicate IDs within proteomes: "
        f"{duplicate_ids[:10]}"
    )

print(
    "Total indexed proteins:",
    sum(len(p) for p in proteomes.values())
)

# ==========================================================
# 4. LOAD GENE COUNT TABLE
# ==========================================================

gene_counts = {}

with (
    OGDIR / "Orthogroups.GeneCount.tsv"
).open() as handle:

    reader = csv.DictReader(handle, delimiter="\t")

    assert set(taxa).issubset(reader.fieldnames)

    for row in reader:

        gene_counts[row["Orthogroup"]] = [
            int(row[taxon])
            for taxon in taxa
        ]

strict_single = {
    og for og, counts in gene_counts.items()
    if all(n == 1 for n in counts)
}

print("\nGene-count single-copy OGs:",
      len(strict_single))

# ==========================================================
# 5. VERIFY MEMBERSHIP TABLE
# ==========================================================

members = {}
disagreements = []
missing_proteins = []
membership_single = set()

with (
    OGDIR / "Orthogroups.tsv"
).open() as handle:

    reader = csv.DictReader(handle, delimiter="\t")

    assert set(taxa).issubset(reader.fieldnames)

    for row in reader:

        og = row["Orthogroup"]

        genes = {
            taxon: [
                gene.strip()
                for gene in row[taxon].split(",")
                if gene.strip()
            ]
            for taxon in taxa
        }

        counts = [
            len(genes[taxon])
            for taxon in taxa
        ]

        if counts != gene_counts.get(og):
            disagreements.append(og)

        if all(n == 1 for n in counts):
            membership_single.add(og)

        members[og] = genes

        for taxon in taxa:

            for gene in genes[taxon]:

                if gene not in proteomes[taxon]:

                    missing_proteins.append(
                        (og, taxon, gene)
                    )

verified = strict_single & membership_single

missing_ogs = {
    row[0] for row in missing_proteins
}

verified -= missing_ogs

print("\n===== MEMBERSHIP TABLE RESULTS =====")

print("Membership orthogroups:", len(members))
print("Membership single-copy OGs:",
      len(membership_single))
print("Gene-count disagreements:",
      len(disagreements))
print("Missing protein references:",
      len(missing_proteins))
print("Table-consistent single-copy OGs:",
      len(verified))

# ==========================================================
# 6. INDEX EXACT TABLE SEQUENCE SIGNATURES
# ==========================================================

signature_index = defaultdict(list)

for og in verified:

    signature = tuple(sorted(
        (
            members[og][taxon][0],
            proteomes[taxon][members[og][taxon][0]]
        )
        for taxon in taxa
    ))

    signature_index[signature].append(og)

# ==========================================================
# 7. AUDIT ORIGINAL SINGLE-COPY FASTAS
# ==========================================================

report = STATS / "SingleCopy_Membership_Audit.tsv"

status_counts = Counter()

fasta_files = sorted(SCO.glob("OG*.fa"))

remapped = []

with report.with_suffix(".tmp").open(
    "w", newline=""
) as handle:

    writer = csv.writer(handle, delimiter="\t")

    writer.writerow([
        "Original_OG",
        "Sequence_Count",
        "Unmatched_Proteins",
        "Ambiguous_Protein_Taxa",
        "Unique_Taxon_Assignments",
        "Matching_Table_OGs",
        "Status"
    ])

    for i, path in enumerate(fasta_files, 1):

        og = path.stem

        records = [
            (record.id, str(record.seq).upper())
            for record in SeqIO.parse(path, "fasta")
        ]

        signature = tuple(sorted(records))

        matching = sorted(
            signature_index.get(signature, [])
        )

        unmatched = 0
        ambiguous = 0
        assignments = []

        for gene, seq in records:

            possible_taxa = sequence_index.get(
                (gene, seq), set()
            )

            if not possible_taxa:
                unmatched += 1

            elif len(possible_taxa) > 1:
                ambiguous += 1

            else:
                assignments.append(
                    next(iter(possible_taxa))
                )

        if len(records) != 29:

            status = "INVALID_SEQUENCE_COUNT"

        elif unmatched:

            status = "PROTEIN_NOT_IN_INPUT"

        elif og in matching:

            status = "SAME_OG_EXACT_MATCH"

        elif len(matching) == 1:

            status = "DIFFERENT_OG_EXACT_MATCH"

            remapped.append(
                (og, matching[0])
            )

        elif len(matching) > 1:

            status = "AMBIGUOUS_OG_MATCH"

        else:

            status = "NO_EXACT_OG_MATCH"

        status_counts[status] += 1

        writer.writerow([
            og,
            len(records),
            unmatched,
            ambiguous,
            len(set(assignments)),
            ";".join(matching),
            status
        ])

        if i % 100 == 0 or i == len(fasta_files):

            handle.flush()

            print(
                f"[{i}/{len(fasta_files)}] "
                f"{dict(status_counts)}",
                flush=True
            )

report.with_suffix(".tmp").replace(report)

# ==========================================================
# 8. SAVE OUTPUT FILES
# ==========================================================

def save_list(filename, values):

    (STATS / filename).write_text(
        "".join(
            f"{value}\n"
            for value in sorted(values)
        )
    )

save_list(
    "Verified_Table_SingleCopy_OGs.txt",
    verified
)

save_list(
    "CHUNK11D_Listed_But_Not_Verified.txt",
    listed - verified
)

save_list(
    "CHUNK11D_Verified_But_Not_Listed.txt",
    verified - listed
)

save_list(
    "GeneCount_Membership_Disagreements.txt",
    disagreements
)

with (
    STATS / "SingleCopy_OG_Numbering_Map.tsv"
).open("w", newline="") as handle:

    writer = csv.writer(handle, delimiter="\t")

    writer.writerow([
        "Original_FASTA_OG",
        "Matching_Table_OG"
    ])

    writer.writerows(remapped)

with (
    STATS / "Missing_Proteome_References.tsv"
).open("w", newline="") as handle:

    writer = csv.writer(handle, delimiter="\t")

    writer.writerow([
        "Orthogroup",
        "Taxon",
        "Protein_ID"
    ])

    writer.writerows(missing_proteins)

# ==========================================================
# 9. SUMMARY AND CHECKPOINT
# ==========================================================

lines = [
    "=" * 65,
    "BIPOLARIS 29 - FINAL MEMBERSHIP SUMMARY",
    "=" * 65,
    f"Taxa: {len(taxa)}",
    f"Input proteins: {sum(len(p) for p in proteomes.values())}",
    f"Original listed OGs: {len(listed)}",
    f"Original FASTA files: {len(fasta_files)}",
    f"Gene-count orthogroups: {len(gene_counts)}",
    f"Membership orthogroups: {len(members)}",
    f"Gene-count single-copy OGs: {len(strict_single)}",
    f"Membership single-copy OGs: {len(membership_single)}",
    f"Gene-count disagreements: {len(disagreements)}",
    f"Missing protein references: {len(missing_proteins)}",
    f"Verified table single-copy OGs: {len(verified)}",
    f"Listed and verified: {len(listed & verified)}",
    f"Listed but not verified: {len(listed - verified)}",
    f"Verified but not listed: {len(verified - listed)}",
    "",
    "EXACT FASTA MEMBERSHIP RESULTS"
]

for status, count in sorted(status_counts.items()):

    lines.append(f"{status}: {count}")

lines.extend([
    "",
    f"Remapped OGs: {len(remapped)}",
    f"Unique remapping targets: {len(set(b for a,b in remapped))}",
    f"Completed: {datetime.now()}",
    "Original OrthoFinder files unchanged.",
    "=" * 65
])

summary = "\n".join(lines) + "\n"

(STATS / "SingleCopy_Membership_Summary.txt").write_text(
    summary
)

DONE.write_text(summary)

print()
print(summary)

