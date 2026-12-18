#!/usr/bin/env python3

import os
import csv
import hashlib
from pathlib import Path
from collections import Counter
from datetime import datetime
from Bio import SeqIO

# ==========================================================
# BIPOLARIS 29 - CHUNK 12B
# Recover validated genome-specific single-copy proteins
# ==========================================================

RES = Path(os.environ["RES"])
WORK = Path(os.environ["WORK"])
INPUT = Path(os.environ["INPUT"])

STATS = WORK / "08_statistics"
CHECK = WORK / "10_checkpoints"
OUT = WORK / "01_single_copy_orthologues"

OUT.mkdir(parents=True, exist_ok=True)

DONE = CHECK / "CHUNK12B_COMPLETE.txt"
DONE.unlink(missing_ok=True)

assert (CHECK / "CHUNK11D_COMPLETE.txt").is_file()

print("=" * 65)
print("BIPOLARIS 29 - VERIFIED PROTEIN RECOVERY")
print("=" * 65)
print("Started:", datetime.now())

# ==========================================================
# 1. LOAD TAXA
# ==========================================================

species = {}

for line in (
    RES / "WorkingDirectory/SpeciesIDs.txt"
).read_text().splitlines():

    if line.strip():

        idx, filename = line.split(":", 1)

        species[int(idx)] = Path(
            filename.strip()
        ).stem

taxa = [
    species[idx]
    for idx in sorted(species)
]

assert len(taxa) == 29
assert len(set(taxa)) == 29

print("Taxa:", len(taxa))

(STATS / "Verified_Taxa_Order.txt").write_text(
    "".join(f"{taxon}\n" for taxon in taxa)
)

# ==========================================================
# 2. LOAD VERIFIED ORTHOGROUPS
# ==========================================================

verified = set(
    line.strip()
    for line in (
        STATS / "Verified_Table_SingleCopy_OGs.txt"
    ).read_text().splitlines()
    if line.strip()
)

assert len(verified) == 4997

print("Verified table orthogroups:", len(verified))

# ==========================================================
# 3. LOAD ORIGINAL-TO-TABLE NUMBERING MAP
# ==========================================================

table_to_original = {}

with (
    STATS / "SingleCopy_OG_Numbering_Map.tsv"
).open() as handle:

    reader = csv.DictReader(
        handle,
        delimiter="\t"
    )

    for row in reader:

        old = row["Original_FASTA_OG"]
        new = row["Matching_Table_OG"]

        if new in table_to_original:
            raise ValueError(
                f"Duplicate mapping target: {new}"
            )

        table_to_original[new] = old

assert set(table_to_original) == verified

assert len(set(table_to_original.values())) == 4997

print("Unique remapped OGs:",
      len(table_to_original))

# ==========================================================
# 4. LOAD ORIGINAL PROTEOMES
# ==========================================================

proteomes = {}

print("\n===== LOADING PROTEOMES =====")

for i, taxon in enumerate(taxa, 1):

    path = INPUT / f"{taxon}.faa"

    proteins = {}

    for record in SeqIO.parse(path, "fasta"):

        if record.id in proteins:

            raise ValueError(
                f"Duplicate protein ID: "
                f"{taxon}:{record.id}"
            )

        proteins[record.id] = str(
            record.seq
        ).upper()

    proteomes[taxon] = proteins

    print(
        f"[{i}/29] {taxon}: "
        f"{len(proteins)} proteins",
        flush=True
    )

total_input = sum(
    len(proteins)
    for proteins in proteomes.values()
)

assert total_input == 308532

# ==========================================================
# 5. LOAD VERIFIED MEMBERSHIP
# ==========================================================

members = {}

with (
    RES / "Orthogroups/Orthogroups.tsv"
).open() as handle:

    reader = csv.DictReader(
        handle,
        delimiter="\t"
    )

    for row in reader:

        og = row["Orthogroup"]

        if og not in verified:
            continue

        if og in members:
            raise ValueError(
                f"Duplicate orthogroup: {og}"
            )

        genes = {}

        for taxon in taxa:

            ids = [
                gene.strip()
                for gene in row[taxon].split(",")
                if gene.strip()
            ]

            assert len(ids) == 1, (
                og, taxon, ids
            )

            genes[taxon] = ids[0]

        members[og] = genes

assert set(members) == verified

print("\nVerified membership rows:",
      len(members))

# ==========================================================
# 6. FASTA VALIDATION FUNCTION
# ==========================================================

def validate_fasta(path, expected):

    if not path.is_file():
        return False

    records = list(
        SeqIO.parse(path, "fasta")
    )

    if len(records) != 29:
        return False

    observed = {
        record.id: str(record.seq).upper()
        for record in records
    }

    return (
        len(observed) == 29
        and observed == expected
    )

# ==========================================================
# 7. RECOVER AND VALIDATE FASTAS
# ==========================================================

created = 0
reused = 0
total_sequences = 0
total_residues = 0

used_proteins = set()

report = STATS / "Recovered_Protein_Mapping.tsv"
manifest = STATS / "Recovered_Orthogroup_Manifest.tsv"

report_tmp = report.with_suffix(".tmp")
manifest_tmp = manifest.with_suffix(".tmp")

print("\n===== RECOVERING SINGLE-COPY FASTAS =====")

with report_tmp.open("w", newline="") as rp, \
     manifest_tmp.open("w", newline="") as mf:

    writer = csv.writer(
        rp, delimiter="\t"
    )

    writer.writerow([
        "Table_Orthogroup",
        "Original_FASTA_Orthogroup",
        "Taxon",
        "Original_Protein_ID",
        "Protein_Length",
        "Sequence_SHA256"
    ])

    mw = csv.writer(
        mf, delimiter="\t"
    )

    mw.writerow([
        "Table_Orthogroup",
        "Original_FASTA_Orthogroup",
        "Sequence_Count",
        "Total_Residues",
        "FASTA_SHA256",
        "FASTA_Path"
    ])

    for i, og in enumerate(sorted(verified), 1):

        original_og = table_to_original[og]

        original_path = (
            RES
            / "Single_Copy_Orthologue_Sequences"
            / f"{original_og}.fa"
        )

        expected = {}
        expected_signature = []

        for taxon in taxa:

            gene = members[og][taxon]

            seq = proteomes[taxon][gene]

            if not seq or "-" in seq:

                raise ValueError(
                    f"Invalid protein: "
                    f"{og}:{taxon}:{gene}"
                )

            protein_key = (taxon, gene)

            if protein_key in used_proteins:

                raise ValueError(
                    f"Protein assigned to multiple "
                    f"recovered OGs: {protein_key}"
                )

            used_proteins.add(protein_key)

            expected[taxon] = seq

            expected_signature.append(
                (gene, seq)
            )

            writer.writerow([
                og,
                original_og,
                taxon,
                gene,
                len(seq),
                hashlib.sha256(
                    seq.encode()
                ).hexdigest()
            ])

        # Independently confirm original FASTA membership.

        original_records = [
            (
                record.id,
                str(record.seq).upper()
            )
            for record in SeqIO.parse(
                original_path, "fasta"
            )
        ]

        assert len(original_records) == 29

        if Counter(original_records) != Counter(
            expected_signature
        ):

            raise ValueError(
                f"Exact membership mismatch: "
                f"{original_og} -> {og}"
            )

        # Save using verified membership-table OG IDs.

        output = OUT / f"{og}.fa"

        if validate_fasta(output, expected):

            reused += 1

        else:

            temp = output.with_suffix(".fa.tmp")

            with temp.open("w") as handle:

                for taxon in taxa:

                    seq = expected[taxon]

                    handle.write(f">{taxon}\n")

                    for start in range(
                        0, len(seq), 80
                    ):

                        handle.write(
                            seq[start:start+80] + "\n"
                        )

            if not validate_fasta(temp, expected):

                raise ValueError(
                    f"Failed output validation: {og}"
                )

            temp.replace(output)

            created += 1

        residues = sum(
            len(seq)
            for seq in expected.values()
        )

        total_sequences += len(expected)
        total_residues += residues

        mw.writerow([
            og,
            original_og,
            len(expected),
            residues,
            hashlib.sha256(
                output.read_bytes()
            ).hexdigest(),
            str(output)
        ])

        if i % 100 == 0 or i == len(verified):

            rp.flush()
            mf.flush()

            print(
                f"[{i}/{len(verified)}] "
                f"Created={created} "
                f"Reused={reused}",
                flush=True
            )

report_tmp.replace(report)
manifest_tmp.replace(manifest)

# ==========================================================
# 8. FINAL VALIDATION
# ==========================================================

assert total_sequences == len(verified) * 29

assert len(used_proteins) == total_sequences

expected_files = {
    f"{og}.fa"
    for og in verified
}

actual_files = {
    path.name
    for path in OUT.glob("OG*.fa")
}

assert expected_files.issubset(actual_files)

unexpected_files = actual_files - expected_files

if unexpected_files:

    raise ValueError(
        f"Unexpected FASTA files in output directory: "
        f"{sorted(unexpected_files)[:10]}"
    )

# Save the authoritative recovered OG list.

(STATS / "Recovered_SingleCopy_OGs.txt").write_text(
    "".join(
        f"{og}\n"
        for og in sorted(verified)
    )
)

# ==========================================================
# 9. SUMMARY AND CHECKPOINT
# ==========================================================

lines = [
    "=" * 65,
    "BIPOLARIS 29 - PROTEIN RECOVERY SUMMARY",
    "=" * 65,
    f"Taxa: {len(taxa)}",
    f"Input proteins: {total_input}",
    f"Recovered orthogroups: {len(verified)}",
    f"Recovered FASTA files: {len(actual_files)}",
    f"Newly created FASTAs: {created}",
    f"Validated and reused FASTAs: {reused}",
    f"Sequences per orthogroup: 29",
    f"Total recovered proteins: {total_sequences}",
    f"Total amino acid residues: {total_residues}",
    f"Unique genome-protein pairs: {len(used_proteins)}",
    "Taxon occupancy: 100%",
    "Exact original membership: PASS",
    "Duplicate protein assignments: 0",
    "Missing orthogroups: 0",
    f"Output directory: {OUT}",
    f"Completed: {datetime.now()}",
    "Original OrthoFinder files unchanged.",
    "=" * 65
]

summary = "\n".join(lines) + "\n"

(STATS / "Recovered_SingleCopy_Summary.txt").write_text(
    summary
)

DONE.write_text(summary)

print()
print(summary)

