#!/usr/bin/env python3

import os
import hashlib

from pathlib import Path
from datetime import datetime
from Bio import SeqIO, Phylo
from Bio.Seq import Seq

WORK = Path(os.environ["WORK"])

RAX = WORK / "06_raxml"

OUT = RAX / "07_Model_Comparison/00_input"

OUT.mkdir(parents=True, exist_ok=True)

CHECK = WORK / "10_checkpoints"

SOURCE = (
    WORK / "04_concatenated_alignment/Full_Dataset/"
    "Bipolaris29_Full_Dataset.fa"
)

TREE = (
    RAX / "08_ML_Comparison/"
    "Bipolaris29_Best_LG_G4.nwk"
)

assert (CHECK / "CHUNK17D6_COMPLETE.txt").is_file()

def sha256(path):
    return hashlib.sha256(
        path.read_bytes()
    ).hexdigest()

assert sha256(SOURCE) == (
    "60566c70ff12c677f730817ad7d6f77c470"
    "c18db166c54b52d317c0e495c93cb"
), "Source alignment checksum mismatch"

assert sha256(TREE) == (
    "90e96f93bbc6b5f4715f3be7600ad7a8b"
    "b59153db0ef701549c1d8a57cc4dd06"
), "Best tree checksum mismatch"

records = list(SeqIO.parse(SOURCE, "fasta"))

assert len(records) == 29

assert len({r.id for r in records}) == 29

assert {len(r.seq) for r in records} == {2449502}

seqs = {
    r.id: str(r.seq).upper()
    for r in records
}

KEEP = "Bipsor_ND90Pr"
REMOVE = "Bipsor_ND90Pr.ref"

assert seqs[KEEP] == seqs[REMOVE]

records = [
    r for r in records
    if r.id != REMOVE
]

assert len(records) == 28

standard = set("ACDEFGHIKLMNPQRSTVWY")

# Identify columns with no observed standard amino acid.

observed = bytearray(2449502)

for r in records:

    seq = str(r.seq).upper()

    assert set(seq) <= standard | {"-", "X"}

    for i, aa in enumerate(seq):

        if aa in standard:
            observed[i] = 1

removed = [
    i for i, present in enumerate(observed)
    if not present
]

assert removed == [
    1282744,
    1599321
], f"Unexpected removed columns: {removed}"

# Remove the two columns using slicing.

for r in records:

    seq = str(r.seq).upper()

    parts = []

    start = 0

    for pos in removed:

        parts.append(seq[start:pos])

        start = pos + 1

    parts.append(seq[start:])

    r.seq = Seq("".join(parts))

    r.description = r.id

    assert len(r.seq) == 2449500

FASTA = OUT / "Bipolaris28_Model_Test.fa"

SeqIO.write(records, FASTA, "fasta")

# Prepare corresponding nonredundant tree.

tree = Phylo.read(TREE, "newick")

assert len(tree.get_terminals()) == 29

assert tree.distance(KEEP, REMOVE) == 0.0

tree.prune(REMOVE)

TREE_OUT = OUT / "Bipolaris28_Model_Test.nwk"

Phylo.write(
    tree,
    TREE_OUT,
    "newick",
    format_branch_length="%1.10f"
)

# Independent output validation.

check_records = list(
    SeqIO.parse(FASTA, "fasta")
)

check_tree = Phylo.read(
    TREE_OUT,
    "newick"
)

alignment_taxa = {
    r.id for r in check_records
}

tree_taxa = {
    t.name for t in check_tree.get_terminals()
}

assert len(check_records) == 28

assert len(check_tree.get_terminals()) == 28

assert alignment_taxa == tree_taxa

assert {
    len(r.seq) for r in check_records
} == {2449500}

assert REMOVE not in alignment_taxa

assert KEEP in alignment_taxa

# Save removed sites and input provenance.

with (
    OUT / "Removed_Undetermined_Sites.tsv"
).open("w") as handle:

    handle.write("Original_Position\tReason\n")

    for pos in removed:

        handle.write(
            f"{pos+1}\tFully_undetermined\n"
        )

summary = "\n".join([
    "=" * 65,
    "BIPOLARIS - MODEL COMPARISON INPUT PREPARATION",
    "=" * 65,
    "Original taxa: 29",
    "Model assessment taxa: 28",
    f"Retained identical representative: {KEEP}",
    f"Excluded duplicate: {REMOVE}",
    "Original alignment sites: 2449502",
    "Fully undetermined sites removed: 2",
    "Effective alignment sites: 2449500",
    "Alignment-tree taxon equivalence: PASS",
    "Source alignment checksum: PASS",
    "Source Run03 tree checksum: PASS",
    f"Prepared alignment: {FASTA}",
    f"Prepared tree: {TREE_OUT}",
    f"Alignment SHA256: {sha256(FASTA)}",
    f"Tree SHA256: {sha256(TREE_OUT)}",
    "Original files unchanged.",
    "Final validation: PASS",
    f"Completed: {datetime.now()}",
    "=" * 65
]) + "\n"

(
    WORK / "08_statistics/"
    "CHUNK17D7_Input_Preparation_Summary.txt"
).write_text(summary)

(
    CHECK / "CHUNK17D7_INPUT_COMPLETE.txt"
).write_text(summary)

print(summary)

