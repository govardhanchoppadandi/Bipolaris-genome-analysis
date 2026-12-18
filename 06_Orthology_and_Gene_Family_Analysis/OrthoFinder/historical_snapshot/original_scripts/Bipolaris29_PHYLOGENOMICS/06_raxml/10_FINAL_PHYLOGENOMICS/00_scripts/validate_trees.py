import sys
import math
from Bio import Phylo, SeqIO

msa, treefile, expected = sys.argv[1:]
expected = int(expected)

records = list(SeqIO.parse(msa, "fasta"))
taxa = {r.id for r in records}

assert len(records) == len(taxa) == 28, "Invalid MSA taxa"

count = 0

for tree in Phylo.parse(treefile, "newick"):
    names = [t.name for t in tree.get_terminals()]

    assert len(names) == 28, "Incorrect tree taxon count"
    assert len(set(names)) == 28, "Duplicate taxon labels"
    assert set(names) == taxa, "Taxon mismatch"

    for clade in tree.find_clades():
        if clade.branch_length is not None:
            assert math.isfinite(clade.branch_length)
            assert clade.branch_length >= 0

    count += 1

assert count == expected, (
    f"Expected {expected} trees, found {count}"
)

print(f"PASS: {count} trees; 28 correct taxa per tree")
