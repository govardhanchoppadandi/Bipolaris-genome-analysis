import sys
import math
from Bio import Phylo, SeqIO

msa, path, expected = sys.argv[1:]

taxa = {r.id for r in SeqIO.parse(msa, "fasta")}

assert len(taxa) == 28

n = 0

for tree in Phylo.parse(path, "newick"):

    names = [t.name for t in tree.get_terminals()]

    assert len(names) == len(set(names)) == 28
    assert set(names) == taxa

    for c in tree.find_clades():
        if c.branch_length is not None:
            assert math.isfinite(c.branch_length)
            assert c.branch_length >= 0

    n += 1

assert n == int(expected), (path, n, expected)

print(f"PASS: {n} trees in {path}")
