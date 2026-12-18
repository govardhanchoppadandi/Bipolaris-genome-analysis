from pathlib import Path
from Bio import Phylo, SeqIO
from collections import Counter
from datetime import datetime
import hashlib
import math

WORK = Path(
    "/mnt/d/Bipolaris_genomes/ORTHOFINDER/"
    "Bipolaris29_PHYLOGENOMICS"
)

RAX = WORK / "06_raxml"

INPUT = RAX / "07_Model_Comparison/00_input"

OUT = RAX / "09_Adaptive_ML_WAG"

PREFIX = OUT / "Bipolaris28_Adaptive_ML_Run01"

MSA = INPUT / "Bipolaris28_Model_Test.fa"

OLD_TREE = INPUT / "Bipolaris28_Model_Test.nwk"

NEW_TREE = Path(str(PREFIX) + ".raxml.bestTree")

MODEL = Path(str(PREFIX) + ".raxml.bestModel")

STATS = WORK / "08_statistics"

CHECK = WORK / "10_checkpoints"

STATS.mkdir(exist_ok=True)
CHECK.mkdir(exist_ok=True)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


require(
    sha256(NEW_TREE) ==
    "2a74bd4cf0e3deab3138e931fa416c133d918451282e4c96cfc515be39de4f63",
    "Adaptive tree checksum mismatch"
)

require(
    sha256(MODEL) ==
    "159765322e73bde8389f465957d6553ed80e7364d7ef1fe3df9b0fed360cdf99",
    "Optimized model checksum mismatch"
)

records = list(SeqIO.parse(MSA, "fasta"))

expected = [r.id for r in records]

require(len(expected) == 28, "Incorrect MSA taxon count")

require(
    len(set(expected)) == 28,
    "Duplicate MSA taxon names"
)

require(
    all(len(r.seq) == 2449500 for r in records),
    "Incorrect alignment length"
)

old = Phylo.read(OLD_TREE, "newick")

new = Phylo.read(NEW_TREE, "newick")

observed = [x.name for x in new.get_terminals()]

old_taxa = [x.name for x in old.get_terminals()]

require(
    Counter(observed) == Counter(expected),
    "Adaptive tree taxon mismatch"
)

require(
    Counter(old_taxa) == Counter(expected),
    "Preliminary tree taxon mismatch"
)

branches = [
    c.branch_length
    for c in new.find_clades()
    if c is not new.root
]

require(
    all(
        x is not None
        and math.isfinite(x)
        and x >= 0
        for x in branches
    ),
    "Invalid branch length detected"
)

taxa = frozenset(expected)


def splits(tree):
    result = set()

    for clade in tree.get_nonterminals():

        side = frozenset(
            x.name for x in clade.get_terminals()
        )

        other = taxa - side

        if min(len(side), len(other)) < 2:
            continue

        a = tuple(sorted(side))
        b = tuple(sorted(other))

        canonical = min(
            (a, b),
            key=lambda x: (len(x), x)
        )

        result.add(canonical)

    return result


s1 = splits(old)
s2 = splits(new)

rf = len(s1.symmetric_difference(s2))

denominator = len(s1) + len(s2)

nrf = rf / denominator if denominator else 0

require(
    len(s2) == len(expected) - 3,
    "Adaptive tree is not fully bifurcating"
)

lines = [
    "BIPOLARIS ADAPTIVE ML TREE VALIDATION",
    "=" * 55,
    f"Expected taxa: {len(expected)}",
    f"Observed taxa: {len(observed)}",
    f"Unique taxa: {len(set(observed))}",
    "Missing taxa: 0",
    "Unexpected taxa: 0",
    "Duplicate taxon labels: 0",
    "Alignment sites: 2449500",
    f"Branch lengths: {len(branches)}",
    f"Zero-length branches: {sum(x == 0 for x in branches)}",
    f"Near-zero branches (<=1e-6): "
    f"{sum(x <= 1e-6 for x in branches)}",
    f"Total tree length: {sum(branches):.10f}",
    f"Preliminary topology splits: {len(s1)}",
    f"Adaptive topology splits: {len(s2)}",
    f"Shared splits: {len(s1 & s2)}",
    f"Robinson-Foulds distance: {rf}",
    f"Normalized RF distance: {nrf:.8f}",
    f"Identical unrooted topology: {rf == 0}",
    "",
    "Optimized model:",
    MODEL.read_text().strip(),
    "",
    f"Tree SHA256: {sha256(NEW_TREE)}",
    f"Model SHA256: {sha256(MODEL)}",
    "",
    "Independent tree validation: PASS",
    f"Completed: {datetime.now().isoformat()}",
]

report = "\n".join(lines) + "\n"

report_path = STATS / "CHUNK17F_Adaptive_ML_Validation.txt"

report_path.write_text(report)

taxa_path = STATS / "CHUNK17F_Validated_Tree_Taxa.tsv"

with taxa_path.open("w") as f:
    f.write("Taxon\tAlignment_Present\tTree_Present\n")

    for taxon in sorted(expected):
        f.write(f"{taxon}\tYES\tYES\n")

split_path = STATS / "CHUNK17F_Topology_Splits.tsv"

with split_path.open("w") as f:
    f.write("Status\tSplit_Taxa\n")

    for split in sorted(s1 & s2):
        f.write("SHARED\t" + ",".join(split) + "\n")

    for split in sorted(s1 - s2):
        f.write("PRELIMINARY_ONLY\t" + ",".join(split) + "\n")

    for split in sorted(s2 - s1):
        f.write("ADAPTIVE_ONLY\t" + ",".join(split) + "\n")

done = CHECK / "CHUNK17F_COMPLETE.txt"

tmp = done.with_suffix(".tmp")

tmp.write_text(report)

tmp.replace(done)

print(report)
