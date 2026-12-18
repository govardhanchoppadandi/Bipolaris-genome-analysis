import os
import re
import csv
import math
import shutil
import hashlib
from pathlib import Path
from Bio import Phylo, SeqIO

out = Path(os.environ["OUT"])
adapt = Path(os.environ["ADAPT"])
msa = Path(os.environ["MSA"])

records = list(SeqIO.parse(msa, "fasta"))
taxa = {r.id for r in records}

assert len(records) == len(taxa) == 28
assert {len(r.seq) for r in records} == {2449500}

def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def splits(tree):
    result = set()

    for clade in tree.find_clades():
        a = frozenset(t.name for t in clade.get_terminals())
        b = frozenset(taxa - a)

        if min(len(a), len(b)) < 2:
            continue

        if len(a) < len(b):
            key = a
        elif len(b) < len(a):
            key = b
        else:
            key = min(a, b, key=lambda x: tuple(sorted(x)))

        result.add(key)

    return result

rows = []
all_splits = {}
all_trees = []

for run in ("01", "02", "03", "04"):
    prefix = adapt / f"Bipolaris28_Adaptive_ML_Run{run}"

    treefile = Path(str(prefix) + ".raxml.bestTree")
    model = Path(str(prefix) + ".raxml.bestModel")
    logfile = Path(str(prefix) + ".raxml.log")

    for path in (treefile, model, logfile):
        assert path.is_file() and path.stat().st_size > 0, path

    text = logfile.read_text()

    ll = float(re.findall(
        r"Final LogLikelihood:\s*([-0-9.]+)", text
    )[-1])

    bic = float(re.findall(
        r"BIC score:\s*([0-9.]+)", text
    )[-1])

    runtime = float(re.findall(
        r"Elapsed time:\s*([0-9.]+)", text
    )[-1])

    assert math.isfinite(ll)
    assert "WAG+FC" in model.read_text()

    tree = Phylo.read(treefile, "newick")
    names = [t.name for t in tree.get_terminals()]

    assert len(names) == 28
    assert set(names) == taxa

    for c in tree.find_clades():
        if c.branch_length is not None:
            assert math.isfinite(c.branch_length)
            assert c.branch_length >= 0

    all_splits[run] = splits(tree)
    assert len(all_splits[run]) == 25

    all_trees.append(treefile.read_text().strip())

    rows.append({
        "Run": run,
        "LogLikelihood": ll,
        "BIC": bic,
        "Runtime_seconds": runtime,
        "Tree_SHA256": sha256(treefile),
        "Model_SHA256": sha256(model)
    })

rows.sort(key=lambda r: r["LogLikelihood"], reverse=True)

best = rows[0]["Run"]
bestll = rows[0]["LogLikelihood"]

for rank, row in enumerate(rows, 1):
    row["Rank"] = rank
    row["Delta_LogLikelihood"] = bestll - row["LogLikelihood"]

comparison = out / "01_ML_comparison"

with (comparison / "Adaptive_ML_Ranking.tsv").open("w") as f:
    writer = csv.DictWriter(
        f, fieldnames=list(rows[0]), delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(rows)

with (comparison / "RF_Distance_Matrix.tsv").open("w") as f:
    runs = sorted(all_splits)
    f.write("Run\t" + "\t".join(runs) + "\n")

    for a in runs:
        values = [
            str(len(all_splits[a] ^ all_splits[b]))
            for b in runs
        ]
        f.write(a + "\t" + "\t".join(values) + "\n")

(comparison / "All_Adaptive_ML_Trees.nwk").write_text(
    "\n".join(all_trees) + "\n"
)

prefix = adapt / f"Bipolaris28_Adaptive_ML_Run{best}"
ref = out / "02_reference_tree"

copies = {
    ".raxml.bestTree": "Best_ML.nwk",
    ".raxml.bestModel": "Best_ML.model",
    ".raxml.log": "Best_ML.log"
}

for suffix, name in copies.items():
    source = Path(str(prefix) + suffix)
    dest = ref / name

    if dest.exists():
        assert sha256(source) == sha256(dest), (
            f"Existing reference differs: {dest}"
        )
    else:
        shutil.copy2(source, dest)

summary = (
    f"Best adaptive run: {best}\n"
    f"Best log-likelihood: {bestll:.6f}\n"
    f"BIC: {rows[0]['BIC']:.6f}\n"
    "Validated searches: 4\n"
    "Taxa: 28\n"
    "Effective sites: 2449500\n"
    "Status: PASS\n"
)

(comparison / "ML_Selection_Summary.txt").write_text(summary)
print(summary)
