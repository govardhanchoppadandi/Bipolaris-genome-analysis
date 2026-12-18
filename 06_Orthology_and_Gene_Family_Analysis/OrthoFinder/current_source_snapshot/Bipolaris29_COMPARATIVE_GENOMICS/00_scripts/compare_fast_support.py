import os
import csv
import math
from pathlib import Path
from Bio import Phylo

fast = Path(os.environ["FAST"])
final = fast / "04_final"
out = fast / "06_support_comparison"

files = {
    "ML": final / "Bipolaris28_Best_ML.nwk",
    "FBP163": final / "Bipolaris_FBP163.raxml.support",
    "TBE163": fast / "03_support/Bipolaris_TBE163.raxml.supportTBE",
    "SH": final / "Bipolaris_SH.raxml.supportSH",
    "EBG": final / "Bipolaris_EBG.raxml.supportEBG"
}

ref = Phylo.read(files["ML"], "newick")
taxa = frozenset(t.name for t in ref.get_terminals())

assert len(taxa) == 28

def splits(tree, support=False):
    names = [t.name for t in tree.get_terminals()]
    assert len(names) == len(set(names)) == 28
    assert frozenset(names) == taxa

    result = {}

    for clade in tree.get_nonterminals():
        a = frozenset(t.name for t in clade.get_terminals())
        b = taxa - a

        if min(len(a), len(b)) < 2:
            continue

        key = min(
            tuple(sorted(a)),
            tuple(sorted(b)),
            key=lambda x: (len(x), x)
        )

        value = None

        if support:
            value = clade.confidence

            if value is None:
                value = float(clade.name)

            value = float(value)

            assert math.isfinite(value)
            assert 0 <= value <= 100

        if key in result and support:
            assert result[key] == value, (
                "Conflicting duplicate split", key
            )

        result[key] = value

    return result

reference = splits(ref)
assert len(reference) == 25

metrics = {}

for metric, path in files.items():

    if metric == "ML":
        continue

    assert path.is_file(), path

    tree = Phylo.read(path, "newick")
    values = splits(tree, support=True)

    assert set(values) == set(reference), (
        metric, "Topology mismatch"
    )

    metrics[metric] = values

    print(metric, "25 splits: PASS")

rows = []

for i, key in enumerate(sorted(reference), 1):

    row = {
        "Branch": f"B{i:02d}",
        "Split_size": len(key),
        "Taxa": ",".join(key)
    }

    for metric in metrics:
        row[metric] = metrics[metric][key]

    rows.append(row)

fields = [
    "Branch", "Split_size", "Taxa",
    "FBP163", "TBE163", "SH", "EBG"
]

with open(out / "Branch_Support_Comparison.tsv",
          "w", newline="") as f:

    writer = csv.DictWriter(
        f, fieldnames=fields, delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(rows)

print("\n===== SUPPORT SUMMARY =====")

for metric, values in metrics.items():

    v = list(values.values())

    print(
        metric,
        "Minimum:", round(min(v), 3),
        "Maximum:", round(max(v), 3),
        "Mean:", round(sum(v)/len(v), 3)
    )

    print("Raw support values:", sorted(v))

print("\n===== ALL BRANCHES =====")

for row in rows:
    print(
        row["Branch"],
        "FBP:", row["FBP163"],
        "TBE:", row["TBE163"],
        "SH:", row["SH"],
        "EBG:", row["EBG"],
        row["Taxa"],
        sep="\t"
    )

print("\nOutput:", out)
print("BRANCH SUPPORT COMPARISON: PASS")
