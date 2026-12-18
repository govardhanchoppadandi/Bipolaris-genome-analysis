import os
import csv
import math
from pathlib import Path
from Bio import Phylo

final = Path(os.environ["FINAL"])
qc = Path(os.environ["QC"])

ref = Phylo.read(
    final / "Bipolaris28_Best_ML.nwk",
    "newick"
)

taxa = {
    t.name for t in ref.get_terminals()
}

assert len(taxa) == 28


def key(clade):

    a = frozenset(
        t.name for t in clade.get_terminals()
    )

    b = frozenset(taxa - a)

    return min(
        (a, b),
        key=lambda x: (len(x), tuple(sorted(x)))
    )


def splits(tree):

    names = [
        t.name for t in tree.get_terminals()
    ]

    assert len(names) == 28
    assert set(names) == taxa

    return {
        key(c)
        for c in tree.get_nonterminals()
        if len(key(c)) >= 2
    }


reference = splits(ref)

assert len(reference) == 25


def read_support(path):

    tree = Phylo.read(path, "newick")

    assert splits(tree) == reference

    result = {}

    for c in tree.get_nonterminals():

        k = key(c)

        if len(k) < 2:
            continue

        v = c.confidence

        if v is None and c.name:
            v = float(c.name)

        if v is None:
            continue

        assert math.isfinite(v)

        if k in result:
            assert result[k] == v

        result[k] = float(v)

    assert set(result) == reference

    return result


with (
    final / "Branch_Support_Comparison.tsv"
).open() as f:

    rows = list(
        csv.DictReader(f, delimiter="\t")
    )

assert len(rows) == 25

expected_tbe = {}
expected_fbp = {}

for row in rows:

    k = frozenset(
        row["Bipartition"].split(",")
    )

    expected_tbe[k] = float(
        row["TBE_1000_Independent"]
    )

    expected_fbp[k] = float(
        row["FBP_1000"]
    )

assert set(expected_tbe) == reference


def normalize(raw, expected):

    errors = {
        scale: max(
            abs(raw[k] * scale - expected[k])
            for k in reference
        )
        for scale in (1, 100)
    }

    factor = min(errors, key=errors.get)

    values = {
        k: raw[k] * factor for k in reference
    }

    return values, factor, errors[factor]


booster_tbe, tbe_scale, tbe_error = normalize(
    read_support(
        qc / "Bipolaris28_Booster_TBE1000.nwk"
    ),
    expected_tbe
)

booster_fbp, fbp_scale, fbp_error = normalize(
    read_support(
        qc / "Bipolaris28_Booster_FBP1000.nwk"
    ),
    expected_fbp
)

print("===== BOOSTER CROSS-VALIDATION =====")

print("TBE scale:", tbe_scale)
print("Maximum TBE difference:", tbe_error)

print("FBP scale:", fbp_scale)
print("Maximum FBP difference:", fbp_error)

with (
    qc / "Booster_Branch_Validation.tsv"
).open("w") as f:

    w = csv.writer(f, delimiter="\t")

    w.writerow([
        "Branch",
        "Bipartition",
        "Independent_FBP",
        "Booster_FBP",
        "Independent_TBE",
        "Booster_TBE",
        "TBE_Difference"
    ])

    for row in rows:

        k = frozenset(
            row["Bipartition"].split(",")
        )

        w.writerow([
            row["Branch"],
            row["Bipartition"],
            expected_fbp[k],
            booster_fbp[k],
            expected_tbe[k],
            booster_tbe[k],
            abs(expected_tbe[k] - booster_tbe[k])
        ])


# ====================================================
# BOOTSTRAP BATCH STABILITY
# ====================================================

trees = [
    splits(t)
    for t in Phylo.parse(
        final / "Validated_1000_Bootstrap_Trees.nwk",
        "newick"
    )
]

assert len(trees) == 1000

print("===== BOOTSTRAP BATCH STABILITY =====")

stability = []

for row in rows:

    k = frozenset(
        row["Bipartition"].split(",")
    )

    batches = [
        sum(
            k in t
            for t in trees[i:i+50]
        ) * 2.0
        for i in range(0, 1000, 50)
    ]

    first500 = sum(
        k in t for t in trees[:500]
    ) / 5.0

    last500 = sum(
        k in t for t in trees[500:]
    ) / 5.0

    overall = sum(
        k in t for t in trees
    ) / 10.0

    assert abs(
        overall - expected_fbp[k]
    ) < 1e-7

    stability.append([
        row["Branch"],
        overall,
        first500,
        last500,
        abs(first500 - last500),
        min(batches),
        max(batches),
        *batches
    ])

with (
    qc / "Bootstrap_Batch_Stability.tsv"
).open("w") as f:

    w = csv.writer(f, delimiter="\t")

    w.writerow([
        "Branch",
        "FBP_1000",
        "First500",
        "Last500",
        "Half_difference",
        "Minimum_batch",
        "Maximum_batch"
    ] + [
        f"Batch_{i:02d}"
        for i in range(1, 21)
    ])

    w.writerows(stability)

for row in sorted(
    stability,
    key=lambda r: r[4],
    reverse=True
):

    print(
        row[0],
        "All:", row[1],
        "First500:", row[2],
        "Last500:", row[3],
        "Difference:", round(row[4], 3)
    )

tbe_pass = tbe_error <= 0.51
fbp_pass = fbp_error <= 0.51

summary = (
    f"Bootstrap trees: {len(trees)}\n"
    f"Reference branches: {len(reference)}\n"
    f"Booster TBE difference: {tbe_error}\n"
    f"Booster FBP difference: {fbp_error}\n"
    f"TBE cross-validation: {'PASS' if tbe_pass else 'FAIL'}\n"
    f"FBP cross-validation: {'PASS' if fbp_pass else 'FAIL'}\n"
    "Batch stability assessment: COMPLETED\n"
    "Original bootstrap convergence: NOT CONVERGED\n"
    "Original biological results unchanged.\n"
)

(qc / "Booster_Final_Validation.txt").write_text(
    summary
)

print(summary)

