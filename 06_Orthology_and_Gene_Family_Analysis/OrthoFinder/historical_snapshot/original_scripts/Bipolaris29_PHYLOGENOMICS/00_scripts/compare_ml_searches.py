#!/usr/bin/env python3

import os
import re
import math
import csv
import shutil
import hashlib

from pathlib import Path
from collections import Counter
from datetime import datetime
from itertools import combinations

from Bio import Phylo

WORK = Path(os.environ["WORK"])

RAX = WORK / "06_raxml"
ML = RAX / "02_ML_Full"
STATS = WORK / "08_statistics"
CHECK = WORK / "10_checkpoints"

OUT = RAX / "08_ML_Comparison"

OUT.mkdir(parents=True, exist_ok=True)

DONE = CHECK / "CHUNK17D6_COMPLETE.txt"

DONE.unlink(missing_ok=True)

assert (CHECK / "CHUNK17C_COMPLETE.txt").is_file()
assert (CHECK / "CHUNK17D2_COMPLETE.txt").is_file()

expected = [
    x.strip()
    for x in (
        STATS / "Verified_Taxa_Order.txt"
    ).read_text().splitlines()
    if x.strip()
]

assert len(expected) == len(set(expected)) == 29

expected_set = frozenset(expected)

RUNS = ["01", "02", "03", "04", "05", "06"]

SEEDS = {
    "01": 12345,
    "02": 23456,
    "03": 34567,
    "04": 45678,
    "05": 56789,
    "06": 67890
}

STARTS = {
    "01": "Parsimony",
    "02": "Parsimony",
    "03": "Parsimony",
    "04": "Random",
    "05": "Random",
    "06": "Random"
}

def sha256(path):
    return hashlib.sha256(
        path.read_bytes()
    ).hexdigest()

def extract_number(pattern, text):
    match = re.search(pattern, text)

    if not match:
        raise ValueError(
            f"Missing log parameter: {pattern}"
        )

    value = float(match.group(1))

    if not math.isfinite(value):
        raise ValueError(
            f"Nonfinite parameter: {pattern}"
        )

    return value

def canonical_split(side, all_taxa):

    a = tuple(sorted(side))
    b = tuple(sorted(all_taxa - side))

    if len(a) < len(b):
        return a

    if len(b) < len(a):
        return b

    return min(a, b)

def get_unrooted_splits(tree, all_taxa):

    splits = set()

    for clade in tree.find_clades():

        side = frozenset(
            tip.name
            for tip in clade.get_terminals()
        )

        other = all_taxa - side

        if len(side) < 2 or len(other) < 2:
            continue

        splits.add(
            canonical_split(side, all_taxa)
        )

    return frozenset(splits)

def write_tsv(path, header, rows):

    with path.open("w", newline="") as handle:

        writer = csv.writer(
            handle,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writerow(header)
        writer.writerows(rows)

results = []
split_sets = {}
topology_groups = {}

print("=" * 70)
print("BIPOLARIS 29 - SIX ML SEARCH COMPARISON")
print("=" * 70)

for run in RUNS:

    label = f"Run{run}"

    prefix = ML / f"Bipolaris29_ML_Run{run}"

    tree_path = Path(
        str(prefix) + ".raxml.bestTree"
    )

    model_path = Path(
        str(prefix) + ".raxml.bestModel"
    )

    log_path = Path(
        str(prefix) + ".raxml.log"
    )

    for path in [tree_path, model_path, log_path]:

        assert path.is_file(), f"Missing: {path}"

        assert path.stat().st_size > 0, (
            f"Empty file: {path}"
        )

    if run == "01":

        marker = CHECK / "CHUNK17B_COMPLETE.txt"

    else:

        marker = (
            CHECK / "ML_searches"
            / f"Run{run}_COMPLETE.txt"
        )

    assert marker.is_file(), f"Missing: {marker}"

    marker_text = marker.read_text()

    tree_hash = sha256(tree_path)

    assert tree_hash in marker_text, (
        f"{label}: checksum mismatch"
    )

    tree = Phylo.read(tree_path, "newick")

    names = [
        tip.name
        for tip in tree.get_terminals()
    ]

    assert len(names) == 29, (
        f"{label}: incorrect tip count"
    )

    assert len(set(names)) == 29, (
        f"{label}: duplicate labels"
    )

    assert set(names) == expected_set, (
        f"{label}: taxon membership mismatch"
    )

    lengths = [
        clade.branch_length
        for clade in tree.find_clades()
        if clade is not tree.root
    ]

    assert all(
        x is not None
        and math.isfinite(x)
        and x >= 0
        for x in lengths
    ), f"{label}: invalid branch lengths"

    pair_distance = tree.distance(
        "Bipsor_ND90Pr",
        "Bipsor_ND90Pr.ref"
    )

    assert abs(pair_distance) <= 1e-6, (
        f"{label}: identical pair distance mismatch"
    )

    text = log_path.read_text()

    ll = extract_number(
        r"Final LogLikelihood:\s*([-+0-9.eE]+)",
        text
    )

    aic = extract_number(
        r"AIC score:\s*([-+0-9.eE]+)",
        text
    )

    aicc = extract_number(
        r"AICc score:\s*([-+0-9.eE]+)",
        text
    )

    bic = extract_number(
        r"BIC score:\s*([-+0-9.eE]+)",
        text
    )

    alpha = extract_number(
        r"alpha:\s*([-+0-9.eE]+)",
        text
    )

    runtime = extract_number(
        r"Elapsed time:\s*([0-9.]+)\s*seconds",
        text
    )

    parameters = int(
        extract_number(
            r"Free parameters \(model \+ branch lengths\):\s*(\d+)",
            text
        )
    )

    model = model_path.read_text().strip()

    assert model.startswith("LG+G4m"), (
        f"{label}: unexpected model"
    )

    assert (
        "2449500 / 128796" in text
    ), f"{label}: alignment size mismatch"

    splits = get_unrooted_splits(
        tree,
        expected_set
    )

    split_sets[label] = splits

    if splits not in topology_groups:

        topology_groups[splits] = (
            f"T{len(topology_groups)+1:02d}"
        )

    group = topology_groups[splits]

    row = {
        "run": label,
        "start": STARTS[run],
        "seed": SEEDS[run],
        "taxa": len(names),
        "ll": ll,
        "aic": aic,
        "aicc": aicc,
        "bic": bic,
        "alpha": alpha,
        "parameters": parameters,
        "runtime": runtime,
        "length": sum(lengths),
        "zero": sum(x == 0 for x in lengths),
        "splits": len(splits),
        "group": group,
        "tree": tree_path,
        "model": model_path,
        "log": log_path,
        "hash": tree_hash
    }

    results.append(row)

    print(
        f"{label} | "
        f"LL={ll:.6f} | "
        f"Taxa={len(names)} | "
        f"Topology={group} | "
        f"Time={runtime/60:.3f} min | PASS"
    )

ranked = sorted(
    results,
    key=lambda x: (-x["ll"], x["run"])
)

best = ranked[0]

comparison_rows = []

for rank, row in enumerate(ranked, 1):

    delta = best["ll"] - row["ll"]

    comparison_rows.append([
        rank,
        row["run"],
        row["start"],
        row["seed"],
        row["taxa"],
        f'{row["ll"]:.6f}',
        f"{delta:.6f}",
        f'{row["aic"]:.6f}',
        f'{row["aicc"]:.6f}',
        f'{row["bic"]:.6f}',
        f'{row["alpha"]:.8f}',
        row["parameters"],
        f'{row["runtime"]:.3f}',
        f'{row["runtime"]/60:.3f}',
        f'{row["length"]:.10f}',
        row["zero"],
        row["splits"],
        row["group"],
        row["hash"],
        "PASS"
    ])

write_tsv(
    STATS / "CHUNK17D6_ML_Search_Comparison.tsv",
    [
        "Rank",
        "Run",
        "Starting_Tree",
        "Seed",
        "Taxa",
        "LogLikelihood",
        "Delta_LogLikelihood",
        "AIC",
        "AICc",
        "BIC",
        "Gamma_Alpha",
        "Free_Parameters",
        "Runtime_Seconds",
        "Runtime_Minutes",
        "Total_Tree_Length",
        "Zero_Length_Branches",
        "Nontrivial_Splits",
        "Topology_Group",
        "Tree_SHA256",
        "Status"
    ],
    comparison_rows
)

labels = [r["run"] for r in results]

rf_matrix = []
nrf_matrix = []
pairwise_rows = []

for a in labels:

    rf_row = [a]
    nrf_row = [a]

    for b in labels:

        sa = split_sets[a]
        sb = split_sets[b]

        rf = len(sa.symmetric_difference(sb))

        denominator = len(sa) + len(sb)

        nrf = (
            rf / denominator
            if denominator else 0.0
        )

        rf_row.append(rf)
        nrf_row.append(f"{nrf:.6f}")

    rf_matrix.append(rf_row)
    nrf_matrix.append(nrf_row)

for a, b in combinations(labels, 2):

    sa = split_sets[a]
    sb = split_sets[b]

    rf = len(sa.symmetric_difference(sb))

    denominator = len(sa) + len(sb)

    nrf = (
        rf / denominator
        if denominator else 0.0
    )

    pairwise_rows.append([
        a,
        b,
        len(sa),
        len(sb),
        len(sa.intersection(sb)),
        rf,
        f"{nrf:.6f}",
        "IDENTICAL" if rf == 0 else "DIFFERENT"
    ])

write_tsv(
    STATS / "CHUNK17D6_RF_Distance_Matrix.tsv",
    ["Tree"] + labels,
    rf_matrix
)

write_tsv(
    STATS / "CHUNK17D6_Normalized_RF_Matrix.tsv",
    ["Tree"] + labels,
    nrf_matrix
)

write_tsv(
    STATS / "CHUNK17D6_Pairwise_RF.tsv",
    [
        "Tree_A",
        "Tree_B",
        "Splits_A",
        "Splits_B",
        "Shared_Splits",
        "RF_Distance",
        "Normalized_RF",
        "Topology_Comparison"
    ],
    pairwise_rows
)

group_counts = Counter(
    r["group"] for r in results
)

group_rows = []

for group, count in sorted(group_counts.items()):

    members = [
        r["run"]
        for r in results
        if r["group"] == group
    ]

    group_rows.append([
        group,
        count,
        ",".join(members)
    ])

write_tsv(
    STATS / "CHUNK17D6_Topology_Groups.tsv",
    ["Topology_Group", "Tree_Count", "Members"],
    group_rows
)

# Preserve the best LG+G4 candidate.
# Original search outputs remain unchanged.

shutil.copy2(
    best["tree"],
    OUT / "Bipolaris29_Best_LG_G4.nwk"
)

shutil.copy2(
    best["model"],
    OUT / "Bipolaris29_Best_LG_G4.model"
)

shutil.copy2(
    best["log"],
    OUT / "Bipolaris29_Best_LG_G4.log"
)

assert sha256(
    OUT / "Bipolaris29_Best_LG_G4.nwk"
) == best["hash"]

ll_range = (
    ranked[0]["ll"] - ranked[-1]["ll"]
)

max_rf = max(
    row[5] for row in pairwise_rows
)

mean_rf = sum(
    row[5] for row in pairwise_rows
) / len(pairwise_rows)

total_time = sum(
    r["runtime"] for r in results
)

summary = "\n".join([
    "=" * 70,
    "BIPOLARIS 29 - CHUNK 17D.6 FINAL SUMMARY",
    "=" * 70,
    f"Validated ML searches: {len(results)}",
    "Parsimony starting trees: 3",
    "Random starting trees: 3",
    "Taxa per final tree: 29",
    "Missing taxa: 0",
    "Invalid branch lengths: 0",
    "Tree checksum validation: PASS",
    f"Pairwise comparisons: {len(pairwise_rows)}",
    f"Distinct topologies: {len(topology_groups)}",
    f"Maximum RF distance: {max_rf}",
    f"Mean RF distance: {mean_rf:.6f}",
    f"Best ML search: {best['run']}",
    f"Best log-likelihood: {best['ll']:.6f}",
    f"Likelihood range: {ll_range:.6f}",
    f"Best gamma alpha: {best['alpha']:.8f}",
    f"Best AIC: {best['aic']:.6f}",
    f"Best BIC: {best['bic']:.6f}",
    f"Total runtime seconds: {total_time:.3f}",
    f"Total runtime hours: {total_time/3600:.4f}",
    f"Average runtime minutes: {total_time/360:.4f}",
    f"Best topology group: {best['group']}",
    f"Best tree SHA256: {best['hash']}",
    f"Best candidate tree: {OUT / 'Bipolaris29_Best_LG_G4.nwk'}",
    "Original ML search files unchanged.",
    "Alternative model assessment: PENDING",
    "Bootstrap support: PENDING",
    "Final validation: PASS",
    f"Completed: {datetime.now()}",
    "=" * 70
]) + "\n"

(
    STATS / "CHUNK17D6_Final_Summary.txt"
).write_text(summary)

DONE.write_text(summary)

print()
print(summary)

print("CHUNK 17D.6 SUCCESSFULLY COMPLETED.")

