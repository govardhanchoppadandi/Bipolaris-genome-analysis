#!/usr/bin/env python3

import os
import re
import math
import hashlib

from pathlib import Path
from collections import Counter
from datetime import datetime
from Bio import Phylo

WORK = Path(os.environ["WORK"])

STATS = WORK / "08_statistics"
CHECK = WORK / "10_checkpoints"

PREFIX = (
    WORK / "06_raxml/02_ML_Full/"
    "Bipolaris29_ML_Run01"
)

TREE = Path(str(PREFIX) + ".raxml.bestTree")
MODEL = Path(str(PREFIX) + ".raxml.bestModel")
LOG = Path(str(PREFIX) + ".raxml.log")

DONE = CHECK / "CHUNK17C_COMPLETE.txt"

DONE.unlink(missing_ok=True)

assert (CHECK / "CHUNK17B_COMPLETE.txt").is_file()

assert TREE.is_file()
assert MODEL.is_file()
assert LOG.is_file()

expected = [
    x.strip()
    for x in (
        STATS / "Verified_Taxa_Order.txt"
    ).read_text().splitlines()
    if x.strip()
]

assert len(expected) == len(set(expected)) == 29

tree = Phylo.read(TREE, "newick")

tips = tree.get_terminals()

names = [tip.name for tip in tips]

missing = sorted(set(expected) - set(names))

unexpected = sorted(set(names) - set(expected))

duplicates = sorted(
    name for name, count in Counter(names).items()
    if count > 1
)

branches = [
    clade.branch_length
    for clade in tree.find_clades()
    if clade is not tree.root
]

missing_lengths = sum(
    b is None for b in branches
)

invalid_lengths = sum(
    b is not None
    and (not math.isfinite(b) or b < 0)
    for b in branches
)

zero_lengths = sum(
    b == 0 for b in branches
)

near_zero_lengths = sum(
    b is not None and 0 <= b <= 1e-6
    for b in branches
)

total_length = sum(
    b for b in branches
    if b is not None and math.isfinite(b)
)

log_text = LOG.read_text()

ll_match = re.search(
    r"Final LogLikelihood:\s*([-+0-9.eE]+)",
    log_text
)

time_match = re.search(
    r"Elapsed time:\s*([0-9.]+)\s*seconds",
    log_text
)

alpha_match = re.search(
    r"alpha:\s*([0-9.eE+-]+)",
    log_text
)

assert ll_match, "Final likelihood not found"
assert time_match, "Elapsed time not found"

likelihood = float(ll_match.group(1))
runtime = float(time_match.group(1))

alpha = (
    float(alpha_match.group(1))
    if alpha_match else None
)

tree_hash = hashlib.sha256(
    TREE.read_bytes()
).hexdigest()

expected_hash = (
    "d203847fc0e768c0defad11afbc7159a4"
    "ddae88eec7c4720c18a489ce2111f98"
)

checksum_ok = tree_hash == expected_hash

pair = [
    "Bipsor_ND90Pr",
    "Bipsor_ND90Pr.ref"
]

pair_present = all(x in names for x in pair)

pair_distance = (
    tree.distance(*pair)
    if pair_present and not missing_lengths
    else None
)

success = (
    len(names) == 29
    and len(set(names)) == 29
    and not missing
    and not unexpected
    and not duplicates
    and missing_lengths == 0
    and invalid_lengths == 0
    and checksum_ok
    and pair_present
    and math.isfinite(likelihood)
)

summary = "\n".join([
    "=" * 65,
    "BIPOLARIS 29 - FIRST ML TREE VALIDATION",
    "=" * 65,
    f"Expected taxa: {len(expected)}",
    f"Observed taxa: {len(names)}",
    f"Unique taxa: {len(set(names))}",
    f"Missing taxa: {missing}",
    f"Unexpected taxa: {unexpected}",
    f"Duplicate labels: {duplicates}",
    f"Identical taxon pair present: {pair_present}",
    f"ND90Pr pair tree distance: {pair_distance}",
    f"Branches: {len(branches)}",
    f"Missing branch lengths: {missing_lengths}",
    f"Invalid branch lengths: {invalid_lengths}",
    f"Zero-length branches: {zero_lengths}",
    f"Near-zero branches: {near_zero_lengths}",
    f"Total tree length: {total_length:.10f}",
    f"Final log-likelihood: {likelihood:.6f}",
    f"Gamma alpha: {alpha}",
    f"Runtime seconds: {runtime:.3f}",
    f"Runtime minutes: {runtime/60:.3f}",
    f"Tree SHA256: {tree_hash}",
    f"Checksum validation: {'PASS' if checksum_ok else 'FAIL'}",
    f"Final validation: {'PASS' if success else 'FAIL'}",
    f"Completed: {datetime.now()}",
    "=" * 65
]) + "\n"

(STATS / "CHUNK17C_ML_Tree_Validation.txt").write_text(
    summary
)

print(summary)

with (
    STATS / "CHUNK17C_ML_Tree_Taxa.tsv"
).open("w") as handle:

    handle.write(
        "Taxon\tTerminal_Branch_Length\n"
    )

    for tip in sorted(tips, key=lambda x: x.name):
        handle.write(
            f"{tip.name}\t{tip.branch_length}\n"
        )

if not success:
    raise SystemExit(
        "Tree validation failed. Inspect report."
    )

DONE.write_text(summary)

print("CHUNK 17C SUCCESSFULLY COMPLETED.")

