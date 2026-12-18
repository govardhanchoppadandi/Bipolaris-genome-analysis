import os
import csv
import math
import shutil
import hashlib
from pathlib import Path
from Bio import Phylo
from Bio.Phylo.Newick import Clade

out = Path(os.environ["OUT"])
phy = Path(os.environ["PHY"])
fast = Path(os.environ["FAST"])
ref = Path(os.environ["REF"])
gcf = Path(os.environ["GCF"])
run = Path(os.environ["RUN"])

tree = Phylo.read(ref, "newick")

names = sorted(t.name for t in tree.get_terminals())

assert len(names) == len(set(names)) == 28

taxa = set(names)

bits = {
    name: 1 << i
    for i, name in enumerate(names)
}

full = (1 << len(names)) - 1


def check_taxa(t):

    labels = [
        x.name for x in t.get_terminals()
    ]

    assert len(labels) == len(set(labels)) == 28

    assert set(labels) == taxa


def canonical(mask):

    return min(mask, full ^ mask)


def key(c):

    mask = 0

    for t in c.get_terminals():
        mask |= bits[t.name]

    if not 2 <= mask.bit_count() <= 26:
        return None

    return canonical(mask)


def get_splits(t, terminals=False):

    check_taxa(t)

    result = set()

    def visit(c):

        if c.is_terminal():
            mask = bits[c.name]

        else:
            mask = 0

            for child in c.clades:
                mask |= visit(child)

        if mask != full:

            size = mask.bit_count()

            if terminals or 2 <= size <= 26:
                result.add(canonical(mask))

        return mask

    assert visit(t.root) == full

    return result


reference = get_splits(tree)

assert len(reference) == 25


def sha256(path):

    h = hashlib.sha256()

    with path.open("rb") as f:

        for block in iter(
            lambda: f.read(1048576),
            b""
        ):
            h.update(block)

    return h.hexdigest()


print("===== INDEPENDENT BOOTSTRAP VALIDATION =====")

fbp_counts = dict.fromkeys(reference, 0)

transfer_sum = dict.fromkeys(reference, 0)

total = 0

combined = run / "Validated_1000_Bootstrap_Trees.nwk"

with combined.open("w") as merged, (
    run / "Bootstrap_Batch_Validation.tsv"
).open("w", newline="") as audit:

    writer = csv.writer(audit, delimiter="\t")

    writer.writerow([
        "Batch",
        "Trees",
        "SHA256",
        "Status"
    ])

    for i in range(1, 21):

        name = f"Bootstrap_{i:03d}"

        path = (
            phy / "01_bootstrap_batches"
            / f"{name}.raxml.bootstraps"
        )

        marker = (
            out / "11_checkpoints"
            / f"{name}_PASS.txt"
        )

        assert path.is_file(), path

        assert marker.is_file(), marker

        count = 0

        digest = sha256(path)

        for t in Phylo.parse(path, "newick"):

            observed = get_splits(
                t,
                terminals=True
            )

            assert len(observed) == 53, (
                name,
                "Unexpected bootstrap topology"
            )

            count += 1

            total += 1

            for r in reference:

                fbp_counts[r] += int(r in observed)

                distance = min(
                    min(
                        (r ^ s).bit_count(),
                        28 - (r ^ s).bit_count()
                    )
                    for s in observed
                )

                transfer_sum[r] += distance

        assert count == 50, (name, count)

        merged.write(
            path.read_text().strip() + "\n"
        )

        writer.writerow([
            name,
            count,
            digest,
            "PASS"
        ])

        print(f"{name}: 50 trees PASS")

assert total == 1000

print("Total independently validated bootstrap trees:", total)

expected_fbp = {
    r: 100 * fbp_counts[r] / total
    for r in reference
}

expected_tbe = {}

for r in reference:

    p = min(
        r.bit_count(),
        28 - r.bit_count()
    )

    expected_tbe[r] = 100 * (
        1 - transfer_sum[r] / (total * (p - 1))
    )


def read_support(path):

    t = Phylo.read(path, "newick")

    check_taxa(t)

    assert get_splits(t) == reference, path

    values = {}

    for c in t.get_nonterminals():

        k = key(c)

        if k is None:
            continue

        value = (
            c.confidence
            if c.confidence is not None
            else float(c.name)
        )

        assert math.isfinite(value)

        if k in values:
            assert values[k] == value

        values[k] = value

    assert set(values) == reference

    return values


sources = {
    "EBG": fast / (
        "07_final_results/"
        "Bipolaris_EBG.raxml.supportEBG"
    ),
    "SH_aLRT": fast / (
        "07_final_results/"
        "Bipolaris_SH.raxml.supportSH"
    )
}

for metric in ["FBP", "TBE"]:

    matches = list(
        (phy / "04_support").glob(
            f"Bipolaris_{metric}1000.raxml.support*"
        )
    )

    assert len(matches) == 1, (
        metric,
        "Expected exactly one 1000-bootstrap support tree",
        matches
    )

    sources[f"{metric}_1000"] = matches[0]

values = {
    method: read_support(path)
    for method, path in sources.items()
}

fbp_error = max(
    abs(
        values["FBP_1000"][r] - expected_fbp[r]
    )
    for r in reference
)

assert fbp_error <= 0.51, fbp_error

# Determine whether the original TBE values use
# the proportion scale or percentage scale.

raw_tbe = values["TBE_1000"]

errors = {
    scale: max(
        abs(raw_tbe[r] * scale - expected_tbe[r])
        for r in reference
    )
    for scale in (1, 100)
}

scale = min(errors, key=errors.get)

assert errors[scale] <= 0.51, errors

values["FBP_1000"] = expected_fbp

values["TBE_1000"] = expected_tbe

print("FBP independent verification: PASS")

print("TBE independent verification: PASS")

print("Original TBE scale multiplier:", scale)

print("Maximum FBP difference:", fbp_error)

print("Maximum TBE difference:", errors[scale])

print("===== INTEGRATE IQ-TREE gCF =====")

gcf_tree = Phylo.read(
    gcf / "Bipolaris_gCF.cf.tree",
    "newick"
)

assert get_splits(gcf_tree) == reference

branch_tree = Phylo.read(
    gcf / "Bipolaris_gCF.cf.branch",
    "newick"
)

assert get_splits(branch_tree) == reference

ids = {}

for c in branch_tree.get_nonterminals():

    k = key(c)

    if k is not None:

        label = (
            c.name
            if c.name is not None
            else c.confidence
        )

        ids[k] = int(float(label))

assert len(ids) == 25

with (
    gcf / "IQTree_gCF_Cross_Validation.tsv"
).open() as f:

    cross = {
        int(r["Branch_ID"]): r
        for r in csv.DictReader(
            f, delimiter="\t"
        )
    }

assert len(cross) == 25

assert all(
    r["Status"] == "PASS"
    and int(r["Decisive_Trees"]) == 4872
    for r in cross.values()
)

values["gCF"] = {
    k: float(cross[ids[k]]["IQTree_gCF"])
    for k in reference
}

for method, data in values.items():

    assert set(data) == reference

    assert all(
        math.isfinite(v)
        and 0 <= v <= 100
        for v in data.values()
    ), method


def side(k):

    a = tuple(
        n for n in names
        if k & bits[n]
    )

    b = tuple(
        n for n in names
        if not k & bits[n]
    )

    return min(
        (a, b),
        key=lambda x: (len(x), x)
    )


ordered = sorted(
    reference,
    key=lambda k: (len(side(k)), side(k))
)

with (
    run / "Branch_Support_Comparison.tsv"
).open("w", newline="") as f:

    w = csv.writer(f, delimiter="\t")

    w.writerow([
        "Branch",
        "Bipartition",
        *values.keys()
    ])

    for i, k in enumerate(ordered, 1):

        w.writerow([
            f"B{i:02d}",
            ",".join(side(k)),
            *[
                round(values[m][k], 6)
                for m in values
            ]
        ])

with (
    run / "Gene_Concordance_Interpretation.tsv"
).open("w", newline="") as f:

    w = csv.writer(f, delimiter="\t")

    w.writerow([
        "Branch",
        "Bipartition",
        "Concordant",
        "Conflicting",
        "Unresolved",
        "Total",
        "gCF_Percent"
    ])

    for i, k in enumerate(ordered, 1):

        row = cross[ids[k]]

        c = int(row["Independent_Concordant"])

        u = int(row["Independent_Unresolved"])

        conflict = 4872 - c - u

        assert conflict >= 0

        w.writerow([
            f"B{i:02d}",
            ",".join(side(k)),
            c,
            conflict,
            u,
            4872,
            row["IQTree_gCF"]
        ])

for source in sources.values():
    shutil.copy2(source, run / source.name)

shutil.copy2(
    gcf / "Bipolaris_gCF.cf.tree",
    run / "Bipolaris_gCF_IQTree.cf.tree"
)

shutil.copy2(
    gcf / "Bipolaris_gCF.cf.stat",
    run / "Bipolaris_gCF_IQTree.cf.stat"
)

shutil.copy2(
    ref,
    run / "Bipolaris28_Best_ML.nwk"
)

# Display-only representation containing both
# original identical concatenated labels.

target = next(
    t for t in tree.get_terminals()
    if t.name == "Bipsor_ND90Pr"
)

target.name = None

target.clades = [
    Clade(
        name="Bipsor_ND90Pr",
        branch_length=0.0
    ),
    Clade(
        name="Bipsor_ND90Pr.ref",
        branch_length=0.0
    )
]

display = (
    run / "Bipolaris29_Duplicate_Display_Only.nwk"
)

Phylo.write(
    tree,
    display,
    "newick",
    format_branch_length="%1.10f"
)

check = Phylo.read(display, "newick")

assert len(check.get_terminals()) == 29

assert set(
    t.name for t in check.get_terminals()
) == taxa | {"Bipsor_ND90Pr.ref"}

for method, data in values.items():

    print(
        method,
        "Minimum:", round(min(data.values()), 3),
        "Maximum:", round(max(data.values()), 3),
        "Mean:", round(
            sum(data.values()) / len(data),
            3
        )
    )

print("All support metrics reported on percentage scale.")

print("All 25 reference bipartitions validated.")

print("29-label display tree: PASS")

print("Biological rooting remains unresolved.")

print("FINAL SUPPORT COMPARISON: PASS")

