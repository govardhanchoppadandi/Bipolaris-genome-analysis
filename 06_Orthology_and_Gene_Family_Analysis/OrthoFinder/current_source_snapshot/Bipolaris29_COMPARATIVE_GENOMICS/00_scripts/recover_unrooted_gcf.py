import sys
import csv
import re
from pathlib import Path
from Bio import Phylo

mode = sys.argv[1]

ref_file, gene_file, run, audit = map(
    Path, sys.argv[2:]
)

ref = Phylo.read(ref_file, "newick")

names = sorted(t.name for t in ref.get_terminals())

assert len(names) == len(set(names)) == 28

taxa = set(names)

bits = {
    name: 1 << i
    for i, name in enumerate(names)
}

full = (1 << len(names)) - 1


def check_taxa(tree):

    labels = [
        t.name for t in tree.get_terminals()
    ]

    assert len(labels) == len(set(labels)) == 28

    assert set(labels) == taxa


def split_key(labels):

    mask = 0

    for name in labels:
        mask |= bits[name]

    if not 2 <= mask.bit_count() <= 26:
        return None

    return min(mask, full ^ mask)


def splits(tree):

    return {
        key
        for c in tree.get_nonterminals()
        if (
            key := split_key(
                t.name for t in c.get_terminals()
            )
        ) is not None
    }


def emit(clade):

    if clade.is_terminal():

        assert re.fullmatch(
            r"[A-Za-z0-9_.-]+",
            clade.name
        )

        return clade.name

    return (
        "("
        + ",".join(emit(c) for c in clade.clades)
        + ")"
    )


reference = splits(ref)

assert len(reference) == 25


if mode == "normalize":

    total = 0
    corrected = 0

    dest = run / "Unrooted_4872_Gene_Trees.nwk"

    with dest.open("w") as handle:

        for tree in Phylo.parse(gene_file, "newick"):

            total += 1

            check_taxa(tree)

            before = splits(tree)

            # Suppress only the artificial degree-two root.
            # Do not resolve any biological polytomy.

            if len(tree.root.clades) == 2:

                a, b = tree.root.clades

                chosen, other = (
                    (a, b)
                    if not a.is_terminal()
                    else (b, a)
                )

                assert not chosen.is_terminal()

                chosen.clades.append(other)

                tree.root = chosen

                corrected += 1

            tree.rooted = False

            assert len(tree.root.clades) >= 3

            check_taxa(tree)

            assert splits(tree) == before, (
                f"Topology changed in tree {total}"
            )

            # Topology-only copy for gCF.
            # Original branch lengths remain in the source.

            handle.write(emit(tree.root) + ";\n")

    assert total == 4872

    # Independent verification after writing the Newick file.

    from itertools import zip_longest

    checked = 0

    for old, new in zip_longest(
        Phylo.parse(gene_file, "newick"),
        Phylo.parse(dest, "newick")
    ):

        assert old is not None
        assert new is not None

        check_taxa(new)

        assert len(new.root.clades) >= 3

        assert splits(old) == splits(new)

        checked += 1

    assert checked == 4872

    print(f"Total gene trees: {total}")
    print(f"Root representations corrected: {corrected}")
    print(f"Verified output gene trees: {checked}")
    print("Taxon equivalence: PASS")
    print("Unrooted bipartition equivalence: PASS")
    print("Artificially resolved polytomies: 0")
    print("Original gene-tree file unchanged.")


elif mode == "verify":

    branch_file = run / "Bipolaris_gCF.cf.branch"

    stat_file = run / "Bipolaris_gCF.cf.stat"

    branch_tree = Phylo.read(branch_file, "newick")

    check_taxa(branch_tree)

    assert splits(branch_tree) == reference

    branch_ids = {}

    for c in branch_tree.get_nonterminals():

        key = split_key(
            t.name for t in c.get_terminals()
        )

        if key is None:
            continue

        label = (
            c.name
            if c.name is not None
            else c.confidence
        )

        assert label is not None

        assert key not in branch_ids

        branch_ids[key] = int(float(label))

    assert len(branch_ids) == 25

    with stat_file.open() as f:

        records = csv.DictReader(
            (
                line for line in f
                if line.strip()
                and not line.startswith("#")
            ),
            delimiter="\t"
        )

        iq = {
            int(float(r["ID"])): r
            for r in records
        }

    independent = {}

    with (
        audit / "Observed_Split_Concordance.tsv"
    ).open() as f:

        for row in csv.DictReader(f, delimiter="\t"):

            key = split_key(
                row["Reference_Split"].split(",")
            )

            independent[key] = row

    assert set(independent) == reference

    dest = run / "IQTree_gCF_Cross_Validation.tsv"

    passed = 0

    with dest.open("w", newline="") as f:

        w = csv.writer(f, delimiter="\t")

        w.writerow([
            "Branch_ID",
            "IQTree_gCF",
            "IQTree_Concordant",
            "Independent_Concordant",
            "Decisive_Trees",
            "Independent_Unresolved",
            "Status"
        ])

        for key, branch_id in sorted(branch_ids.items()):

            r = iq[branch_id]

            old = independent[key]

            observed_count = int(float(r["gCF_N"]))

            expected_count = int(old["Concordant"])

            decisive = int(float(r["gN"]))

            observed_percent = float(r["gCF"])

            expected_percent = (
                100 * expected_count / 4872
            )

            ok = (
                observed_count == expected_count
                and decisive == 4872
                and abs(
                    observed_percent - expected_percent
                ) <= 0.011
            )

            w.writerow([
                branch_id,
                observed_percent,
                observed_count,
                expected_count,
                decisive,
                old["Unresolved"],
                "PASS" if ok else "REVIEW"
            ])

            passed += int(ok)

    print(f"Reference branches: {len(reference)}")
    print(f"Concordance cross-validation: {passed}/25")

    assert passed == 25, (
        "Review discordant cross-validation results."
    )

    print("FINAL gCF CROSS-VALIDATION: PASS")

else:

    raise ValueError("Unknown operation")

