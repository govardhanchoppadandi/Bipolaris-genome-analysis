import sys
import csv
from pathlib import Path
from Bio import Phylo

ref_file, gene_file, output = map(Path, sys.argv[1:])

ref = Phylo.read(ref_file, "newick")

names = sorted(t.name for t in ref.get_terminals())

assert len(names) == len(set(names)) == 28

taxa = set(names)

bits = {name: 1 << i for i, name in enumerate(names)}

full = (1 << len(names)) - 1


def canonical(mask):

    return min(mask, full ^ mask)


def get_splits(tree):

    result = set()

    def visit(clade):

        if clade.is_terminal():
            return bits[clade.name]

        mask = 0

        for child in clade.clades:
            mask |= visit(child)

        if 2 <= mask.bit_count() <= len(names) - 2:
            result.add(canonical(mask))

        return mask

    assert visit(tree.root) == full

    return result


def incompatible(a, b):

    ac = full ^ a
    bc = full ^ b

    return bool(
        (a & b) and
        (a & bc) and
        (ac & b) and
        (ac & bc)
    )


reference = sorted(get_splits(ref))

assert len(reference) == 25

counts = {
    split: [0, 0, 0]
    for split in reference
}

total = 0
resolved = 0
unresolved = 0

qcfile = output / "Gene_Tree_Resolution_QC.tsv"

with qcfile.open("w", newline="") as handle:

    writer = csv.writer(handle, delimiter="\t")

    writer.writerow([
        "Tree_Index",
        "Taxa",
        "Internal_Splits",
        "Resolution_Status"
    ])

    for tree in Phylo.parse(gene_file, "newick"):

        total += 1

        labels = [
            t.name for t in tree.get_terminals()
        ]

        assert len(labels) == len(set(labels)), (
            f"Duplicate taxon in tree {total}"
        )

        assert set(labels) == taxa, (
            f"Taxon mismatch in tree {total}"
        )

        splits = get_splits(tree)

        if len(splits) == 25:

            resolved += 1
            status = "FULLY_RESOLVED"

        else:

            unresolved += 1
            status = "NOT_FULLY_RESOLVED"

        writer.writerow([
            total,
            len(labels),
            len(splits),
            status
        ])

        for r in reference:

            if r in splits:

                counts[r][0] += 1

            elif any(
                incompatible(r, s)
                for s in splits
            ):

                counts[r][1] += 1

            else:

                counts[r][2] += 1

        if total % 500 == 0:
            print(f"Gene trees audited: {total}")

assert total == 4872

with (
    output / "Observed_Split_Concordance.tsv"
).open("w", newline="") as handle:

    writer = csv.writer(handle, delimiter="\t")

    writer.writerow([
        "Branch_ID",
        "Reference_Split",
        "Total_Trees",
        "Concordant",
        "Conflicting",
        "Unresolved",
        "Observed_Concordance_Percent"
    ])

    for i, r in enumerate(reference, 1):

        concordant, conflicting, uncertain = counts[r]

        assert (
            concordant + conflicting + uncertain
            == total
        )

        side = ",".join(
            name for name in names
            if r & bits[name]
        )

        writer.writerow([
            f"B{i:02d}",
            side,
            total,
            concordant,
            conflicting,
            uncertain,
            round(100 * concordant / total, 6)
        ])

summary = (
    f"Reference taxa: {len(names)}\n"
    f"Reference internal splits: {len(reference)}\n"
    f"Total validated gene trees: {total}\n"
    f"Fully resolved gene trees: {resolved}\n"
    f"Not fully resolved gene trees: {unresolved}\n"
    "Artificial resolution: NONE\n"
    "All validated trees retained: YES\n"
    "Independent split-count audit: PASS\n"
)

(output / "Gene_Tree_Audit_Summary.txt").write_text(
    summary
)

print(summary)

