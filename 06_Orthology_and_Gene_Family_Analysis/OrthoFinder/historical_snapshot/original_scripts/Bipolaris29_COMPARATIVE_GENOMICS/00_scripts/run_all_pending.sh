#!/usr/bin/env bash

set -euo pipefail

source "$HOME/conda/etc/profile.d/conda.sh"
conda activate bipolaris_of313

unset LD_LIBRARY_PATH
unset PYTHONPATH

# =====================================================
# CONFIGURATION
# =====================================================

BASE="/mnt/d/Bipolaris_genomes/ORTHOFINDER"
WORK="$BASE/Bipolaris29_PHYLOGENOMICS"
PROJECT="$BASE/OrthoFinder_29genomes_chunked_2026"
RES="$PROJECT/OrthoFinder_Fresh_Run/Results_Dec02"
INPUT="$PROJECT/InputProteomes"

OUT="$BASE/Bipolaris29_COMPARATIVE_GENOMICS"

RAX="$WORK/06_raxml"
OLD="$RAX/10_FINAL_PHYLOGENOMICS"
FAST="$RAX/11_FAST_PHYLOGENOMICS"

MSA="$RAX/07_Model_Comparison/00_input/Bipolaris28_Model_Test.fa"
REF="$OLD/02_reference_tree/Best_ML.nwk"

MODEL="WAG+FC+I+R3"
THREADS=4
BOOT_TARGET=1000
BATCH_SIZE=50

# Set to 0 only if you deliberately want to defer bootstrapping.
RUN_BOOTSTRAP=1

# Reconstruct independent single-copy gene trees for gCF.
RUN_GCF=1

export BASE WORK PROJECT RES INPUT OUT
export RAX OLD FAST MSA REF MODEL

mkdir -p "$OUT"/{00_scripts,01_orthogroup_audit,02_pan_proteome,03_presence_absence,04_pairwise_comparisons,05_gene_family_variation,06_orthofinder_extended_audit,07_accumulation_curves,08_phylogenomics,09_figures,10_summary,11_checkpoints,12_logs}

exec 9>"$OUT/pipeline.lock"

flock -n 9 || {
    echo "ERROR: Pipeline already running"
    exit 1
}

if pgrep -x raxml-ng >/dev/null; then
    echo "ERROR: Another RAxML-NG process is running"
    exit 1
fi

echo "================================================"
echo "BIPOLARIS 29 COMPARATIVE GENOMICS MASTER PIPELINE"
echo "================================================"
date
free -h
df -h "$OUT"

test -s "$FAST/08_checkpoints/FAST_PIPELINE_COMPLETE.txt"
test -s "$RES/Orthogroups/Orthogroups.tsv"
test -s "$RES/Orthogroups/Orthogroups.GeneCount.tsv"
test -s "$REF"
test -s "$MSA"

sha256sum -c "$OLD/09_checkpoints/01_ML_COMPLETE.txt"

echo "6378bf981c3d24e500ae5ceaca69323c04ce238bbbc2c53f5afa67093f30c1cd  $MSA" |
    sha256sum -c -

# =====================================================
# STAGE 01-07: COMPARATIVE GENOMICS
# =====================================================

cat > "$OUT/00_scripts/comparative_genomics.py" <<'PY'
import os
import csv
import math
import random
import hashlib
import statistics
from collections import Counter
from pathlib import Path
from Bio import SeqIO

OUT = Path(os.environ["OUT"])
RES = Path(os.environ["RES"])
INPUT = Path(os.environ["INPUT"])

def write_tsv(path, header, rows):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header)
        w.writerows(rows)
    tmp.replace(path)

def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.reader(f, delimiter="\t"))

def genes(cell):
    return [x.strip() for x in cell.split(",") if x.strip()]

def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()

print("===== STAGE 01: ORTHOGROUP MEMBERSHIP AUDIT =====")

ogfile = RES / "Orthogroups/Orthogroups.tsv"
countfile = RES / "Orthogroups/Orthogroups.GeneCount.tsv"
unfile = RES / "Orthogroups/Orthogroups_UnassignedGenes.tsv"

table = read_tsv(ogfile)
taxa = table[0][1:]

assert len(taxa) == len(set(taxa)) == 29

proteomes = {}

for path in sorted(INPUT.iterdir()):
    if not path.is_file():
        continue
    if path.stem not in taxa:
        continue

    assert path.stem not in proteomes, path

    ids = [r.id for r in SeqIO.parse(path, "fasta")]

    assert len(ids) == len(set(ids)), (
        f"Duplicate protein identifiers: {path}"
    )

    proteomes[path.stem] = set(ids)

assert set(proteomes) == set(taxa)
assert sum(map(len, proteomes.values())) == 308532

members = {}
assigned = {t: set() for t in taxa}
counts = {}
errors = []

for row in table[1:]:
    if not row:
        continue

    assert len(row) == 30

    og = row[0]

    assert og not in members, og

    groups = [genes(cell) for cell in row[1:]]
    members[og] = groups
    counts[og] = [len(g) for g in groups]

    for taxon, group in zip(taxa, groups):
        for gene in group:

            if gene not in proteomes[taxon]:
                errors.append(
                    [og, taxon, gene, "Missing protein"]
                )

            if gene in assigned[taxon]:
                errors.append(
                    [og, taxon, gene, "Repeated membership"]
                )

            assigned[taxon].add(gene)

count_table = read_tsv(countfile)

assert count_table[0][1:-1] == taxa

observed = {}

for row in count_table[1:]:
    if not row:
        continue

    og = row[0]
    assert og not in observed

    values = list(map(int, row[1:-1]))

    assert sum(values) == int(row[-1])

    observed[og] = values

assert set(observed) == set(counts)

for og in counts:
    if counts[og] != observed[og]:
        errors.append(
            [og, "", "", "GeneCount mismatch"]
        )

write_tsv(
    OUT / "01_orthogroup_audit/Membership_Errors.tsv",
    ["Orthogroup", "Taxon", "Protein", "Issue"],
    errors
)

assert not errors, "Membership audit failed"

unassigned = {
    t: proteomes[t] - assigned[t]
    for t in taxa
}

# Independently check the unassigned protein table.

un_table = read_tsv(unfile)

assert un_table[0][1:] == taxa

reported_unassigned = {t: set() for t in taxa}

for row in un_table[1:]:
    if not row:
        continue

    assert len(row) == 30

    for taxon, cell in zip(taxa, row[1:]):
        for gene in genes(cell):
            assert gene not in reported_unassigned[taxon]
            reported_unassigned[taxon].add(gene)

unassigned_errors = []

for t in taxa:
    for g in sorted(
        unassigned[t] ^ reported_unassigned[t]
    ):
        unassigned_errors.append([t, g])

write_tsv(
    OUT / "01_orthogroup_audit/Unassigned_Disagreements.tsv",
    ["Taxon", "Protein"],
    unassigned_errors
)

ogs = sorted(counts)

occupancy = {
    og: sum(v > 0 for v in counts[og])
    for og in ogs
}

assert all(occupancy.values())

strict_sco = [
    og for og in ogs
    if all(v == 1 for v in counts[og])
]

# Compare the current table against the original summary.

summary = {
    "Genomes": len(taxa),
    "Input_proteins": sum(map(len, proteomes.values())),
    "Assigned_proteins": sum(map(len, assigned.values())),
    "Unassigned_proteins": sum(map(len, unassigned.values())),
    "Orthogroups": len(ogs),
    "Core_orthogroups": sum(
        occupancy[og] == 29 for og in ogs
    ),
    "Strict_single_copy_orthogroups": len(strict_sco),
    "Isolate_specific_orthogroups": sum(
        occupancy[og] == 1 for og in ogs
    ),
    "Membership_errors": len(errors),
    "Unassigned_table_disagreements": len(unassigned_errors)
}

write_tsv(
    OUT / "01_orthogroup_audit/Validated_Overall_Statistics.tsv",
    ["Metric", "Value"],
    summary.items()
)

write_tsv(
    OUT / "01_orthogroup_audit/Unassigned_Proteins.tsv",
    ["Taxon", "Protein"],
    (
        [t, g]
        for t in taxa
        for g in sorted(unassigned[t])
    )
)

write_tsv(
    OUT / "01_orthogroup_audit/Strict_Single_Copy_OGs.tsv",
    ["Orthogroup"],
    ([og] for og in strict_sco)
)

print(summary)

# =====================================================
# STAGE 02: PAN-PROTEOME CLASSIFICATION
# =====================================================

print("===== STAGE 02: PAN-PROTEOME =====")

# Mutually exclusive occupancy categories:
# Core: 29
# Soft-core: 28 (>=95%, excluding core)
# Shell: 5-27 (>=15%, below soft-core)
# Cloud: 2-4
# Isolate-specific: 1

def category(n):
    if n == 29:
        return "Core"
    if n >= math.ceil(0.95 * 29):
        return "Soft_core"
    if n >= math.ceil(0.15 * 29):
        return "Shell"
    if n >= 2:
        return "Cloud"
    return "Isolate_specific"

classes = {
    og: category(occupancy[og])
    for og in ogs
}

categories = [
    "Core", "Soft_core", "Shell",
    "Cloud", "Isolate_specific"
]

class_counts = Counter(classes.values())

write_tsv(
    OUT / "02_pan_proteome/Orthogroup_Classification.tsv",
    [
        "Orthogroup", "Genomes_present",
        "Occupancy_percent", "Category",
        "Total_proteins", "Strict_single_copy"
    ],
    (
        [
            og,
            occupancy[og],
            round(100 * occupancy[og] / 29, 6),
            classes[og],
            sum(counts[og]),
            int(all(v == 1 for v in counts[og]))
        ]
        for og in ogs
    )
)

write_tsv(
    OUT / "02_pan_proteome/Pan_Proteome_Summary.tsv",
    ["Category", "Orthogroups", "Proteins"],
    (
        [
            c,
            class_counts[c],
            sum(
                sum(counts[og])
                for og in ogs
                if classes[og] == c
            )
        ]
        for c in categories
    )
)

for c in categories:
    write_tsv(
        OUT / f"02_pan_proteome/{c}_Orthogroups.tsv",
        ["Orthogroup"] + taxa,
        (
            [og] + counts[og]
            for og in ogs
            if classes[og] == c
        )
    )

per_species = []

for i, t in enumerate(taxa):
    present = [
        og for og in ogs if counts[og][i] > 0
    ]

    row = [
        t,
        len(proteomes[t]),
        len(assigned[t]),
        len(unassigned[t]),
        round(
            100 * len(assigned[t]) / len(proteomes[t]),
            6
        ),
        len(present)
    ]

    row += [
        sum(classes[og] == c for og in present)
        for c in categories
    ]

    row += [
        sum(counts[og][i] > 1 for og in present)
    ]

    per_species.append(row)

write_tsv(
    OUT / "02_pan_proteome/Per_Genome_Statistics.tsv",
    [
        "Genome", "Total_proteins",
        "Assigned_proteins", "Unassigned_proteins",
        "Assignment_percent", "Orthogroups_present"
    ] + categories + ["Multicopy_orthogroups"],
    per_species
)

# =====================================================
# STAGE 03: PRESENCE-ABSENCE AND COPY NUMBER
# =====================================================

print("===== STAGE 03: ORTHOGROUP MATRICES =====")

write_tsv(
    OUT / "03_presence_absence/Gene_Copy_Number.tsv",
    ["Orthogroup"] + taxa,
    ([og] + counts[og] for og in ogs)
)

write_tsv(
    OUT / "03_presence_absence/Presence_Absence.tsv",
    ["Orthogroup"] + taxa,
    (
        [og] + [int(v > 0) for v in counts[og]]
        for og in ogs
    )
)

presence = {
    t: {
        og for og in ogs if counts[og][i] > 0
    }
    for i, t in enumerate(taxa)
}

# =====================================================
# STAGE 04: PAIRWISE COMPARISONS
# =====================================================

print("===== STAGE 04: PAIRWISE SIMILARITY =====")

shared = []
jaccard = []
distance = []

for a in taxa:

    srow = [a]
    jrow = [a]
    drow = [a]

    for b in taxa:

        common = len(presence[a] & presence[b])
        union = len(presence[a] | presence[b])

        j = common / union if union else 1.0

        srow.append(common)
        jrow.append(round(j, 8))
        drow.append(round(1 - j, 8))

    shared.append(srow)
    jaccard.append(jrow)
    distance.append(drow)

for name, rows in [
    ("Shared_Orthogroups", shared),
    ("Jaccard_Similarity", jaccard),
    ("Jaccard_Distance", distance)
]:
    write_tsv(
        OUT / f"04_pairwise_comparisons/{name}.tsv",
        ["Genome"] + taxa,
        rows
    )

# =====================================================
# STAGE 05: GENE FAMILY COPY-NUMBER VARIATION
# =====================================================

print("===== STAGE 05: COPY-NUMBER VARIATION =====")

variation = []

for og in ogs:

    v = counts[og]

    mean = statistics.mean(v)
    sd = statistics.pstdev(v)

    variation.append([
        og, classes[og], occupancy[og],
        sum(v), min(v), max(v),
        round(mean, 6),
        round(sd, 6),
        round(sd / mean, 6) if mean else 0,
        max(v) - min(v)
    ])

variation.sort(key=lambda r: r[-1], reverse=True)

write_tsv(
    OUT / "05_gene_family_variation/Family_Copy_Number_Variation.tsv",
    [
        "Orthogroup", "Category", "Genomes_present",
        "Total_copies", "Minimum", "Maximum",
        "Mean", "Population_SD", "CV", "Range"
    ],
    variation
)

# Descriptive variation only.
# This does not infer evolutionary expansions/contractions.

write_tsv(
    OUT / "05_gene_family_variation/Variable_Core_Families.tsv",
    ["Orthogroup"] + taxa,
    (
        [og] + counts[og]
        for og in ogs
        if occupancy[og] == 29
        and len(set(counts[og])) > 1
    )
)

# =====================================================
# STAGE 06: EXTENDED ORTHOFINDER AUDIT
# =====================================================

print("===== STAGE 06: EXTENDED ORTHOFINDER AUDIT =====")

auditdir = OUT / "06_orthofinder_extended_audit"

gene_to_og = {}

for og, groups in members.items():
    for t, group in zip(taxa, groups):
        for g in group:
            gene_to_og[(t, g)] = og

hog_results = []
hog_errors = []

for path in sorted(
    (RES / "Phylogenetic_Hierarchical_Orthogroups").glob("*.tsv")
):

    rows = read_tsv(path)
    header = rows[0]

    taxcols = [
        (i, t) for i, t in enumerate(header)
        if t in proteomes
    ]

    if not taxcols or "OG" not in header:
        hog_results.append([
            path.name, len(rows)-1, 0, 0, 0,
            "UNRECOGNIZED_SCHEMA"
        ])
        continue

    ogcol = header.index("OG")

    missing = 0
    mismatch = 0
    checked = 0

    for row in rows[1:]:

        if not row:
            continue

        assert len(row) == len(header)

        original_og = row[ogcol]

        for i, t in taxcols:
            for g in genes(row[i]):

                checked += 1

                if g not in proteomes[t]:
                    missing += 1
                    hog_errors.append([
                        path.name, row[0], t, g,
                        original_og, "",
                        "Missing protein"
                    ])
                    continue

                actual = gene_to_og.get((t, g), "")

                if actual != original_og:
                    mismatch += 1
                    hog_errors.append([
                        path.name, row[0], t, g,
                        original_og, actual,
                        "Orthogroup mismatch"
                    ])

    status = (
        "MEMBERSHIP_PASS"
        if not missing and not mismatch
        else "QUARANTINE"
    )

    hog_results.append([
        path.name, len(rows)-1, checked,
        missing, mismatch, status
    ])

write_tsv(
    auditdir / "HOG_Audit.tsv",
    [
        "File", "Rows", "Proteins_checked",
        "Missing_proteins", "OG_mismatches", "Status"
    ],
    hog_results
)

write_tsv(
    auditdir / "HOG_Membership_Errors.tsv",
    [
        "File", "HOG", "Taxon", "Protein",
        "Reported_OG", "Current_OG", "Issue"
    ],
    hog_errors
)

# Taxon-specific orthologue membership audit.
# Original files remain untouched.

orth_results = []

for path in sorted(
    (RES / "Orthologues").rglob("*.tsv")
):

    with path.open(newline="") as f:

        reader = csv.reader(f, delimiter="\t")
        header = next(reader, [])

        if (
            len(header) != 3
            or header[1] not in proteomes
            or header[2] not in proteomes
        ):
            orth_results.append([
                str(path.relative_to(RES)),
                0, 0, 0, "UNRECOGNIZED_SCHEMA"
            ])
            continue

        a, b = header[1:]
        n = 0
        missing = 0
        mismatch = 0

        for row in reader:

            if not row:
                continue

            assert len(row) == 3

            n += 1
            og = row[0]

            for t, cell in [
                (a, row[1]), (b, row[2])
            ]:
                for g in genes(cell):

                    if g not in proteomes[t]:
                        missing += 1

                    elif gene_to_og.get((t, g)) != og:
                        mismatch += 1

        status = (
            "MEMBERSHIP_PASS"
            if not missing and not mismatch
            else "QUARANTINE"
        )

        orth_results.append([
            str(path.relative_to(RES)),
            n, missing, mismatch, status
        ])

write_tsv(
    auditdir / "Orthologue_File_Audit.tsv",
    [
        "File", "Rows", "Missing_proteins",
        "OG_mismatches", "Status"
    ],
    orth_results
)

# Duplication event audit.
# Validate taxon-qualified protein labels against current OGs.

dupfile = RES / "Gene_Duplication_Events/Duplications.tsv"

aliases = {}

for t in taxa:
    for alias in {t, t.replace(".", "_")}:
        aliases.setdefault(alias, set()).add(t)

prefixes = sorted(aliases, key=len, reverse=True)

def resolve_label(label):

    candidates = set()

    for alias in prefixes:

        prefix = alias + "_"

        if label.startswith(prefix):

            gene = label[len(prefix):]

            for t in aliases[alias]:
                if gene in proteomes[t]:
                    candidates.add((t, gene))

    return candidates

dup_rows = read_tsv(dupfile)
dup_header = dup_rows[0]

required = {"Orthogroup", "Genes 1", "Genes 2"}

dup_results = []

if required.issubset(dup_header):

    oi = dup_header.index("Orthogroup")
    g1 = dup_header.index("Genes 1")
    g2 = dup_header.index("Genes 2")

    for n, row in enumerate(dup_rows[1:], 2):

        if not row:
            continue

        og = row[oi]

        labels = genes(row[g1]) + genes(row[g2])

        unresolved = 0
        mismatch = 0

        for label in labels:

            candidates = resolve_label(label)

            if len(candidates) != 1:
                unresolved += 1
                continue

            key = next(iter(candidates))

            if gene_to_og.get(key) != og:
                mismatch += 1

        status = (
            "MEMBERSHIP_PASS"
            if labels and not unresolved and not mismatch
            else "QUARANTINE"
        )

        dup_results.append([
            n, og, len(labels),
            unresolved, mismatch, status
        ])

else:
    print("Duplication schema not recognized.")
    print("Original duplication results require review.")

write_tsv(
    auditdir / "Duplication_Event_Audit.tsv",
    [
        "Source_line", "Orthogroup",
        "Protein_labels", "Unresolved_labels",
        "OG_mismatches", "Status"
    ],
    dup_results
)

write_tsv(
    auditdir / "Extended_Audit_Summary.tsv",
    ["Resource", "Records", "Membership_PASS", "Other"],
    [
        [
            "HOG_files",
            len(hog_results),
            sum(r[-1] == "MEMBERSHIP_PASS" for r in hog_results),
            sum(r[-1] != "MEMBERSHIP_PASS" for r in hog_results)
        ],
        [
            "Orthologue_files",
            len(orth_results),
            sum(r[-1] == "MEMBERSHIP_PASS" for r in orth_results),
            sum(r[-1] != "MEMBERSHIP_PASS" for r in orth_results)
        ],
        [
            "Duplication_events",
            len(dup_results),
            sum(r[-1] == "MEMBERSHIP_PASS" for r in dup_results),
            sum(r[-1] != "MEMBERSHIP_PASS" for r in dup_results)
        ]
    ]
)

# =====================================================
# STAGE 07: PAN AND CORE ACCUMULATION CURVES
# =====================================================

print("===== STAGE 07: ACCUMULATION CURVES =====")

rng = random.Random(12345)

repetitions = 1000

pan_values = [[] for _ in taxa]
core_values = [[] for _ in taxa]

# Bit masks accelerate repeated set operations.

og_index = {og: i for i, og in enumerate(ogs)}

masks = {
    t: sum(1 << og_index[og] for og in presence[t])
    for t in taxa
}

for rep in range(repetitions):

    order = taxa[:]
    rng.shuffle(order)

    pan = 0
    core = masks[order[0]]

    for i, t in enumerate(order):

        pan |= masks[t]
        core &= masks[t]

        pan_values[i].append(pan.bit_count())
        core_values[i].append(core.bit_count())

def percentile(values, p):
    values = sorted(values)
    pos = (len(values)-1) * p
    lo = int(pos)
    hi = min(lo+1, len(values)-1)
    return values[lo] + (
        values[hi]-values[lo]
    ) * (pos-lo)

curves = []

for i in range(29):

    p = pan_values[i]
    c = core_values[i]

    curves.append([
        i+1,
        statistics.mean(p),
        percentile(p, 0.025),
        percentile(p, 0.975),
        statistics.mean(c),
        percentile(c, 0.025),
        percentile(c, 0.975),
        repetitions
    ])

write_tsv(
    OUT / "07_accumulation_curves/Pan_Core_Accumulation.tsv",
    [
        "Genomes", "Pan_mean", "Pan_P2.5", "Pan_P97.5",
        "Core_mean", "Core_P2.5", "Core_P97.5",
        "Permutations"
    ],
    curves
)

assert curves[-1][1] == len(ogs)
assert curves[-1][4] == summary["Core_orthogroups"]

# =====================================================
# STAGE 08: FIGURES
# =====================================================

print("===== FIGURES =====")

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

except ImportError:
    print("Matplotlib unavailable: figures deferred")

else:

    figdir = OUT / "09_figures"

    def save(name):
        plt.tight_layout()
        plt.savefig(figdir / f"{name}.pdf", bbox_inches="tight")
        plt.savefig(figdir / f"{name}.png", dpi=600,
                    bbox_inches="tight")
        plt.close()

    plt.figure(figsize=(8, 5))

    plt.bar(
        categories,
        [class_counts[c] for c in categories],
        color=["#216869", "#49A078", "#90BE6D",
               "#F9C74F", "#F9844A"]
    )

    plt.ylabel("Orthogroups")
    plt.xticks(rotation=25, ha="right")
    save("Fig01_Pan_Proteome_Classification")

    freq = Counter(occupancy.values())

    plt.figure(figsize=(9, 5))
    plt.bar(
        range(1, 30),
        [freq[i] for i in range(1, 30)],
        color="#2878B5"
    )
    plt.xlabel("Number of genomes")
    plt.ylabel("Orthogroups")
    save("Fig02_Orthogroup_Occupancy")

    plt.figure(figsize=(8, 5))

    x = [r[0] for r in curves]

    plt.plot(
        x, [r[1] for r in curves],
        color="#C44E52", label="Pan"
    )

    plt.fill_between(
        x, [r[2] for r in curves],
        [r[3] for r in curves],
        color="#C44E52", alpha=0.2
    )

    plt.plot(
        x, [r[4] for r in curves],
        color="#2878B5", label="Core"
    )

    plt.fill_between(
        x, [r[5] for r in curves],
        [r[6] for r in curves],
        color="#2878B5", alpha=0.2
    )

    plt.xlabel("Number of genomes")
    plt.ylabel("Orthogroups")
    plt.legend(frameon=False)
    save("Fig03_Pan_Core_Accumulation")

    plt.figure(figsize=(12, 11))

    plt.imshow(
        [r[1:] for r in jaccard],
        cmap="viridis",
        vmin=0, vmax=1
    )

    plt.xticks(
        range(29), taxa,
        rotation=90, fontsize=7
    )
    plt.yticks(range(29), taxa, fontsize=7)
    plt.colorbar(label="Jaccard similarity")

    save("Fig04_Jaccard_Heatmap")

    plt.figure(figsize=(13, 6))

    bottom = [0] * 29

    colors = [
        "#216869", "#49A078", "#90BE6D",
        "#F9C74F", "#F9844A"
    ]

    for k, c in enumerate(categories):

        values = [r[6+k] for r in per_species]

        plt.bar(
            range(29), values,
            bottom=bottom,
            label=c, color=colors[k]
        )

        bottom = [
            a+b for a, b in zip(bottom, values)
        ]

    plt.xticks(
        range(29), taxa,
        rotation=90, fontsize=7
    )
    plt.ylabel("Orthogroups present")
    plt.legend(frameon=False, ncol=3)

    save("Fig05_Per_Genome_Orthogroups")

# =====================================================
# SUMMARY AND PROVENANCE
# =====================================================

write_tsv(
    OUT / "10_summary/Comparative_Genomics_Summary.tsv",
    ["Metric", "Value"],
    list(summary.items()) + [
        (f"{c}_families", class_counts[c])
        for c in categories
    ]
)

write_tsv(
    OUT / "10_summary/Source_Checksums.tsv",
    ["Source", "SHA256"],
    (
        [str(path), sha(path)]
        for path in [ogfile, countfile, unfile, dupfile]
    )
)

print("TABLE-BASED COMPARATIVE GENOMICS: PASS")
PY

if [[ ! -s "$OUT/11_checkpoints/COMPARATIVE_PASS.txt" ]]; then

    python "$OUT/00_scripts/comparative_genomics.py" \
        2>&1 | tee "$OUT/12_logs/Comparative_Genomics.log"

    date > "$OUT/11_checkpoints/COMPARATIVE_PASS.txt"

else

    echo "Comparative genomics already completed"

fi

# =====================================================
# STAGE 09: BOOTSTRAP COMPLETION
# =====================================================

PHY="$OUT/08_phylogenomics"

mkdir -p "$PHY"/{01_bootstrap_batches,02_combined,03_convergence,04_support,05_gene_trees,06_gCF,07_final_trees}

export PHY

cat > "$OUT/00_scripts/validate_tree_file.py" <<'PY'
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
PY

if [[ "$RUN_BOOTSTRAP" == 1 ]]; then

    echo "===== COMPLETE 1000 CONVENTIONAL BOOTSTRAPS ====="

    # Recover the original validated batches.

    for ((B=1; B<=20; B++)); do

        ID=$(printf "%03d" "$B")

        ORIGINAL="$OLD/04_bootstrap_batches/Bootstrap_${ID}.raxml.bootstraps"

        ORIGINAL_MARKER="$OLD/09_checkpoints/Bootstrap_${ID}_COMPLETE.txt"

        PREFIX="$PHY/01_bootstrap_batches/Bootstrap_${ID}"

        DEST="$PREFIX.raxml.bootstraps"

        MARKER="$OUT/11_checkpoints/Bootstrap_${ID}_PASS.txt"

        if [[ -s "$MARKER" ]]; then

            sha256sum -c "$MARKER"

            python "$OUT/00_scripts/validate_tree_file.py" \
                "$MSA" "$DEST" "$BATCH_SIZE"

            continue

        fi

        if [[ -s "$ORIGINAL_MARKER" ]]; then

            sha256sum -c "$ORIGINAL_MARKER"

            python "$OUT/00_scripts/validate_tree_file.py" \
                "$MSA" "$ORIGINAL" "$BATCH_SIZE"

            if [[ -e "$DEST" ]]; then
                cmp "$ORIGINAL" "$DEST"
            else
                cp "$ORIGINAL" "$DEST"
            fi

            echo "Recovered original batch $ID"

        else

            SEED=$((800000 + B * 1009))

            if [[ ! -s "$DEST" ]] ||
               ! grep -q "Elapsed time:" \
                   "$PREFIX.raxml.log" 2>/dev/null; then

                raxml-ng --bootstrap \
                    --msa "$MSA" \
                    --model "$MODEL" \
                    --bs-trees "$BATCH_SIZE" \
                    --bs-metric fbp \
                    --bs-write-msa off \
                    --threads "$THREADS" \
                    --workers 1 \
                    --seed "$SEED" \
                    --prefix "$PREFIX" \
                    2>&1 | tee -a "$OUT/12_logs/Bootstrap_${ID}.log"

            fi

            grep -q "Elapsed time:" "$PREFIX.raxml.log"

        fi

        python "$OUT/00_scripts/validate_tree_file.py" \
            "$MSA" "$DEST" "$BATCH_SIZE"

        sha256sum "$DEST" > "$MARKER.tmp"
        mv "$MARKER.tmp" "$MARKER"

        echo "Bootstrap progress: $((B*50))/1000"

    done

    COMBINED="$PHY/02_combined/Bipolaris28_1000_Bootstraps.nwk"

    : > "$COMBINED.tmp"

    for ((B=1; B<=20; B++)); do

        ID=$(printf "%03d" "$B")

        sha256sum -c \
            "$OUT/11_checkpoints/Bootstrap_${ID}_PASS.txt"

        cat "$PHY/01_bootstrap_batches/Bootstrap_${ID}.raxml.bootstraps" \
            >> "$COMBINED.tmp"

        printf '\n' >> "$COMBINED.tmp"

    done

    python "$OUT/00_scripts/validate_tree_file.py" \
        "$MSA" "$COMBINED.tmp" "$BOOT_TARGET"

    mv "$COMBINED.tmp" "$COMBINED"

    sha256sum "$COMBINED" \
        > "$OUT/11_checkpoints/BOOTSTRAP1000_PASS.txt"

    # Convergence test.

    if [[ ! -s "$OUT/11_checkpoints/CONVERGENCE1000_PASS.txt" ]]; then

        raxml-ng --bsconverge \
            --bs-trees "$COMBINED" \
            --bs-cutoff 0.03 \
            --threads "$THREADS" \
            --seed 900001 \
            --prefix "$PHY/03_convergence/Bootstrap1000"

        date > "$OUT/11_checkpoints/CONVERGENCE1000_PASS.txt"

    fi

    # Updated FBP and TBE.

    for METRIC in fbp tbe; do

        MARKER="$OUT/11_checkpoints/${METRIC^^}1000_PASS.txt"

        if [[ ! -s "$MARKER" ]]; then

            raxml-ng --support \
                --tree "$REF" \
                --bs-trees "$COMBINED" \
                --bs-metric "$METRIC" \
                --threads "$THREADS" \
                --prefix "$PHY/04_support/Bipolaris_${METRIC^^}1000"

            date > "$MARKER"

        fi

    done

else

    echo "Additional conventional bootstrapping deferred"

fi

# =====================================================
# STAGE 10: INDEPENDENT GENE TREES FOR gCF
# =====================================================

cat > "$OUT/00_scripts/reconstruct_gene_trees.py" <<'PY'
import os
import csv
import math
import shutil
import hashlib
import subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from Bio import Phylo, SeqIO

WORK = Path(os.environ["WORK"])
OUT = Path(os.environ["OUT"])
PHY = Path(os.environ["PHY"])

taxa = {
    r.id for r in SeqIO.parse(
        os.environ["MSA"], "fasta"
    )
}

assert len(taxa) == 28

fasttree = (
    shutil.which("fasttree")
    or shutil.which("FastTree")
)

assert fasttree, "FastTree executable not found"

source = WORK / "03_trimmed_alignments"
dest = PHY / "05_gene_trees"

for sub in ["alignments", "trees", "logs"]:
    (dest / sub).mkdir(exist_ok=True)

manifest = WORK / "08_statistics/Final_Trimmed_MSA_Manifest.tsv"

with manifest.open() as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

assert len(rows) == 4997

def validate(path):

    tree = Phylo.read(path, "newick")

    names = [t.name for t in tree.get_terminals()]

    assert len(names) == len(set(names)) == 28
    assert set(names) == taxa

    for c in tree.find_clades():
        if c.branch_length is not None:
            assert math.isfinite(c.branch_length)
            assert c.branch_length >= 0

def run(row):

    og = row["Orthogroup"]

    candidates = list(source.glob(f"{og}.*"))

    matches = [
        p for p in candidates
        if p.is_file()
        and hashlib.sha256(
            p.read_bytes()
        ).hexdigest() == row["Output_SHA256"]
    ]

    assert len(matches) == 1, (
        og, "Cannot locate validated trimmed alignment"
    )

    records = list(
        SeqIO.parse(matches[0], "fasta")
    )

    assert len(records) == 29

    records = [r for r in records if r.id in taxa]

    assert len(records) == 28
    assert {r.id for r in records} == taxa

    aa = set("ACDEFGHIKLMNPQRSTVWY")

    # Exclude loci with no observed standard residues
    # for a taxon or no variable standard-AA sites.

    seqs = [str(r.seq).upper() for r in records]

    if any(not (set(s) & aa) for s in seqs):
        return [og, "NO_OBSERVED_RESIDUES", ""]

    if not any(
        len(set(col) & aa) > 1
        for col in zip(*seqs)
    ):
        return [og, "NO_VARIABLE_SITES", ""]

    aln = dest / "alignments" / f"{og}.fa"
    tree = dest / "trees" / f"{og}.nwk"
    log = dest / "logs" / f"{og}.log"

    marker = dest / "trees" / f"{og}.sha256"

    if marker.exists():

        validate(tree)

        assert marker.read_text().strip() == (
            hashlib.sha256(tree.read_bytes()).hexdigest()
        )

        return [og, "PASS", str(tree)]

    for record in records:
        record.description = record.id

    SeqIO.write(records, aln, "fasta")

    tmp = tree.with_suffix(".tmp")

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"

    with tmp.open("w") as stdout, log.open("w") as stderr:

        subprocess.run(
            [fasttree, "-wag", "-gamma", str(aln)],
            stdout=stdout,
            stderr=stderr,
            env=env,
            check=True
        )

    validate(tmp)
    tmp.replace(tree)

    marker.write_text(
        hashlib.sha256(tree.read_bytes()).hexdigest()
    )

    return [og, "PASS", str(tree)]

results = []

with ThreadPoolExecutor(max_workers=4) as pool:

    for i, result in enumerate(pool.map(run, rows), 1):

        results.append(result)

        if i % 100 == 0:
            print(
                f"Gene trees processed: {i}/4997",
                flush=True
            )

with (dest / "Gene_Tree_Manifest.tsv").open("w") as f:

    w = csv.writer(f, delimiter="\t")
    w.writerow(["Orthogroup", "Status", "Tree"])
    w.writerows(results)

valid = [r for r in results if r[1] == "PASS"]

assert valid

combined = dest / "Validated_Gene_Trees.nwk"

with combined.open("w") as f:

    for og, status, path in valid:
        f.write(Path(path).read_text().strip() + "\n")

print("Valid independent gene trees:", len(valid))
print("Excluded loci:", len(results) - len(valid))
PY

if [[ "$RUN_GCF" == 1 ]]; then

    echo "===== INDEPENDENT GENE TREES ====="

    if [[ ! -s "$OUT/11_checkpoints/GENE_TREES_PASS.txt" ]]; then

        python "$OUT/00_scripts/reconstruct_gene_trees.py" \
            2>&1 | tee "$OUT/12_logs/Gene_Trees.log"

        sha256sum "$PHY/05_gene_trees/Validated_Gene_Trees.nwk" \
            > "$OUT/11_checkpoints/GENE_TREES_PASS.txt"

    fi

    sha256sum -c "$OUT/11_checkpoints/GENE_TREES_PASS.txt"

    if [[ ! -s "$OUT/11_checkpoints/GCF_PASS.txt" ]]; then

        raxml-ng --support \
            --tree "$REF" \
            --bs-trees "$PHY/05_gene_trees/Validated_Gene_Trees.nwk" \
            --bs-metric gcf \
            --threads "$THREADS" \
            --prefix "$PHY/06_gCF/Bipolaris_gCF"

        date > "$OUT/11_checkpoints/GCF_PASS.txt"

    fi

fi

# =====================================================
# STAGE 11: FINAL BRANCH SUPPORT COMPARISON
# =====================================================

cat > "$OUT/00_scripts/final_support_comparison.py" <<'PY'
import os
import csv
import math
import shutil
from pathlib import Path
from Bio import Phylo

OUT = Path(os.environ["OUT"])
PHY = Path(os.environ["PHY"])
FAST = Path(os.environ["FAST"])

ref = Path(os.environ["REF"])

tree = Phylo.read(ref, "newick")
taxa = {t.name for t in tree.get_terminals()}

def key(clade):

    a = frozenset(
        t.name for t in clade.get_terminals()
    )

    b = frozenset(taxa - a)

    if min(len(a), len(b)) < 2:
        return None

    return min(
        (a, b),
        key=lambda s: (len(s), tuple(sorted(s)))
    )

def splits(t):

    return {
        key(c)
        for c in t.get_nonterminals()
        if key(c) is not None
    }

reference = splits(tree)

assert len(reference) == 25

sources = {
    "EBG": FAST / "07_final_results/Bipolaris_EBG.raxml.supportEBG",
    "SH_aLRT": FAST / "07_final_results/Bipolaris_SH.raxml.supportSH"
}

for metric in ["FBP", "TBE"]:

    candidates = sorted(
        (PHY / "04_support").glob(
            f"Bipolaris_{metric}1000.raxml.support*"
        )
    )

    if candidates:

        assert len(candidates) == 1

        sources[f"{metric}_1000"] = candidates[0]

    else:

        suffix = (
            "support" if metric == "FBP"
            else "supportTBE"
        )

        sources[f"{metric}_100"] = (
            FAST / f"07_final_results/Bipolaris_{metric}.raxml.{suffix}"
        )

gcf = sorted(
    (PHY / "06_gCF").glob("*.raxml.support*")
)

if gcf:
    assert len(gcf) == 1
    sources["gCF"] = gcf[0]

values = {}

for method, path in sources.items():

    t = Phylo.read(path, "newick")

    names = [x.name for x in t.get_terminals()]

    assert len(names) == 28
    assert set(names) == taxa
    assert splits(t) == reference, method

    data = {}

    for c in t.get_nonterminals():

        k = key(c)

        if k is None:
            continue

        v = c.confidence

        if v is None and c.name:
            try:
                v = float(c.name)
            except ValueError:
                pass

        if v is not None:

            assert math.isfinite(v)
            assert 0 <= v <= 100

            if k in data:
                assert data[k] == v

            data[k] = v

    assert set(data) == reference, (
        method, "Missing support values"
    )

    values[method] = data

    shutil.copy2(
        path, PHY / "07_final_trees" / path.name
    )

ordered = sorted(
    reference,
    key=lambda x: (len(x), tuple(sorted(x)))
)

with (PHY / "07_final_trees/Branch_Support_Comparison.tsv").open("w") as f:

    w = csv.writer(f, delimiter="\t")

    w.writerow(
        ["Branch", "Bipartition"] + list(values)
    )

    for i, k in enumerate(ordered, 1):

        w.writerow(
            [f"B{i:02d}", ",".join(sorted(k))]
            + [values[m][k] for m in values]
        )

shutil.copy2(
    ref,
    PHY / "07_final_trees/Bipolaris28_Best_ML.nwk"
)

# Optional 29-label display tree.
# This is not a new phylogenetic inference.

from Bio.Phylo.Newick import Clade

target = next(
    t for t in tree.get_terminals()
    if t.name == "Bipsor_ND90Pr"
)

target.name = None

target.clades = [
    Clade(name="Bipsor_ND90Pr", branch_length=0.0),
    Clade(name="Bipsor_ND90Pr.ref", branch_length=0.0)
]

Phylo.write(
    tree,
    PHY / "07_final_trees/Bipolaris29_Duplicate_Display_Only.nwk",
    "newick",
    format_branch_length="%1.10f"
)

print("Branch support comparison: PASS")
print("Methods:", ", ".join(values))
print("29-label display tree generated")
print("Duplicate placement is not independently inferred")
print("Rooting remains unresolved")
PY

python "$OUT/00_scripts/final_support_comparison.py"

# =====================================================
# STAGE 12: FINAL PROJECT DOCUMENTATION
# =====================================================

cat > "$OUT/10_summary/Pending_External_Analyses.tsv" <<'EOF'
Analysis	Required_input_or_decision
Biological_rooting	Validated outgroup or justified rooting strategy
CAFE5	Time-scaled rooted tree and gene family filtering
GO_enrichment	Protein-to-GO annotations and comparison groups
KEGG_enrichment	KO annotations and comparison groups
CAZyme_comparison	dbCAN or equivalent validated annotations
Secretome	Signal peptide and transmembrane predictions
Effector_comparison	Validated effector predictions
PHI_base	Database and protein similarity annotations
Secondary_metabolites	Genome assemblies and biosynthetic cluster annotations
dN_dS	Matched coding DNA and protein alignments
Positive_selection	Codon alignments and evolutionary hypotheses
Synteny	Genome assemblies and gene coordinates
Site_concordance	Validated compatible software and analysis settings
Duplication_interpretation	Consistent gene trees and rooted species tree
HOG_interpretation	Reconciled orthogroup numbering and species-tree nodes
Coalescent_species_tree	Validated gene trees and locus filtering
GitHub_publication	Repository review and explicit authorization
EOF

conda list --explicit \
    > "$OUT/10_summary/Conda_Explicit_Environment.txt"

raxml-ng --version \
    > "$OUT/10_summary/RAxML_Version.txt" 2>&1

python --version \
    > "$OUT/10_summary/Python_Version.txt" 2>&1

python - <<'PY'
import os
import csv
import hashlib
from pathlib import Path

out = Path(os.environ["OUT"])

manifest = out / "10_summary/Result_SHA256_Manifest.tsv"

with manifest.open("w") as f:

    w = csv.writer(f, delimiter="\t")
    w.writerow(["File", "Bytes", "SHA256"])

    for path in sorted(out.rglob("*")):

        if not path.is_file():
            continue

        if path == manifest:
            continue

        if "12_logs" in path.parts:
            continue

        if path.name == "pipeline.lock":
            continue

        h = hashlib.sha256()

        with path.open("rb") as source:
            for block in iter(
                lambda: source.read(1048576), b""
            ):
                h.update(block)

        w.writerow([
            str(path.relative_to(out)),
            path.stat().st_size,
            h.hexdigest()
        ])
PY

{
    echo "BIPOLARIS COMPARATIVE GENOMICS PIPELINE"
    echo "Execution status: PASS"
    echo "Comparative genomes: 29"
    echo "Phylogenetic taxa: 28"
    echo "Model: WAG+FC+I+R3"
    echo "Original OrthoFinder results preserved"
    echo "External-input analyses remain listed separately"
    echo "HOG and duplication audits require interpretation"
    echo "Bootstrap convergence requires report interpretation"
    echo "Completed: $(date)"
} > "$OUT/11_checkpoints/MASTER_COMPLETE.txt"

echo
echo "================================================"
echo "MASTER PIPELINE COMPLETED"
echo "================================================"

cat "$OUT/11_checkpoints/MASTER_COMPLETE.txt"

echo
echo "COMPARATIVE GENOMICS STATISTICS:"
cat "$OUT/10_summary/Comparative_Genomics_Summary.tsv"

echo
echo "FINAL OUTPUT:"
echo "$OUT"

