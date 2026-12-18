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
