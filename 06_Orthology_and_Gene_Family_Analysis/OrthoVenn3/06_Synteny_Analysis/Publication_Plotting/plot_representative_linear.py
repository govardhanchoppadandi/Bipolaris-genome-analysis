#!/usr/bin/env python3

import re
import csv
import colorsys
from pathlib import Path
from collections import defaultdict, Counter

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.collections import PatchCollection
from matplotlib.ticker import FuncFormatter, MultipleLocator

BASE = Path("/mnt/d/Bipolaris_genomes/Orthoven3")
TASK = "50c893c4c1534328b9d5ae20c16bf832"
REF = "Bipsor_ND90Pr_ref"

RES = BASE / "result" / TASK
GFF = RES / "format_gff"
MC = RES / "mcscanx"

OUT = (
    BASE / "final_results/06_Collinearity_and_Synteny"
    / "03_Macrosynteny/Representative_Isolates"
)

OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "pdf.fonttype": 42,
    "svg.fonttype": "none"
})

# ==============================================
# READ EXISTING ANNOTATIONS
# ==============================================

genes = {}
lengths = defaultdict(dict)

for file in sorted(GFF.glob("*.gff3")):

    if file.stem == "all":
        continue

    species = file.stem

    with open(file) as handle:

        for line in handle:

            if not line.strip() or line.startswith("#"):
                continue

            chrom, gene, start, end, strand = (
                line.rstrip("\n").split("\t")[:5]
            )

            start, end = int(start), int(end)

            assert gene not in genes
            assert gene.startswith(species + "|")
            assert chrom.startswith(species + "|")
            assert 1 <= start <= end

            genes[gene] = (chrom, start, end)

            lengths[species][chrom] = max(
                lengths[species].get(chrom, 0), end
            )

assert len(lengths) == 29
assert len(genes) == 308532
assert REF in lengths

# Reference first, followed by increasing
# annotated scaffold count.


species_order = [
    REF,
    "Black",
    "DDK_1025",
    "HD_3091",
    "HI_1538",
    "KO_5803",
    "MP_1261",
    "RAJ_3705",
    "RAJ_3972",
    "SEED_28"
]

assert all(sp in lengths for sp in species_order)
assert len(species_order) == 10

print("Genomes:", len(species_order), flush=True)
print("Gene records:", len(genes), flush=True)

# ==============================================
# PARSE MCSCANX BLOCKS
# ==============================================

header_re = re.compile(
    r"^## Alignment (\d+):.*?N=(\d+)\s+"
    r"(\S+)&(\S+)\s+(plus|minus)"
)

anchor_re = re.compile(
    r"^\s*\d+\s*-\s*\d+:\s+(\S+)\s+(\S+)"
)


def read_blocks(a, b):

    s1, s2 = sorted([a, b])
    file = MC / f"{s1}-vs-{s2}.collinear"

    assert file.is_file(), file

    block = None

    with open(file) as handle:

        for line in handle:

            if line.startswith("## Alignment"):

                if block is not None:
                    assert len(block["pairs"]) == block["n"]
                    yield block

                m = header_re.match(line)
                assert m, line

                block = {
                    "id": int(m.group(1)),
                    "n": int(m.group(2)),
                    "orientation": m.group(5),
                    "pairs": []
                }

            elif block is not None:

                m = anchor_re.match(line)

                if not m:
                    continue

                g1, g2 = m.groups()

                if not g1.startswith(a + "|"):
                    g1, g2 = g2, g1

                assert g1.startswith(a + "|")
                assert g2.startswith(b + "|")
                assert g1 in genes and g2 in genes

                block["pairs"].append((g1, g2))

    if block is not None:
        assert len(block["pairs"]) == block["n"]
        yield block


# ==============================================
# COLOUR REFERENCE SCAFFOLDS
# ==============================================

palette = [
    "#0072B2", "#E69F00", "#009E73",
    "#CC79A7", "#D55E00", "#56B4E9",
    "#8064A2", "#8A9A38", "#C44E52",
    "#4C956C", "#8172B2", "#DD8452",
    "#64B5CD", "#BC5090", "#2A9D8F",
    "#B8860B", "#6B705C"
]

GREY = "#B8BDC5"

ref_chroms = sorted(
    lengths[REF],
    key=lambda c: (-lengths[REF][c], c)
)

major_ref = [
    c for c in ref_chroms
    if lengths[REF][c] >= 1000000
]

ref_colours = {}

for i, chrom in enumerate(major_ref):

    if i < len(palette):
        colour = palette[i]
    else:
        colour = colorsys.hsv_to_rgb(
            (i * 0.61803398875) % 1,
            0.65, 0.75
        )

    ref_colours[chrom] = colour

for chrom in ref_chroms:
    ref_colours.setdefault(chrom, GREY)

assignments = {
    REF: {c: c for c in ref_chroms}
}

mapping_rows = []

# Assign each query scaffold to its dominant
# reference scaffold by unique anchor count.

for species in species_order[1:]:

    votes = defaultdict(Counter)
    seen = set()

    for block in read_blocks(REF, species):

        for rg, qg in block["pairs"]:

            if (rg, qg) in seen:
                continue

            seen.add((rg, qg))

            rc = genes[rg][0]
            qc = genes[qg][0]

            votes[qc][rc] += 1

    assignments[species] = {}

    for chrom in lengths[species]:

        ranked = sorted(
            votes[chrom].items(),
            key=lambda x: (-x[1], x[0])
        )

        best = ranked[0][0] if ranked else None
        support = ranked[0][1] if ranked else 0
        total = sum(votes[chrom].values())

        # Leave tied dominant assignments unresolved.
        if len(ranked) > 1 and ranked[1][1] == support:
            best = None

        assignments[species][chrom] = best

        mapping_rows.append([
            species, chrom, best or "",
            support, total,
            support / total if total else 0
        ])

    print("Colour mapping:", species, flush=True)


# ==============================================
# SCAFFOLD DISPLAY ORDER
# ==============================================

ref_rank = {
    c: i for i, c in enumerate(ref_chroms)
}

offsets = {}
orders = {}
totals = {}

# Small graphical separation between scaffolds.
GAP = 15000

for species in species_order:

    ordered = sorted(
        lengths[species],
        key=lambda c: (
            ref_rank.get(
                assignments[species].get(c),
                len(ref_rank)
            ),
            -lengths[species][c],
            c
        )
    )

    orders[species] = ordered
    offsets[species] = {}

    position = 0

    for chrom in ordered:

        offsets[species][chrom] = position
        position += lengths[species][chrom] + GAP

    totals[species] = position - GAP


# ==============================================
# DRAW SMOOTH SYNTENY RIBBONS
# ==============================================

def ribbon(x1, x2, x3, x4, y1, y2):

    mid = (y1 + y2) / 2

    vertices = [
        (x1, y1),
        (x1, mid),
        (x3, mid),
        (x3, y2),
        (x4, y2),
        (x4, mid),
        (x2, mid),
        (x2, y1),
        (x1, y1)
    ]

    codes = [
        MPath.MOVETO,
        MPath.CURVE4,
        MPath.CURVE4,
        MPath.CURVE4,
        MPath.LINETO,
        MPath.CURVE4,
        MPath.CURVE4,
        MPath.CURVE4,
        MPath.CLOSEPOLY
    ]

    return PathPatch(MPath(vertices, codes))


fig, ax = plt.subplots(figsize=(16, 9))

fig.patch.set_facecolor("white")
ax.set_facecolor("white")

positions = {
    s: len(species_order) - 1 - i
    for i, s in enumerate(species_order)
}

block_rows = []
track_rows = []

# Use REAL MCScanX comparisons between adjacent
# genomes. Never reuse reference-only links
# between two unrelated query tracks.

for index in range(len(species_order) - 1):

    upper = species_order[index]
    lower = species_order[index + 1]

    patches = []
    colours = []

    for block in read_blocks(upper, lower):

        pairs = block["pairs"]

        ug = [genes[a] for a, b in pairs]
        lg = [genes[b] for a, b in pairs]

        uc = ug[0][0]
        lc = lg[0][0]

        assert all(g[0] == uc for g in ug)
        assert all(g[0] == lc for g in lg)

        us = min(g[1] for g in ug)
        ue = max(g[2] for g in ug)

        ls = min(g[1] for g in lg)
        le = max(g[2] for g in lg)

        x1 = offsets[upper][uc] + us - 1
        x2 = offsets[upper][uc] + ue

        x3 = offsets[lower][lc] + ls - 1
        x4 = offsets[lower][lc] + le

        if block["orientation"] == "minus":
            x3, x4 = x4, x3

        patches.append(
            ribbon(
                x1, x2, x3, x4,
                positions[upper] - 0.11,
                positions[lower] + 0.11
            )
        )

        # Colour by dominant reference assignment
        # of the upper scaffold.

        ref_chr = assignments[upper].get(uc)

        colours.append(
            ref_colours.get(ref_chr, GREY)
        )

        block_rows.append([
            upper, lower, block["id"],
            uc, us, ue,
            lc, ls, le,
            block["orientation"], block["n"]
        ])

    ax.add_collection(
        PatchCollection(
            patches,
            facecolor=colours,
            edgecolor="none",
            alpha=0.26,
            zorder=1
        )
    )

    print(
        f"Adjacent comparison {index+1}/9:",
        upper, lower,
        f"({len(patches)} blocks)",
        flush=True
    )


# ==============================================
# DRAW ALL 29 GENOME TRACKS
# ==============================================

for species in species_order:

    y = positions[species]

    for chrom in orders[species]:

        start = offsets[species][chrom]
        length = lengths[species][chrom]

        ref_chr = assignments[species].get(chrom)
        colour = ref_colours.get(ref_chr, GREY)

        ax.add_patch(
            Rectangle(
                (start, y - 0.11),
                length, 0.22,
                facecolor=colour,
                edgecolor="white",
                linewidth=0.15,
                zorder=3
            )
        )

        track_rows.append([
            species, chrom, length,
            start, start + length,
            ref_chr or ""
        ])

        # Label only major reference scaffolds.
        if species == REF and chrom in major_ref:

            ax.text(
                start + length / 2,
                y + 0.23,
                f"R{ref_rank[chrom] + 1:02d}",
                fontsize=7,
                ha="center",
                va="bottom",
                rotation=45
            )

ax.set_yticks(
    [positions[s] for s in species_order]
)

ax.set_yticklabels(
    [s.removeprefix("Bipsor_") for s in species_order],
    fontsize=10,
    fontweight="bold"
)

ax.set_xlim(0, max(totals.values()) * 1.01)
ax.set_ylim(-0.55, len(species_order))

ax.xaxis.set_major_locator(
    MultipleLocator(5000000)
)

ax.xaxis.set_major_formatter(
    FuncFormatter(lambda x, _: f"{x/1e6:g}")
)

ax.set_xlabel(
    "Concatenated annotated scaffold extent (Mb)",
    fontsize=11,
    labelpad=10
)

ax.tick_params(axis="y", length=0, pad=8)

for side in ["top", "right", "left"]:
    ax.spines[side].set_visible(False)

fig.suptitle(
    "Comparative genome macrosynteny",
    fontsize=22,
    fontweight="bold",
    y=0.985
)

fig.text(
    0.55, 0.966,
    "Bipolaris sorokiniana",
    fontsize=16,
    fontstyle="italic",
    ha="center"
)

fig.text(
    0.55, 0.950,
    "Nine study isolates | ND90Pr_ref reference",
    fontsize=11,
    ha="center"
)

# Reference scaffold colour legend.

handles = []

for chrom in major_ref:

    handles.append(
        Rectangle(
            (0, 0), 1, 1,
            color=ref_colours[chrom],
            label=f"R{ref_rank[chrom]+1:02d}"
        )
    )

handles.append(
    Rectangle(
        (0, 0), 1, 1,
        color=GREY,
        label="Minor/unresolved"
    )
)

fig.legend(
    handles=handles,
    loc="lower center",
    bbox_to_anchor=(0.55, 0.025),
    ncol=9,
    fontsize=8,
    frameon=False
)

fig.subplots_adjust(
    left=0.16,
    right=0.98,
    top=0.925,
    bottom=0.085
)

# ==============================================
# EXPORT FIGURES AND REPRODUCIBLE DATA
# ==============================================

name = OUT / "ND90Pr_ref_9_Study_Isolates_Linear"

for ext in ["pdf", "svg", "png", "tiff"]:

    kwargs = {}

    if ext == "tiff":
        kwargs["pil_kwargs"] = {
            "compression": "tiff_lzw"
        }

    fig.savefig(
        str(name) + "." + ext,
        dpi=600 if ext == "tiff" else 300,
        facecolor="white",
        **kwargs
    )

    print("SAVED:", str(name) + "." + ext, flush=True)

plt.close(fig)


def write_table(filename, header, rows):

    with open(OUT / filename, "w", newline="") as f:

        writer = csv.writer(f, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


write_table(
    "linear_synteny_blocks.tsv",
    [
        "Upper_genome", "Lower_genome", "Block_ID",
        "Upper_scaffold", "Upper_start", "Upper_end",
        "Lower_scaffold", "Lower_start", "Lower_end",
        "Orientation", "Anchor_count"
    ],
    block_rows
)

write_table(
    "linear_scaffold_positions.tsv",
    [
        "Genome", "Scaffold", "Annotated_extent",
        "Plot_start", "Plot_end",
        "Dominant_reference_scaffold"
    ],
    track_rows
)

write_table(
    "reference_scaffold_mapping.tsv",
    [
        "Genome", "Scaffold", "Reference_scaffold",
        "Dominant_anchor_count", "Total_anchor_count",
        "Dominant_fraction"
    ],
    mapping_rows
)

write_table(
    "reference_scaffold_labels.tsv",
    ["Label", "Scaffold", "Annotated_extent"],
    [
        [f"R{ref_rank[c]+1:02d}", c, lengths[REF][c]]
        for c in major_ref
    ]
)

write_table(
    "genome_track_order.tsv",
    ["Track", "Genome", "Scaffold_count"],
    [
        [i+1, s, len(lengths[s])]
        for i, s in enumerate(species_order)
    ]
)

print("=" * 60)
print("REPRESENTATIVE GENOMES SYNTENY SUCCESSFUL")
print("Genome tracks:", len(species_order))
print("Adjacent comparisons:", len(species_order)-1)
print("Plotted blocks:", len(block_rows))
print("=" * 60)

