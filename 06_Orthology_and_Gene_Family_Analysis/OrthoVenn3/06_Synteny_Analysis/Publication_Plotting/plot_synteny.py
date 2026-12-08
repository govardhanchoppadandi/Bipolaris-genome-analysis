#!/usr/bin/env python3

import re
import csv
import argparse
from pathlib import Path
from collections import defaultdict, Counter

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon, FancyArrow
from matplotlib.collections import PatchCollection
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

BASE = Path("/mnt/d/Bipolaris_genomes/Orthoven3")
TASK = "50c893c4c1534328b9d5ae20c16bf832"

RES = BASE / "result" / TASK
GFF = RES / "format_gff"
MC = RES / "mcscanx"

OUT = BASE / "final_results/06_Collinearity_and_Synteny"
MACRO = OUT / "03_Macrosynteny"
MICRO = OUT / "07_Microsynteny"

REF = "Bipsor_ND90Pr_ref"

parser = argparse.ArgumentParser()
parser.add_argument("--gene", default=None)
parser.add_argument("--flank", type=int, default=10)
parser.add_argument("--mode", choices=["all", "macro", "micro"],
                    default="all")
args = parser.parse_args()

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "axes.spines.top": False,
    "axes.spines.right": False
})

FORWARD = "#3288BD"
REVERSE = "#D6604D"
NEUTRAL = "#D5D9DE"
TARGET = "#E69F00"

for folder in [
    MACRO / "Pairwise",
    MACRO / "All_29_Genomes",
    MACRO / "Plot_Data",
    MICRO / "Core_Orthologs",
    MICRO / "Plot_Data"
]:
    folder.mkdir(parents=True, exist_ok=True)


def short(name):
    return name.replace("Bipsor_", "", 1)


def save_figure(fig, path):
    for ext in ["pdf", "svg", "png", "tiff"]:
        dpi = 600 if ext == "tiff" else 300
        fig.savefig(
            str(path) + "." + ext,
            dpi=dpi,
            bbox_inches="tight",
            facecolor="white"
        )
    plt.close(fig)
    print("SAVED:", path, flush=True)


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


# ==================================================
# 1. READ EXISTING GENE COORDINATES
# ==================================================

genes = {}
scaffolds = defaultdict(dict)
neighbours = defaultdict(list)
species_genes = defaultdict(list)

for path in sorted(GFF.glob("*.gff3")):

    if path.stem == "all":
        continue

    species = path.stem

    with open(path) as handle:
        for line in handle:

            if not line.strip() or line.startswith("#"):
                continue

            chrom, gene, start, end, strand = (
                line.rstrip("\n").split("\t")[:5]
            )

            start, end = int(start), int(end)

            assert gene.startswith(species + "|"), gene
            assert chrom.startswith(species + "|"), chrom
            assert gene not in genes, gene
            assert 1 <= start <= end, gene
            assert strand in ("+", "-"), gene

            genes[gene] = (
                species, chrom, start, end, strand
            )

            scaffolds[species][chrom] = max(
                scaffolds[species].get(chrom, 0), end
            )

            neighbours[chrom].append(gene)
            species_genes[species].append(gene)

for chrom in neighbours:
    neighbours[chrom].sort(
        key=lambda g: (genes[g][2], genes[g][3])
    )

gene_index = {
    gene: i
    for chrom, ids in neighbours.items()
    for i, gene in enumerate(ids)
}

species_list = sorted(scaffolds)

assert len(species_list) == 29
assert len(genes) == 308532
assert REF in species_list

queries = [s for s in species_list if s != REF]

print("Genomes:", len(species_list), flush=True)
print("Genes:", len(genes), flush=True)
print("Reference:", REF, flush=True)


# ==================================================
# 2. READ MCSCANX COLLINEAR BLOCKS
# ==================================================

header_re = re.compile(
    r"^## Alignment (\d+):.*?N=(\d+)\s+"
    r"(\S+)&(\S+)\s+(plus|minus)"
)

anchor_re = re.compile(
    r"^\s*\d+\s*-\s*\d+:\s+(\S+)\s+(\S+)"
)


def pair_path(query):
    a, b = sorted([REF, query])
    return MC / f"{a}-vs-{b}.collinear"


def read_blocks(query):

    path = pair_path(query)
    assert path.is_file(), path

    block = None

    with open(path) as handle:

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

                a, b = m.groups()

                assert a in genes, a
                assert b in genes, b

                if genes[a][0] != REF:
                    a, b = b, a

                # Exclude within-genome anchors.
                if genes[a][0] == REF and genes[b][0] == query:
                    block["pairs"].append((a, b))
                else:
                    raise ValueError(
                        f"Unexpected anchor species: {a}, {b}"
                    )

    if block is not None:
        assert len(block["pairs"]) == block["n"]
        yield block


# ==================================================
# 3. FIGURE A: LINEAR MACROSYNTENY
# ==================================================

def natural_key(value):
    return [
        int(x) if x.isdigit() else x.lower()
        for x in re.split(r"(\d+)", value)
    ]


def scaffold_layout(species):

    lengths = scaffolds[species]

    ordered = sorted(
        lengths,
        key=natural_key
    )

    # Display gap only; not a biological sequence gap.
    gap = 30000
    offsets = {}
    position = 0

    for chrom in ordered:
        offsets[chrom] = position
        position += lengths[chrom] + gap

    return ordered, offsets, position - gap


def draw_track(ax, species, y, layout, labels=True):

    ordered, offsets, total = layout

    for chrom in ordered:

        length = scaffolds[species][chrom]

        ax.add_patch(Rectangle(
            (offsets[chrom], y - 0.055),
            length, 0.11,
            facecolor="#34495E",
            edgecolor="none",
            zorder=3
        ))

        if labels and length >= 1000000:

            ax.text(
                offsets[chrom] + length / 2,
                y + (0.10 if y > 0.5 else -0.10),
                chrom.split("|", 1)[1],
                rotation=55,
                fontsize=5,
                ha="center",
                va="bottom" if y > 0.5 else "top"
            )


def macro_panel(ax, query, blocks, detailed=True):

    ref_layout = scaffold_layout(REF)
    qry_layout = scaffold_layout(query)

    ro = ref_layout[1]
    qo = qry_layout[1]

    polygons = []
    colours = []
    rows = []

    for block in blocks:

        pairs = block["pairs"]

        rg = [genes[a] for a, b in pairs]
        qg = [genes[b] for a, b in pairs]

        rc = rg[0][1]
        qc = qg[0][1]

        assert all(g[1] == rc for g in rg)
        assert all(g[1] == qc for g in qg)

        rs = min(g[2] for g in rg)
        re_ = max(g[3] for g in rg)

        qs = min(g[2] for g in qg)
        qe = max(g[3] for g in qg)

        x1 = ro[rc] + rs - 1
        x2 = ro[rc] + re_

        x3 = qo[qc] + qs - 1
        x4 = qo[qc] + qe

        orientation = block["orientation"]

        if orientation == "minus":
            x3, x4 = x4, x3

        polygons.append(Polygon([
            (x1, 0.945),
            (x2, 0.945),
            (x4, 0.055),
            (x3, 0.055)
        ], closed=True))

        colours.append(
            FORWARD if orientation == "plus" else REVERSE
        )

        rows.append([
            REF, query, block["id"],
            rc, rs, re_,
            qc, qs, qe,
            orientation, block["n"]
        ])

    ax.add_collection(PatchCollection(
        polygons,
        facecolor=colours,
        edgecolor="none",
        alpha=0.30,
        zorder=1
    ))

    draw_track(ax, REF, 1, ref_layout, detailed)
    draw_track(ax, query, 0, qry_layout, detailed)

    maximum = max(ref_layout[2], qry_layout[2])

    ax.set_xlim(0, maximum * 1.01)
    ax.set_ylim(-0.45, 1.45)
    ax.set_yticks([0, 1])
    ax.set_yticklabels([short(query), short(REF)])
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.xaxis.set_major_formatter(
        plt.FuncFormatter(lambda x, _: f"{x / 1e6:g}")
    )

    ax.set_xlabel("Concatenated annotated extent (Mb)")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)

    ax.set_title(
        f"{short(REF)} vs {short(query)} | "
        f"{len(blocks):,} blocks",
        fontsize=9,
        loc="left"
    )

    return rows


legend = [
    Line2D([0], [0], color=FORWARD, lw=5,
           label="Forward collinearity"),
    Line2D([0], [0], color=REVERSE, lw=5,
           label="Reverse collinearity")
]


def make_macrosynteny():

    all_rows = []

    for i, query in enumerate(queries, 1):

        blocks = list(read_blocks(query))

        fig, ax = plt.subplots(figsize=(16, 4.5))

        rows = macro_panel(ax, query, blocks)
        all_rows.extend(rows)

        fig.legend(
            handles=legend,
            loc="upper center",
            ncol=2,
            frameon=False
        )

        fig.subplots_adjust(top=0.83)

        save_figure(
            fig,
            MACRO / "Pairwise" /
            f"{short(REF)}_vs_{short(query)}"
        )

        print(
            f"Macrosynteny: {i}/28 completed",
            flush=True
        )

    write_tsv(
        MACRO / "Plot_Data" / "macrosynteny_blocks.tsv",
        [
            "Reference", "Query", "Block_ID",
            "Reference_scaffold", "Reference_start",
            "Reference_end", "Query_scaffold",
            "Query_start", "Query_end",
            "Orientation", "Anchor_count"
        ],
        all_rows
    )

    # All 29 genomes represented as 28 independent
    # reference-based panels, avoiding false links
    # between unrelated adjacent query genomes.

    fig, axes = plt.subplots(
        7, 4, figsize=(20, 19)
    )

    for ax, query in zip(axes.flat, queries):

        macro_panel(
            ax, query,
            list(read_blocks(query)),
            detailed=False
        )

        ax.set_xlabel("")
        ax.tick_params(labelsize=6)

    fig.suptitle(
        "Reference-based macrosynteny of 29 "
        "Bipolaris sorokiniana genomes",
        fontsize=17,
        fontstyle="italic"
    )

    fig.legend(
        handles=legend,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.965),
        ncol=2,
        frameon=False
    )

    fig.supxlabel(
        "Concatenated annotated scaffold extent (Mb)"
    )

    fig.tight_layout(rect=[0, 0.025, 1, 0.94])

    save_figure(
        fig,
        MACRO / "All_29_Genomes" /
        "ND90Pr_ref_All29_Macrosynteny"
    )


# ==================================================
# 4. FIGURE E: GENE-LEVEL MICROSYNTENY
# ==================================================

def window(gene):

    chrom = genes[gene][1]
    ids = neighbours[chrom]
    i = gene_index[gene]

    return ids[
        max(0, i - args.flank):
        i + args.flank + 1
    ]


def choose_reference_gene():

    # Select from verified single-copy ortholog clusters.
    mcl = (
        BASE / "work" / TASK /
        "orthagogue/out.all.abc.I15"
    )

    core = set()

    with open(mcl) as handle:

        for line in handle:

            ids = line.split()

            if len(ids) != 29:
                continue

            if not all(g in genes for g in ids):
                continue

            if len({genes[g][0] for g in ids}) != 29:
                continue

            core.update(
                g for g in ids if genes[g][0] == REF
            )

    assert core, "No single-copy core reference genes"

    support = Counter()

    for query in queries:

        found = set()

        for block in read_blocks(query):
            found.update(
                a for a, b in block["pairs"]
                if a in core
            )

        support.update(found)

    eligible = [
        g for g in core
        if len(window(g)) == 2 * args.flank + 1
    ]

    assert eligible

    target = sorted(
        eligible,
        key=lambda g: (-support[g], g)
    )[0]

    print(
        "Automatically selected core gene:", target,
        "Supported query genomes:", support[target],
        flush=True
    )

    return target


def make_microsynteny():

    target = args.gene

    if target is None:
        target = choose_reference_gene()

    elif "|" not in target:
        target = REF + "|" + target

    assert target in genes, target
    assert genes[target][0] == REF

    ref_window = window(target)

    cmap = plt.get_cmap("tab20")

    gene_colours = {
        g: cmap(i % 20)
        for i, g in enumerate(ref_window)
    }

    gene_colours[target] = TARGET

    rows = []
    tracks = [(REF, target, {}, False)]
    missing = []

    for query in queries:

        hits = defaultdict(set)
        candidates = defaultdict(set)

        for block in read_blocks(query):

            for a, b in block["pairs"]:

                if a in gene_colours:
                    hits[b].add(a)

                if a == target:
                    candidates[b].add(block["orientation"])

        # Do not silently select ambiguous paralogs.
        if len(candidates) != 1:

            missing.append([
                query,
                "No collinear anchor"
                if not candidates
                else "Multiple candidate anchors",
                ";".join(sorted(candidates))
            ])

            continue

        query_target = next(iter(candidates))

        # Normalize display to target-gene strand.
        flip = (
            genes[target][4] != genes[query_target][4]
        )

        tracks.append(
            (query, query_target, hits, flip)
        )

    fig, ax = plt.subplots(
        figsize=(16, max(5, len(tracks) * 0.47 + 2))
    )

    xmin, xmax = 0, 0

    for index, (species, focal, hits, flip) in enumerate(tracks):

        y = len(tracks) - index - 1
        ids = window(focal)

        centre = (
            genes[focal][2] + genes[focal][3]
        ) / 2

        for gene in ids:

            sp, chrom, start, end, strand = genes[gene]

            left = start - centre
            right = end - centre

            if flip:
                left, right = -right, -left
                strand = "+" if strand == "-" else "-"

            if species == REF:
                homolog = gene

            else:
                matches = hits.get(gene, set())

                homolog = (
                    next(iter(matches))
                    if len(matches) == 1 else ""
                )

            colour = gene_colours.get(homolog, NEUTRAL)

            if gene == focal:
                colour = TARGET

            length = right - left + 1

            x = left if strand == "+" else right
            dx = length if strand == "+" else -length

            ax.add_patch(FancyArrow(
                x, y, dx, 0,
                width=0.24,
                head_width=0.42,
                head_length=min(length * 0.35, 500),
                length_includes_head=True,
                facecolor=colour,
                edgecolor="#444444",
                linewidth=0.3
            ))

            xmin = min(xmin, left)
            xmax = max(xmax, right)

            rows.append([
                species, focal, gene, chrom,
                start, end, genes[gene][4],
                left, right, strand,
                homolog, int(gene == focal),
                int(flip)
            ])

        ax.plot(
            [min(r[7] for r in rows if r[0] == species),
             max(r[8] for r in rows if r[0] == species)],
            [y, y],
            color="#777777",
            lw=0.6,
            zorder=0
        )

    ax.axvline(
        0, color="#999999",
        linestyle="--", linewidth=0.7, zorder=0
    )

    ax.set_yticks(
        list(range(len(tracks) - 1, -1, -1))
    )

    ax.set_yticklabels(
        [short(t[0]) for t in tracks]
    )

    margin = max((xmax - xmin) * 0.025, 500)

    ax.set_xlim(xmin - margin, xmax + margin)
    ax.set_ylim(-0.7, len(tracks) - 0.3)

    ax.xaxis.set_major_formatter(
        plt.FuncFormatter(lambda x, _: f"{x / 1000:g}")
    )

    ax.set_xlabel("Distance from focal gene midpoint (kb)")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)

    ax.set_title(
        f"Microsynteny of {target.split('|', 1)[1]}\n"
        f"{len(tracks)}/29 genomes with unambiguous "
        f"collinear anchors | ±{args.flank} genes",
        fontsize=13
    )

    ax.legend(
        handles=[
            Rectangle((0, 0), 1, 1, color=TARGET,
                      label="Focal gene"),
            Rectangle((0, 0), 1, 1, color=NEUTRAL,
                      label="Unresolved local anchor")
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, -0.06),
        ncol=2,
        frameon=False
    )

    fig.tight_layout()

    safe = re.sub(r"[^A-Za-z0-9_.-]", "_", target)

    save_figure(
        fig,
        MICRO / "Core_Orthologs" /
        f"Microsynteny_{safe}"
    )

    write_tsv(
        MICRO / "Plot_Data" /
        f"{safe}_gene_neighbourhoods.tsv",
        [
            "Genome", "Focal_gene", "Gene", "Scaffold",
            "Start", "End", "Original_strand",
            "Plot_start", "Plot_end", "Plot_strand",
            "Reference_anchor", "Is_focal_gene",
            "Display_reversed"
        ],
        rows
    )

    write_tsv(
        MICRO / "Plot_Data" /
        f"{safe}_unresolved_genomes.tsv",
        ["Genome", "Reason", "Candidate_genes"],
        missing
    )

    print("Microsynteny genomes:", len(tracks), flush=True)
    print("Unresolved genomes:", len(missing), flush=True)


# ==================================================
# 5. RUN SELECTED FIGURES
# ==================================================

if args.mode in ("all", "macro"):
    make_macrosynteny()

if args.mode in ("all", "micro"):
    make_microsynteny()

print("=" * 60, flush=True)
print("SYNTENY FIGURE GENERATION SUCCESSFUL", flush=True)
print("=" * 60, flush=True)

