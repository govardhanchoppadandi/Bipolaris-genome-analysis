import os
import re
import csv
import math
import shutil
import itertools
from pathlib import Path
from collections import Counter

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch
from matplotlib.path import Path as MPath
from matplotlib.ticker import StrMethodFormatter
from Bio import Phylo

OUT = Path(os.environ["OUT"])
RES = Path(os.environ["RES"])
FAST = Path(os.environ["FAST"])

FIG = OUT / "09_figures/Publication"
DATA = OUT / "09_figures/Source_Data"

FIG.mkdir(parents=True, exist_ok=True)
DATA.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 12,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.facecolor": "white"
})

CATS = [
    "Core", "Soft_core", "Shell",
    "Cloud", "Isolate_specific"
]

LABELS = [
    "Core", "Soft-core", "Shell",
    "Cloud", "Isolate-specific"
]

COLORS = [
    "#287D72", "#8BB9A5", "#E9BD60",
    "#D77C50", "#8565A6"
]

def save(fig, name):
    for ext in ["pdf", "svg", "png"]:
        fig.savefig(
            FIG / f"{name}.{ext}",
            dpi=600,
            bbox_inches="tight",
            pad_inches=0.15
        )
    plt.close(fig)
    print(name, "COMPLETE", flush=True)

def read(rel):
    return pd.read_csv(OUT / rel, sep="\t")

def short(name):
    name = name.removeprefix("Bipsor_")
    if "Shoemaker" in name:
        return "Sacc. Shoemaker"
    return name

def source_copy(rel):
    p = OUT / rel
    shutil.copy2(p, DATA / p.name)

per = read("02_pan_proteome/Per_Genome_Statistics.tsv")
pan = read("02_pan_proteome/Pan_Proteome_Summary.tsv")
acc = read("07_accumulation_curves/Pan_Core_Accumulation.tsv")

taxa = per["Genome"].tolist()

assert len(taxa) == len(set(taxa)) == 29
assert pan["Orthogroups"].sum() == 13832
assert pan["Proteins"].sum() == 305585
assert int(acc.iloc[-1]["Pan_mean"]) == 13832
assert int(acc.iloc[-1]["Core_mean"]) == 6314

# =====================================
# FIGURE 1: PHYLOGENOMIC RELATIONSHIPS
# =====================================

print("Generating Figure 1", flush=True)

ref = FAST / "04_final/Bipolaris28_Best_ML.nwk"

support = pd.read_csv(
    FAST / "06_support_comparison/Branch_Support_Comparison.tsv",
    sep="\t"
)

tree = Phylo.read(ref, "newick")
alltax = frozenset(t.name for t in tree.get_terminals())

assert len(alltax) == 28
assert set(taxa) - alltax == {"Bipsor_ND90Pr.ref"}

def splitkey(a):
    a = frozenset(a)
    b = alltax - a
    return min(
        tuple(sorted(a)),
        tuple(sorted(b)),
        key=lambda x: (len(x), x)
    )

lookup = {
    splitkey(r.Taxa.split(",")): r
    for r in support.itertuples()
}

assert len(lookup) == 25

tree.ladderize()

tips = tree.get_terminals()
ys = {t: i for i, t in enumerate(tips)}
xs = tree.depths()

def assign_y(clade):
    if clade.is_terminal():
        return ys[clade]
    children = [assign_y(c) for c in clade.clades]
    ys[clade] = (min(children) + max(children)) / 2
    return ys[clade]

assign_y(tree.root)

fig, ax = plt.subplots(figsize=(14, 12))
maxx = max(xs.values())
seen = set()

for parent in tree.find_clades(order="preorder"):
    if not parent.clades:
        continue

    child_y = [ys[c] for c in parent.clades]

    ax.plot(
        [xs[parent], xs[parent]],
        [min(child_y), max(child_y)],
        color="#333333", lw=0.9
    )

    for child in parent.clades:

        x1, x2 = xs[parent], xs[child]
        y = ys[child]

        color = "#333333"
        row = None

        if not child.is_terminal():
            key = splitkey(
                t.name for t in child.get_terminals()
            )
            row = lookup.get(key)

            if row is not None and row.FBP163 < 70:
                color = "#B64B43"

        ax.plot([x1, x2], [y, y],
                color=color, lw=1.1)

        if row is not None and key not in seen:
            seen.add(key)
            label = (
                f"{row.FBP163:.0f}/"
                f"{row.SH:.0f}/"
                f"{row.EBG:.0f}"
            )

            ax.annotate(
                label, ((x1+x2)/2, y),
                xytext=(0, 4),
                textcoords="offset points",
                ha="center", fontsize=6.5,
                color=color
            )

for tip in tips:
    label = short(tip.name)

    if tip.name == "Bipsor_ND90Pr":
        label += " (+ ND90Pr.ref)"

    ax.text(
        xs[tip] + maxx*0.012,
        ys[tip], label,
        va="center", fontsize=10
    )

assert len(seen) == 25

ax.set_ylim(len(tips)+0.5, -1)
ax.set_xlim(-maxx*0.03, maxx*1.65)
ax.set_yticks([])
ax.set_xlabel("Substitutions per site")

ax.set_title(
    "Phylogenomic relationships of Bipolaris isolates",
    loc="left", fontweight="bold"
)

ax.text(
    0, -0.08,
    "Branch labels: FBP (163 replicates) / SH / EBG. "
    "Red: FBP <70%.",
    transform=ax.transAxes, fontsize=9
)

ax.text(
    0, -0.12,
    "Unrooted topology displayed as a rectangular tree. "
    "Conventional bootstrap convergence was not achieved.",
    transform=ax.transAxes, fontsize=9
)

ax.text(
    0, -0.16,
    "4,997 orthogroups; 28 independent taxa; "
    "2,449,500 effective sites; WAG+FC+I+R3.",
    transform=ax.transAxes, fontsize=9
)

save(fig, "Figure_1_Phylogenomics")

shutil.copy2(ref, DATA / ref.name)

support["TBE163_percent"] = support["TBE163"] * 100

support.to_csv(
    DATA / "Branch_Support_Comparison.tsv",
    sep="\t", index=False
)

# =====================================
# FIGURE 2: PAN-PROTEOME
# =====================================

print("Generating Figure 2", flush=True)

pan = pan.set_index("Category").loc[CATS]

fig, axes = plt.subplots(
    1, 2, figsize=(13, 5.5),
    gridspec_kw={"width_ratios": [1, 1.4]}
)

ax = axes[0]

values = pan["Orthogroups"].to_numpy()

ax.pie(
    values,
    colors=COLORS,
    startangle=90,
    counterclock=False,
    wedgeprops={
        "width": 0.36,
        "edgecolor": "white"
    }
)

ax.text(
    0, 0.08, "13,832",
    ha="center", va="center",
    fontsize=21, fontweight="bold"
)

ax.text(
    0, -0.14, "Orthogroups",
    ha="center", fontsize=10
)

legend = [
    f"{label}: {n:,} ({n/values.sum():.1%})"
    for label, n in zip(LABELS, values)
]

ax.legend(
    legend, loc="lower center",
    bbox_to_anchor=(0.5, -0.28),
    frameon=False, fontsize=9
)

ax.set_title(
    "A  Pan-proteome composition",
    loc="left", fontweight="bold"
)

ax = axes[1]
x = acc["Genomes"].to_numpy()

for prefix, color, label in [
    ("Pan", "#D77C50", "Pan-proteome"),
    ("Core", "#287D72", "Core proteome")
]:
    ax.plot(
        x, acc[f"{prefix}_mean"].to_numpy(),
        color=color, lw=2.2, label=label
    )

    ax.fill_between(
        x,
        acc[f"{prefix}_P2.5"].to_numpy(),
        acc[f"{prefix}_P97.5"].to_numpy(),
        color=color, alpha=0.17
    )

ax.set_xlabel("Number of genomes")
ax.set_ylabel("Number of orthogroups")
ax.set_xlim(1, 29)
ax.set_xticks([1, 5, 10, 15, 20, 25, 29])

ax.yaxis.set_major_formatter(
    StrMethodFormatter("{x:,.0f}")
)

ax.legend(frameon=False)
ax.set_title(
    "B  Pan/core accumulation",
    loc="left", fontweight="bold"
)

ax.text(
    0, -0.19,
    "1,000 permutations; shaded areas: "
    "2.5th–97.5th percentiles.",
    transform=ax.transAxes, fontsize=9
)

fig.tight_layout(w_pad=3)

save(fig, "Figure_2_Pan_Proteome")

source_copy("02_pan_proteome/Pan_Proteome_Summary.tsv")
source_copy("07_accumulation_curves/Pan_Core_Accumulation.tsv")

# =====================================
# FIGURE 3: ORTHOGROUP DISTRIBUTION
# =====================================

print("Generating Figure 3", flush=True)

order = [t.name for t in tips]

idx = order.index("Bipsor_ND90Pr")
order.insert(idx+1, "Bipsor_ND90Pr.ref")

assert set(order) == set(taxa)

matrix = read(
    "04_pairwise_comparisons/Shared_Orthogroups.tsv"
).set_index("Genome")

matrix = matrix.loc[order, order]

assert np.array_equal(matrix.values, matrix.values.T)

p = per.set_index("Genome").loc[order]

assert np.array_equal(
    np.diag(matrix.values),
    p["Orthogroups_present"].values
)

assert np.array_equal(
    p[CATS].sum(axis=1).values,
    p["Orthogroups_present"].values
)

fig, axes = plt.subplots(
    1, 2, figsize=(17, 11),
    gridspec_kw={"width_ratios": [1.2, 1]}
)

ax = axes[0]

im = ax.imshow(
    matrix.values,
    cmap="YlGnBu",
    aspect="equal"
)

labels = [short(t) for t in order]

ax.set_xticks(range(29))
ax.set_yticks(range(29))

ax.set_xticklabels(
    labels, rotation=90, fontsize=7
)
ax.set_yticklabels(labels, fontsize=8)

fig.colorbar(
    im, ax=ax, fraction=0.045,
    pad=0.025, label="Shared orthogroups"
)

ax.set_title(
    "A  Shared orthogroups",
    loc="left", fontweight="bold"
)

ax = axes[1]

left = np.zeros(29)

for cat, label, color in zip(
    CATS, LABELS, COLORS
):
    v = p[cat].to_numpy()

    ax.barh(
        range(29), v, left=left,
        color=color, height=0.8,
        label=label
    )

    left += v

ax.set_yticks(range(29))
ax.set_yticklabels(labels, fontsize=8)
ax.invert_yaxis()

ax.set_xlabel("Orthogroups present")

ax.xaxis.set_major_formatter(
    StrMethodFormatter("{x:,.0f}")
)

ax.legend(
    loc="upper center",
    bbox_to_anchor=(0.5, -0.07),
    ncol=3, frameon=False, fontsize=8
)

ax.set_title(
    "B  Orthogroup composition per isolate",
    loc="left", fontweight="bold"
)

fig.tight_layout(w_pad=3)

save(fig, "Figure_3_Orthogroup_Distribution")

matrix.to_csv(
    DATA / "Shared_Orthogroups_Plot_Order.tsv",
    sep="\t"
)

p.to_csv(
    DATA / "Per_Genome_Plot_Order.tsv",
    sep="\t"
)

# =====================================
# FIGURE 4: DUPLICATION RELATIONSHIPS
# =====================================

print("Generating Figure 4", flush=True)

dup = pd.read_csv(
    RES / "Gene_Duplication_Events/Duplications.tsv",
    sep="\t"
)

audit = read(
    "06_orthofinder_extended_audit/Duplication_Event_Audit.tsv"
)

assert len(dup) == len(audit) == 4853
assert audit["Status"].eq("MEMBERSHIP_PASS").all()

assert audit["Source_line"].tolist() == list(
    range(2, len(dup)+2)
)

assert audit["Orthogroup"].tolist() == \
       dup["Orthogroup"].tolist()

aliases = {}

for t in taxa:
    for alias in {t, t.replace(".", "_")}:
        assert alias not in aliases or aliases[alias] == t
        aliases[alias] = t

prefixes = sorted(
    aliases, key=len, reverse=True
)

def resolve(gene):
    for prefix in prefixes:
        if gene.startswith(prefix + "_"):
            return aliases[prefix]
    raise ValueError(
        f"Unresolved duplication label: {gene}"
    )

def parse_side(text):
    return {
        resolve(g.strip())
        for g in str(text).split(",")
        if g.strip()
    }

all_pairs = Counter()
high_pairs = Counter()

all_events = Counter()
high_events = Counter()

event_rows = []

for i, row in dup.iterrows():

    a = parse_side(row["Genes 1"])
    b = parse_side(row["Genes 2"])

    assert a and b

    s = float(row["Support"])
    assert 0 <= s <= 1

    high = s >= 0.98

    # Count each unordered isolate pair once
    # per duplication event, not every gene pair.

    pairs = {
        tuple(sorted((x, y)))
        for x in a for y in b
    }

    for pair in pairs:
        all_pairs[pair] += 1
        if high:
            high_pairs[pair] += 1

    for taxon in a | b:
        all_events[taxon] += 1
        if high:
            high_events[taxon] += 1

    event_rows.append({
        "Source_line": i+2,
        "Orthogroup": row["Orthogroup"],
        "Support": s,
        "Type": row["Type"],
        "Isolates_involved": len(a | b),
        "Unique_isolate_pairs": len(pairs),
        "High_support": high
    })

assert (dup["Support"] >= 0.98).sum() == 2316

pd.DataFrame(event_rows).to_csv(
    DATA / "Duplication_Event_Source_Data.tsv",
    sep="\t", index=False
)

pair_rows = []

for a, b in sorted(all_pairs):
    pair_rows.append({
        "Isolate_1": a,
        "Isolate_2": b,
        "All_events": all_pairs[a,b],
        "High_support_events": high_pairs[a,b]
    })

pd.DataFrame(pair_rows).to_csv(
    DATA / "Duplication_Isolate_Pairs.tsv",
    sep="\t", index=False
)

counts = pd.DataFrame({
    "Genome": order,
    "All_events": [all_events[t] for t in order],
    "High_support_events": [
        high_events[t] for t in order
    ]
})

counts.to_csv(
    DATA / "Duplication_Per_Isolate.tsv",
    sep="\t", index=False
)

palette = plt.get_cmap("tab20")
tax_colors = {
    t: palette(i % 20)
    for i, t in enumerate(order)
}

theta = {
    t: np.pi/2 - 2*np.pi*i/29
    for i, t in enumerate(order)
}

def xy(angle, radius):
    return np.array([
        radius*np.cos(angle),
        radius*np.sin(angle)
    ])

max_pair = max(all_pairs.values())
max_event = max(all_events.values())

def circular(ax, pairs, events, title):

    ax.set_aspect("equal")
    ax.axis("off")

    for (a,b), n in sorted(
        pairs.items(), key=lambda x: x[1]
    ):

        if a == b:
            continue

        p1 = xy(theta[a], 0.96)
        p2 = xy(theta[b], 0.96)

        path = MPath(
            [p1, p1*0.15, p2*0.15, p2],
            [
                MPath.MOVETO,
                MPath.CURVE4,
                MPath.CURVE4,
                MPath.CURVE4
            ]
        )

        width = 0.15 + 3.2*n/max_pair

        ax.add_patch(PathPatch(
            path, facecolor="none",
            edgecolor=tax_colors[a],
            lw=width, alpha=0.25
        ))

    half = np.pi/29*0.82

    for t in order:

        a = theta[t]
        angles = np.linspace(
            a-half, a+half, 35
        )

        ax.plot(
            np.cos(angles),
            np.sin(angles),
            color=tax_colors[t],
            lw=6, solid_capstyle="butt"
        )

        # Outer radial histogram:
        # number of events involving isolate.

        height = 0.28*events[t]/max_event

        ax.fill(
            np.r_[
                1.07*np.cos(angles),
                (1.07+height)*np.cos(angles[::-1])
            ],
            np.r_[
                1.07*np.sin(angles),
                (1.07+height)*np.sin(angles[::-1])
            ],
            color=tax_colors[t],
            alpha=0.85
        )

        # Inner track: within-isolate events.
        within = pairs[t,t]

        inner_width = 0.5 + 5*within/max_pair

        if within:
            ax.plot(
                0.88*np.cos(angles),
                0.88*np.sin(angles),
                color=tax_colors[t],
                lw=inner_width
            )

        tx, ty = xy(a, 1.43)

        rot = np.degrees(a)
        align = "left"

        if np.cos(a) < 0:
            rot += 180
            align = "right"

        ax.text(
            tx, ty, short(t),
            rotation=rot,
            rotation_mode="anchor",
            ha=align, va="center",
            fontsize=7
        )

    ax.set_xlim(-1.85, 1.85)
    ax.set_ylim(-1.85, 1.85)

    ax.set_title(
        title, loc="left",
        fontweight="bold"
    )

fig, axes = plt.subplots(
    1, 2, figsize=(18, 9)
)

circular(
    axes[0], all_pairs, all_events,
    "A  All duplication events (4,853)"
)

circular(
    axes[1], high_pairs, high_events,
    "B  Support >=0.98 (2,316 events)"
)

fig.text(
    0.5, 0.035,
    "Link width: number of shared duplication-associated "
    "events per isolate pair. Outer bars: events per isolate. "
    "Inner arcs: within-isolate relationships.",
    ha="center", fontsize=9
)

fig.text(
    0.5, 0.01,
    "Membership-audited OrthoFinder predictions; "
    "not genomic coordinates or validated synteny.",
    ha="center", fontsize=9
)

save(fig, "Figure_4AB_Duplication_Circos")

fig, ax = plt.subplots(figsize=(9, 10))

y = np.arange(29)

ax.barh(
    y, counts["All_events"],
    color="#C9D5DF",
    label="All events"
)

ax.barh(
    y, counts["High_support_events"],
    color="#287D72",
    label="Support >=0.98"
)

ax.set_yticks(y)
ax.set_yticklabels(labels, fontsize=9)
ax.invert_yaxis()

ax.set_xlabel(
    "Duplication events involving each isolate"
)

ax.legend(frameon=False)

ax.set_title(
    "C  Duplication-associated event distribution",
    loc="left", fontweight="bold"
)

save(fig, "Figure_4C_Duplication_Distribution")

print("\nALL PUBLICATION FIGURES COMPLETE")
print("Figures:", FIG)
print("Source data:", DATA)
