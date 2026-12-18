import os
import csv
import math
import copy
import hashlib
import shutil
import subprocess
from pathlib import Path
from collections import Counter

from Bio import Phylo
from Bio.Phylo.Newick import Clade

OUT = Path(os.environ["OUT"])
PHY = Path(os.environ["PHY"])
REF = Path(os.environ["REF"])
FAST = Path(os.environ["FAST"])
GCF = Path(os.environ["GCF"])
RUN = Path(os.environ["RUN"])

source_files = set()


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha256(path):
    h = hashlib.sha256()

    with path.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)

    return h.hexdigest()


def register(path):
    require(path.is_file(), f"Missing file: {path}")
    require(path.stat().st_size > 0, f"Empty file: {path}")
    source_files.add(path)
    return path


def write_tsv(path, header, rows):
    with path.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header)
        w.writerows(rows)


reference_tree = Phylo.read(register(REF), "newick")

names = sorted(t.name for t in reference_tree.get_terminals())

require(len(names) == len(set(names)) == 28,
        "Invalid reference taxa")

taxa = frozenset(names)
N = len(taxa)

bits = {name: 1 << i for i, name in enumerate(names)}
full_mask = (1 << N) - 1


def canonical(side):
    side = frozenset(side)
    other = taxa - side

    return min(
        (side, other),
        key=lambda s: (len(s), tuple(sorted(s)))
    )


def edge_key(clade):
    return canonical(
        t.name for t in clade.get_terminals()
    )


def validate_taxa(tree):
    labels = [t.name for t in tree.get_terminals()]

    require(
        len(labels) == N and set(labels) == taxa,
        "Taxon mismatch or duplicate labels"
    )


def splits(tree, include_terminal=False):
    validate_taxa(tree)

    result = set()

    for clade in tree.find_clades():
        key = edge_key(clade)

        if not key:
            continue

        if len(key) == 1 and not include_terminal:
            continue

        result.add(key)

    return result


def mask(side):
    return sum(bits[x] for x in side)


reference = sorted(
    splits(reference_tree),
    key=lambda s: (len(s), tuple(sorted(s)))
)

require(len(reference) == 25,
        "Unexpected reference split count")

reference_set = set(reference)


# ====================================================
# 1. VALIDATE ALL EXISTING BOOTSTRAP TREES
# ====================================================

print("===== VALIDATE 1000 BOOTSTRAP TREES =====")

bootstrap_splits = []
combined = RUN / "Validated_1000_Bootstrap_Trees.nwk"
batch_rows = []

with combined.open("w") as dest:

    for i in range(1, 21):

        batch = f"Bootstrap_{i:03d}"

        path = register(
            PHY / "01_bootstrap_batches" /
            f"{batch}.raxml.bootstraps"
        )

        marker = register(
            OUT / "11_checkpoints" /
            f"{batch}_PASS.txt"
        )

        trees = list(Phylo.parse(path, "newick"))

        require(len(trees) == 50,
                f"Invalid bootstrap count: {batch}")

        for tree in trees:

            edges = splits(
                tree,
                include_terminal=True
            )

            require(len(edges) == 53,
                    f"Unexpected tree resolution: {batch}")

            bootstrap_splits.append(edges)

        dest.write(path.read_text().strip() + "\n")

        batch_rows.append(
            [batch, 50, sha256(path), "PASS"]
        )

        print(f"{batch}: 50 trees PASS")

require(len(bootstrap_splits) == 1000,
        "Bootstrap count is not 1000")

write_tsv(
    RUN / "Bootstrap_Batch_Validation.tsv",
    ["Batch", "Trees", "SHA256", "Status"],
    batch_rows
)

print("Total validated bootstrap trees: 1000")


# ====================================================
# 2. EXACT FBP AND TBE CALCULATION
# ====================================================

print("===== INDEPENDENT FBP AND TBE =====")

expected_fbp = {}
expected_tbe = {}

bootstrap_masks = [
    [mask(edge) for edge in edges]
    for edges in bootstrap_splits
]

for key in reference:

    p = len(key)

    exact_matches = sum(
        key in edges for edges in bootstrap_splits
    )

    expected_fbp[key] = 100 * exact_matches / 1000

    # Implementation 1: set symmetric differences.

    transfer_a = sum(
        min(
            min(
                len(key.symmetric_difference(edge)),
                N - len(key.symmetric_difference(edge))
            )
            for edge in edges
        )
        for edges in bootstrap_splits
    )

    # Implementation 2: integer bit masks and XOR.

    r = mask(key)

    transfer_b = sum(
        min(
            min(
                (r ^ b).bit_count(),
                (r ^ (full_mask ^ b)).bit_count()
            )
            for b in edges
        )
        for edges in bootstrap_masks
    )

    require(
        transfer_a == transfer_b,
        "Independent transfer calculations disagree"
    )

    tbe = 100 * (
        1 - transfer_a / (1000 * (p - 1))
    )

    require(
        expected_fbp[key] - 1e-9 <= tbe <= 100 + 1e-9,
        "Invalid TBE relative to FBP"
    )

    if p == 2:
        require(
            abs(tbe - expected_fbp[key]) <= 1e-9,
            "Two-taxon split identity failed"
        )

    expected_tbe[key] = tbe

print("Exact FBP calculation: PASS")
print("Two TBE distance implementations agree: PASS")
print("TBE mathematical consistency: PASS")


# ====================================================
# 3. READ AND VALIDATE SAVED SUPPORT TREES
# ====================================================

def read_support(path):

    tree = Phylo.read(register(path), "newick")

    require(
        splits(tree) == reference_set,
        f"Support topology mismatch: {path}"
    )

    result = {}

    for clade in tree.get_nonterminals():

        key = edge_key(clade)

        if len(key) < 2:
            continue

        value = clade.confidence

        if value is None and clade.name:
            value = float(clade.name)

        require(
            value is not None and math.isfinite(value),
            f"Missing or invalid support: {path}"
        )

        if key in result:
            require(
                result[key] == value,
                "Conflicting duplicate split labels"
            )

        result[key] = float(value)

    require(
        set(result) == reference_set,
        f"Incomplete support values: {path}"
    )

    return result


def find_one(pattern):

    paths = sorted(
        (PHY / "04_support").glob(pattern)
    )

    require(
        len(paths) == 1,
        f"Expected exactly one file for {pattern}: {paths}"
    )

    return paths[0]


def assess_scale(values, expected):

    errors = {
        factor: max(
            abs(values[k] * factor - expected[k])
            for k in reference
        )
        for factor in (1, 100)
    }

    factor = min(errors, key=errors.get)

    return factor, errors[factor]


fbp_file = find_one(
    "Bipolaris_FBP1000.raxml.support*"
)

fbp_saved = read_support(fbp_file)

factor, error = assess_scale(
    fbp_saved, expected_fbp
)

require(error <= 0.51,
        f"FBP numerical mismatch: {error}")

print("Saved FBP verification: PASS")
print("Maximum FBP difference:", error)


# ====================================================
# 4. RECOMPUTE TBE WITHOUT NEW TREE SEARCHES
# ====================================================

print("===== RECOMPUTE TBE SUPPORT =====")

tbe_candidates = {
    "Original_RAxML": find_one(
        "Bipolaris_TBE1000.raxml.support*"
    )
}


def execute(command, logfile):

    with logfile.open("w") as log:

        proc = subprocess.run(
            command,
            stdout=log,
            stderr=subprocess.STDOUT
        )

    print(logfile.read_text())

    return proc.returncode


raxml_prefix = RUN / "TBE_Recomputed_RAxML"

rc = execute(
    [
        "raxml-ng",
        "--support",
        "--tree", str(REF),
        "--bs-trees", str(combined),
        "--bs-metric", "tbe",
        "--threads", "4",
        "--seed", "900005",
        "--prefix", str(raxml_prefix)
    ],
    RUN / "RAxML_TBE_Execution.log"
)

raxml_result = Path(
    str(raxml_prefix) + ".raxml.supportTBE"
)

if rc == 0 and raxml_result.is_file():
    tbe_candidates["Recomputed_RAxML"] = raxml_result


# IQ-TREE cross-check using existing replicate trees.
# This does not initiate ML or bootstrap searches.

iq_prefix = RUN / "TBE_IQTree_Check"

rc = execute(
    [
        "iqtree3",
        "-t", str(combined),
        "-sup", str(REF),
        "--tbe",
        "-T", "4",
        "--seed", "900006",
        "--prefix", str(iq_prefix)
    ],
    RUN / "IQTree_TBE_Execution.log"
)

iq_result = Path(str(iq_prefix) + ".suptree")

if rc == 0 and iq_result.is_file():
    tbe_candidates["IQTree"] = iq_result


audit = []
candidate_values = {}
accepted = []

for method, path in tbe_candidates.items():

    try:

        raw = read_support(path)

        factor, error = assess_scale(
            raw, expected_tbe
        )

        status = (
            "MATCH" if error <= 0.51
            else "DISAGREEMENT"
        )

        candidate_values[method] = {
            k: raw[k] * factor for k in reference
        }

        audit.append(
            [method, factor, error, status]
        )

        print(method, factor, error, status)

        if status == "MATCH":
            accepted.append(method)

    except Exception as exc:

        audit.append(
            [method, "", "", f"ERROR: {exc}"]
        )

write_tsv(
    RUN / "TBE_Software_Audit.tsv",
    ["Method", "Scale_multiplier",
     "Maximum_difference_percentage_points", "Status"],
    audit
)

write_tsv(
    RUN / "TBE_Branch_Cross_Validation.tsv",
    [
        "Bipartition",
        "Exact_FBP",
        "Independent_TBE"
    ] + list(candidate_values),
    [
        [
            ",".join(sorted(k)),
            expected_fbp[k],
            expected_tbe[k]
        ] + [
            candidate_values[m][k]
            for m in candidate_values
        ]
        for k in reference
    ]
)

if accepted:

    tbe_status = (
        "Independent formula matches: "
        + ", ".join(accepted)
    )

else:

    tbe_status = (
        "TBE calculated independently using the published "
        "transfer-distance formula. Software disagreement "
        "remains unresolved; original software values excluded."
    )

print("TBE provenance:", tbe_status)

(RUN / "TBE_Provenance.txt").write_text(
    tbe_status + "\n"
)


# ====================================================
# 5. VALIDATE SH-aLRT AND EBG
# ====================================================

print("===== SH-aLRT AND EBG =====")

sh = read_support(
    FAST / "Bipolaris_SH.raxml.supportSH"
)

ebg = read_support(
    FAST / "Bipolaris_EBG.raxml.supportEBG"
)

for method, values in [
    ("SH_aLRT", sh),
    ("EBG", ebg)
]:
    require(
        all(0 <= v <= 100 for v in values.values()),
        f"Invalid {method} range"
    )

    print(f"{method}: PASS")


# ====================================================
# 6. CROSS-VALIDATE IQ-TREE GENE CONCORDANCE
# ====================================================

print("===== GENE CONCORDANCE VALIDATION =====")

gene_file = register(
    GCF / "Unrooted_4872_Gene_Trees.nwk"
)

counts = Counter()
gene_count = 0

for tree in Phylo.parse(gene_file, "newick"):

    counts.update(
        splits(tree) & reference_set
    )

    gene_count += 1

require(gene_count == 4872,
        f"Unexpected gene tree count: {gene_count}")

branch_file = register(
    GCF / "Bipolaris_gCF.cf.branch"
)

branch_tree = Phylo.read(branch_file, "newick")

require(
    splits(branch_tree) == reference_set,
    "gCF branch tree topology mismatch"
)

branch_ids = {}

for clade in branch_tree.get_nonterminals():

    key = edge_key(clade)

    if len(key) < 2:
        continue

    label = clade.confidence

    if label is None:
        label = clade.name

    require(label is not None,
            "Missing branch ID")

    branch_ids[int(float(label))] = key

require(len(branch_ids) == 25,
        "Unexpected gCF branch ID count")

register(GCF / "Bipolaris_gCF.cf.tree")
register(GCF / "Bipolaris_gCF.cf.stat")

table = register(
    GCF / "IQTree_gCF_Cross_Validation.tsv"
)

gcf = {}

with table.open() as f:

    for row in csv.DictReader(f, delimiter="\t"):

        bid = int(row["Branch_ID"])
        key = branch_ids[bid]

        decisive = int(row["Decisive_Trees"])
        iq_count = int(row["IQTree_Concordant"])
        independent = int(row["Independent_Concordant"])

        require(decisive == 4872,
                "Unexpected decisive tree count")

        require(
            iq_count == independent == counts[key],
            f"gCF count disagreement: {bid}"
        )

        exact = 100 * counts[key] / decisive

        require(
            abs(float(row["IQTree_gCF"]) - exact) <= 0.0051,
            f"gCF numerical disagreement: {bid}"
        )

        require(row["Status"] == "PASS",
                f"Failed previous gCF check: {bid}")

        gcf[key] = exact

require(set(gcf) == reference_set,
        "Missing gCF branches")

print("Gene trees:", gene_count)
print("gCF cross-validation: 25/25 PASS")


# ====================================================
# 7. FINAL INTEGRATED SUPPORT TABLE
# ====================================================

print("===== FINAL BRANCH SUPPORT TABLE =====")

metrics = {
    "FBP_1000": expected_fbp,
    "TBE_1000_Independent": expected_tbe,
    "SH_aLRT_1000": sh,
    "EBG": ebg,
    "gCF_4872": gcf
}

write_tsv(
    RUN / "Branch_Support_Comparison.tsv",
    [
        "Branch",
        "Bipartition",
        "Smaller_partition_size"
    ] + list(metrics),
    [
        [
            f"B{i:02d}",
            ",".join(sorted(k)),
            len(k)
        ] + [
            f"{metrics[m][k]:.8f}"
            for m in metrics
        ]
        for i, k in enumerate(reference, 1)
    ]
)

summary_rows = []

for method, values in metrics.items():

    v = list(values.values())

    summary_rows.append([
        method,
        len(v),
        min(v),
        max(v),
        sum(v) / len(v)
    ])

write_tsv(
    RUN / "Branch_Support_Summary.tsv",
    ["Method", "Branches", "Minimum",
     "Maximum", "Mean"],
    summary_rows
)


# ====================================================
# 8. GENERATE VALIDATED SUPPORT TREES
# ====================================================

shutil.copy2(
    REF,
    RUN / "Bipolaris28_Best_ML.nwk"
)

model = register(
    REF.parent / "Best_ML.model"
)

shutil.copy2(
    model,
    RUN / "Bipolaris28_Best_Model.txt"
)


for method, values in metrics.items():

    tree = copy.deepcopy(reference_tree)

    for clade in tree.get_nonterminals():

        key = edge_key(clade)

        clade.name = None
        clade.confidence = values.get(key)

    path = RUN / f"Bipolaris28_{method}.nwk"

    Phylo.write(
        tree, path, "newick",
        format_branch_length="%1.10f",
        format_confidence="%1.8f"
    )

    observed = read_support(path)

    require(
        max(
            abs(observed[k] - values[k])
            for k in reference
        ) <= 1e-7,
        f"Exported support mismatch: {method}"
    )

    print(method, "tree: PASS")


# ====================================================
# 9. MAKE 29-LABEL DISPLAY TREE
# ====================================================

display = copy.deepcopy(reference_tree)

target = next(
    tip for tip in display.get_terminals()
    if tip.name == "Bipsor_ND90Pr"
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

display_file = (
    RUN / "Bipolaris29_Duplicate_Display_Only.nwk"
)

Phylo.write(
    display, display_file, "newick",
    format_branch_length="%1.10f"
)

check = Phylo.read(display_file, "newick")

labels = [
    t.name for t in check.get_terminals()
]

require(
    len(labels) == len(set(labels)) == 29,
    "Invalid 29-label tree"
)

require(
    set(labels) == taxa | {"Bipsor_ND90Pr.ref"},
    "Display tree taxon mismatch"
)

print("29-label display tree: PASS")


# ====================================================
# 10. BOOTSTRAP CONVERGENCE
# ====================================================

print("===== FINAL BOOTSTRAP CONVERGENCE =====")

convergence_log = RUN / "Bootstrap_Convergence.log"

rc = execute(
    [
        "raxml-ng",
        "--bsconverge",
        "--bs-trees", str(combined),
        "--bs-cutoff", "0.03",
        "--threads", "4",
        "--seed", "900001",
        "--prefix", str(RUN / "Convergence1000")
    ],
    convergence_log
)

require(rc == 0,
        "Convergence command failed")

lines = [
    line.strip()
    for line in convergence_log.read_text().splitlines()
    if "bootstopping test" in line.lower()
]

require(lines, "Convergence outcome not found")

convergence = lines[-1]

print(convergence)


# ====================================================
# 11. FINAL SCIENTIFIC DOCUMENTATION
# ====================================================

summary = "\n".join([
    "BIPOLARIS FINAL PHYLOGENOMICS",
    "Comparative genomes: 29",
    "Independently inferred phylogenetic taxa: 28",
    "Display-only tree labels: 29",
    "Concatenated orthogroups: 4997",
    "Effective alignment sites: 2449500",
    "Model: WAG+FC+I+R3",
    "Conventional bootstrap replicates: 1000",
    "SH-aLRT replicates: 1000",
    "Validated gene trees: 4872",
    "Excluded gene-tree loci: 125",
    "FBP validation: PASS",
    "Independent TBE calculation: PASS",
    "TBE provenance: " + tbe_status,
    "SH-aLRT topology validation: PASS",
    "EBG topology validation: PASS",
    "gCF numerical validation: PASS",
    "Bootstrap convergence: " + convergence,
    "Biological rooting: unresolved",
    "Duplicate display placement: not independently inferred",
    "External-input analyses: not certified by this finalizer",
    "Original analysis files preserved",
    "Final support integration: PASS"
]) + "\n"

(RUN / "Final_Phylogenomics_Summary.txt").write_text(
    summary
)

print(summary)


# ====================================================
# 12. SOURCE CHECKSUM MANIFEST
# ====================================================

write_tsv(
    RUN / "Source_SHA256_Manifest.tsv",
    ["File", "SHA256"],
    [
        [str(p), sha256(p)]
        for p in sorted(source_files)
    ]
)

print("Source evidence checksum manifest created")

