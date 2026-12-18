#!/usr/bin/env bash

set -euo pipefail

source "$HOME/conda/etc/profile.d/conda.sh"
conda activate bipolaris_of313

unset LD_LIBRARY_PATH
unset PYTHONPATH

# ==========================================================
# CONFIGURATION
# ==========================================================

WORK="/mnt/d/Bipolaris_genomes/ORTHOFINDER/Bipolaris29_PHYLOGENOMICS"

RAX="$WORK/06_raxml"
ADAPT="$RAX/09_Adaptive_ML_WAG"
OUT="$RAX/10_FINAL_PHYLOGENOMICS"

MSA="$RAX/07_Model_Comparison/00_input/Bipolaris28_Model_Test.fa"

QC="$WORK/04_concatenated_alignment/QC_Filtered_Dataset/Bipolaris29_QC_Filtered_Dataset.fa"

MODEL="WAG+FC+I+R3"

THREADS=4
WORKERS=1
TOTAL_BOOTSTRAPS=1000
BATCH_SIZE=50
TOTAL_BATCHES=20

CHECK="$OUT/09_checkpoints"

mkdir -p "$OUT"/{00_scripts,01_ML_comparison,02_reference_tree,03_QC_sensitivity,04_bootstrap_batches,05_combined_bootstrap,06_branch_support,07_EBG,08_final_results,09_checkpoints,10_logs}

exec 9>"$OUT/pipeline.lock"

flock -n 9 || {
    echo "ERROR: Master pipeline already running."
    exit 1
}

if pgrep -x raxml-ng >/dev/null; then
    echo "ERROR: Another RAxML-NG process is running."
    exit 1
fi

echo "======================================================"
echo "BIPOLARIS FINAL PHYLOGENOMICS MASTER PIPELINE"
echo "======================================================"
echo "Started: $(date)"
echo "Model: $MODEL"
echo "Threads: $THREADS"
echo "Bootstrap replicates: $TOTAL_BOOTSTRAPS"
echo "Batches: $TOTAL_BATCHES"
echo "Replicates per batch: $BATCH_SIZE"

free -h
df -h "$OUT"

raxml-ng --version

test -s "$WORK/10_checkpoints/CHUNK17F_COMPLETE.txt"
test -s "$MSA"
test -s "$QC"

echo "6378bf981c3d24e500ae5ceaca69323c04ce238bbbc2c53f5afa67093f30c1cd  $MSA" |
    sha256sum -c -

export WORK RAX ADAPT OUT MSA QC MODEL CHECK

# ==========================================================
# TREE VALIDATION UTILITY
# ==========================================================

cat > "$OUT/00_scripts/validate_trees.py" <<'PY'
import sys
import math
from Bio import Phylo, SeqIO

msa, treefile, expected = sys.argv[1:]
expected = int(expected)

records = list(SeqIO.parse(msa, "fasta"))
taxa = {r.id for r in records}

assert len(records) == len(taxa) == 28, "Invalid MSA taxa"

count = 0

for tree in Phylo.parse(treefile, "newick"):
    names = [t.name for t in tree.get_terminals()]

    assert len(names) == 28, "Incorrect tree taxon count"
    assert len(set(names)) == 28, "Duplicate taxon labels"
    assert set(names) == taxa, "Taxon mismatch"

    for clade in tree.find_clades():
        if clade.branch_length is not None:
            assert math.isfinite(clade.branch_length)
            assert clade.branch_length >= 0

    count += 1

assert count == expected, (
    f"Expected {expected} trees, found {count}"
)

print(f"PASS: {count} trees; 28 correct taxa per tree")
PY

# ==========================================================
# STAGE 01: COMPARE FOUR ADAPTIVE ML SEARCHES
# ==========================================================

echo
echo "===== STAGE 01: ADAPTIVE ML COMPARISON ====="

cat > "$OUT/00_scripts/compare_adaptive_ml.py" <<'PY'
import os
import re
import csv
import math
import shutil
import hashlib
from pathlib import Path
from Bio import Phylo, SeqIO

out = Path(os.environ["OUT"])
adapt = Path(os.environ["ADAPT"])
msa = Path(os.environ["MSA"])

records = list(SeqIO.parse(msa, "fasta"))
taxa = {r.id for r in records}

assert len(records) == len(taxa) == 28
assert {len(r.seq) for r in records} == {2449500}

def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def splits(tree):
    result = set()

    for clade in tree.find_clades():
        a = frozenset(t.name for t in clade.get_terminals())
        b = frozenset(taxa - a)

        if min(len(a), len(b)) < 2:
            continue

        if len(a) < len(b):
            key = a
        elif len(b) < len(a):
            key = b
        else:
            key = min(a, b, key=lambda x: tuple(sorted(x)))

        result.add(key)

    return result

rows = []
all_splits = {}
all_trees = []

for run in ("01", "02", "03", "04"):
    prefix = adapt / f"Bipolaris28_Adaptive_ML_Run{run}"

    treefile = Path(str(prefix) + ".raxml.bestTree")
    model = Path(str(prefix) + ".raxml.bestModel")
    logfile = Path(str(prefix) + ".raxml.log")

    for path in (treefile, model, logfile):
        assert path.is_file() and path.stat().st_size > 0, path

    text = logfile.read_text()

    ll = float(re.findall(
        r"Final LogLikelihood:\s*([-0-9.]+)", text
    )[-1])

    bic = float(re.findall(
        r"BIC score:\s*([0-9.]+)", text
    )[-1])

    runtime = float(re.findall(
        r"Elapsed time:\s*([0-9.]+)", text
    )[-1])

    assert math.isfinite(ll)
    assert "WAG+FC" in model.read_text()

    tree = Phylo.read(treefile, "newick")
    names = [t.name for t in tree.get_terminals()]

    assert len(names) == 28
    assert set(names) == taxa

    for c in tree.find_clades():
        if c.branch_length is not None:
            assert math.isfinite(c.branch_length)
            assert c.branch_length >= 0

    all_splits[run] = splits(tree)
    assert len(all_splits[run]) == 25

    all_trees.append(treefile.read_text().strip())

    rows.append({
        "Run": run,
        "LogLikelihood": ll,
        "BIC": bic,
        "Runtime_seconds": runtime,
        "Tree_SHA256": sha256(treefile),
        "Model_SHA256": sha256(model)
    })

rows.sort(key=lambda r: r["LogLikelihood"], reverse=True)

best = rows[0]["Run"]
bestll = rows[0]["LogLikelihood"]

for rank, row in enumerate(rows, 1):
    row["Rank"] = rank
    row["Delta_LogLikelihood"] = bestll - row["LogLikelihood"]

comparison = out / "01_ML_comparison"

with (comparison / "Adaptive_ML_Ranking.tsv").open("w") as f:
    writer = csv.DictWriter(
        f, fieldnames=list(rows[0]), delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(rows)

with (comparison / "RF_Distance_Matrix.tsv").open("w") as f:
    runs = sorted(all_splits)
    f.write("Run\t" + "\t".join(runs) + "\n")

    for a in runs:
        values = [
            str(len(all_splits[a] ^ all_splits[b]))
            for b in runs
        ]
        f.write(a + "\t" + "\t".join(values) + "\n")

(comparison / "All_Adaptive_ML_Trees.nwk").write_text(
    "\n".join(all_trees) + "\n"
)

prefix = adapt / f"Bipolaris28_Adaptive_ML_Run{best}"
ref = out / "02_reference_tree"

copies = {
    ".raxml.bestTree": "Best_ML.nwk",
    ".raxml.bestModel": "Best_ML.model",
    ".raxml.log": "Best_ML.log"
}

for suffix, name in copies.items():
    source = Path(str(prefix) + suffix)
    dest = ref / name

    if dest.exists():
        assert sha256(source) == sha256(dest), (
            f"Existing reference differs: {dest}"
        )
    else:
        shutil.copy2(source, dest)

summary = (
    f"Best adaptive run: {best}\n"
    f"Best log-likelihood: {bestll:.6f}\n"
    f"BIC: {rows[0]['BIC']:.6f}\n"
    "Validated searches: 4\n"
    "Taxa: 28\n"
    "Effective sites: 2449500\n"
    "Status: PASS\n"
)

(comparison / "ML_Selection_Summary.txt").write_text(summary)
print(summary)
PY

python "$OUT/00_scripts/compare_adaptive_ml.py"

REF="$OUT/02_reference_tree/Best_ML.nwk"
BESTMODEL="$OUT/02_reference_tree/Best_ML.model"

python "$OUT/00_scripts/validate_trees.py" "$MSA" "$REF" 1

sha256sum "$REF" "$BESTMODEL" "$MSA" > "$CHECK/01_ML_COMPLETE.txt"

# ==========================================================
# STAGE 02: QC-FILTERED SENSITIVITY ANALYSIS
# ==========================================================

echo
echo "===== STAGE 02: QC SENSITIVITY ====="

QC_MSA="$OUT/03_QC_sensitivity/Bipolaris28_QC.fa"
QC_PREFIX="$OUT/03_QC_sensitivity/Bipolaris28_QC_ML"

export QC_MSA

python - <<'PY'
import os
from pathlib import Path
from Bio import SeqIO

records = list(SeqIO.parse(os.environ["QC"], "fasta"))
reference = list(SeqIO.parse(os.environ["MSA"], "fasta"))

taxa = {r.id for r in reference}

assert len(records) == 29
assert len({r.id for r in records}) == 29

byid = {r.id: r for r in records}

assert str(byid["Bipsor_ND90Pr"].seq) == str(
    byid["Bipsor_ND90Pr.ref"].seq
)

records = [r for r in records if r.id in taxa]

assert len(records) == 28
assert {r.id for r in records} == taxa

seqs = [str(r.seq).upper() for r in records]

assert len({len(s) for s in seqs}) == 1
assert len(seqs[0]) == 2392065

aa = set("ACDEFGHIKLMNPQRSTVWY")

keep = [
    i for i, col in enumerate(zip(*seqs))
    if any(c in aa for c in col)
]

assert len(keep) == 2392063

from Bio.Seq import Seq

for record, seq in zip(records, seqs):
    record.seq = Seq("".join(seq[i] for i in keep))
    record.description = record.id

dest = Path(os.environ["QC_MSA"])
temp = dest.with_suffix(".tmp")

SeqIO.write(records, temp, "fasta")

if dest.exists():
    assert dest.read_bytes() == temp.read_bytes()
    temp.unlink()
else:
    temp.replace(dest)

print("QC alignment: 28 taxa, 2392063 effective sites")
PY

if [[ ! -s "$QC_PREFIX.raxml.bestTree" ]]; then

    raxml-ng --search \
        --msa "$QC_MSA" \
        --model "$MODEL" \
        --tree "$REF" \
        --opt-topology adaptive \
        --opt-model on \
        --opt-branches on \
        --lh-epsilon 0.1 \
        --threads "$THREADS" \
        --workers "$WORKERS" \
        --seed 56789 \
        --prefix "$QC_PREFIX"

fi

test -s "$QC_PREFIX.raxml.bestModel"

grep -q "Final LogLikelihood:" "$QC_PREFIX.raxml.log"
grep -q "Elapsed time:" "$QC_PREFIX.raxml.log"

python "$OUT/00_scripts/validate_trees.py" \
    "$QC_MSA" "$QC_PREFIX.raxml.bestTree" 1

cat "$REF" "$QC_PREFIX.raxml.bestTree" \
    > "$OUT/03_QC_sensitivity/Full_vs_QC_Trees.nwk"

raxml-ng --rfdist \
    --tree "$OUT/03_QC_sensitivity/Full_vs_QC_Trees.nwk" \
    --nofiles \
    | tee "$OUT/03_QC_sensitivity/Full_vs_QC_RF.txt"

sha256sum "$QC_PREFIX.raxml.bestTree" \
    > "$CHECK/02_QC_COMPLETE.txt"

# ==========================================================
# STAGE 03: 1000 CONVENTIONAL BOOTSTRAP REPLICATES
# ==========================================================

echo
echo "===== STAGE 03: CONVENTIONAL BOOTSTRAP ====="

BOOT="$OUT/04_bootstrap_batches"

for ((BATCH=1; BATCH<=TOTAL_BATCHES; BATCH++)); do

    ID=$(printf "%03d" "$BATCH")
    SEED=$((800000 + BATCH * 1009))

    PREFIX="$BOOT/Bootstrap_${ID}"
    MARKER="$CHECK/Bootstrap_${ID}_COMPLETE.txt"

    echo
    echo "============================================"
    echo "BOOTSTRAP BATCH $ID / $TOTAL_BATCHES"
    echo "Seed: $SEED"
    echo "Started: $(date)"
    echo "============================================"

    if [[ -s "$MARKER" ]]; then

        sha256sum -c "$MARKER"

        python "$OUT/00_scripts/validate_trees.py" \
            "$MSA" "$PREFIX.raxml.bootstraps" "$BATCH_SIZE"

        echo "Already completed. Skipping."
        continue
    fi

    if [[ ! -s "$PREFIX.raxml.bootstraps" ]] ||
       ! grep -q "Elapsed time:" "$PREFIX.raxml.log" 2>/dev/null; then

        raxml-ng --bootstrap \
            --msa "$MSA" \
            --model "$MODEL" \
            --bs-trees "$BATCH_SIZE" \
            --bs-metric fbp \
            --bs-write-msa off \
            --threads "$THREADS" \
            --workers "$WORKERS" \
            --seed "$SEED" \
            --prefix "$PREFIX" \
            2>&1 | tee -a "$OUT/10_logs/Bootstrap_${ID}.log"

    fi

    grep -q "Elapsed time:" "$PREFIX.raxml.log"

    python "$OUT/00_scripts/validate_trees.py" \
        "$MSA" "$PREFIX.raxml.bootstraps" "$BATCH_SIZE"

    sha256sum "$PREFIX.raxml.bootstraps" > "$MARKER.tmp"
    mv "$MARKER.tmp" "$MARKER"

    echo "Batch $ID completed."
    echo "Validated bootstrap trees: $((BATCH * BATCH_SIZE)) / $TOTAL_BOOTSTRAPS"

done

# ==========================================================
# STAGE 04: COMBINE EXACTLY 1000 BOOTSTRAP TREES
# ==========================================================

echo
echo "===== STAGE 04: COMBINE BOOTSTRAPS ====="

COMBINED="$OUT/05_combined_bootstrap/Bipolaris28_1000_Bootstrap_Trees.nwk"

: > "$COMBINED.tmp"

for ((BATCH=1; BATCH<=TOTAL_BATCHES; BATCH++)); do

    ID=$(printf "%03d" "$BATCH")

    sha256sum -c "$CHECK/Bootstrap_${ID}_COMPLETE.txt"

    cat "$BOOT/Bootstrap_${ID}.raxml.bootstraps" \
        >> "$COMBINED.tmp"

    printf '\n' >> "$COMBINED.tmp"

done

python "$OUT/00_scripts/validate_trees.py" \
    "$MSA" "$COMBINED.tmp" "$TOTAL_BOOTSTRAPS"

mv "$COMBINED.tmp" "$COMBINED"

sha256sum "$COMBINED" > "$CHECK/04_BOOTSTRAP_COMPLETE.txt"

# ==========================================================
# STAGE 05: BOOTSTRAP CONVERGENCE
# ==========================================================

echo
echo "===== STAGE 05: BOOTSTRAP CONVERGENCE ====="

if [[ ! -s "$CHECK/05_CONVERGENCE_COMPLETE.txt" ]]; then

    raxml-ng --bsconverge \
        --bs-trees "$COMBINED" \
        --bs-cutoff 0.03 \
        --seed 900001 \
        --threads "$THREADS" \
        --prefix "$OUT/05_combined_bootstrap/Bootstrap_Convergence"

    date > "$CHECK/05_CONVERGENCE_COMPLETE.txt"

fi

# ==========================================================
# STAGE 06: FBP AND TBE BRANCH SUPPORT
# ==========================================================

echo
echo "===== STAGE 06: FBP AND TBE ====="

for METRIC in fbp tbe; do

    PREFIX="$OUT/06_branch_support/Bipolaris28_${METRIC^^}"
    MARKER="$CHECK/Support_${METRIC}_COMPLETE.txt"

    if [[ ! -s "$MARKER" ]]; then

        raxml-ng --support \
            --tree "$REF" \
            --bs-trees "$COMBINED" \
            --bs-metric "$METRIC" \
            --threads "$THREADS" \
            --prefix "$PREFIX"

        date > "$MARKER"

    fi

done

# ==========================================================
# STAGE 07: EDUCATED BOOTSTRAP GUESSER
# ==========================================================

echo
echo "===== STAGE 07: EBG SUPPORT ====="

if [[ ! -s "$CHECK/07_EBG_COMPLETE.txt" ]]; then

    raxml-ng --ebg \
        --msa "$MSA" \
        --model "$BESTMODEL" \
        --tree "$REF" \
        --threads "$THREADS" \
        --workers "$WORKERS" \
        --seed 900002 \
        --prefix "$OUT/07_EBG/Bipolaris28_EBG"

    date > "$CHECK/07_EBG_COMPLETE.txt"

fi

# ==========================================================
# STAGE 08: COLLECT FINAL RESULTS
# ==========================================================

echo
echo "===== STAGE 08: FINAL RESULT COLLECTION ====="

export REF BESTMODEL COMBINED

python - <<'PY'
import os
import shutil
import hashlib
from pathlib import Path
from Bio import Phylo

out = Path(os.environ["OUT"])
final = out / "08_final_results"

ref = Path(os.environ["REF"])
model = Path(os.environ["BESTMODEL"])
boots = Path(os.environ["COMBINED"])

taxa = {
    t.name for t in Phylo.read(ref, "newick").get_terminals()
}

def copy(source, name):
    shutil.copy2(source, final / name)

copy(ref, "Bipolaris28_Best_ML.nwk")
copy(model, "Bipolaris28_Optimized_Model.txt")
copy(boots, "Bipolaris28_1000_Bootstrap_Trees.nwk")

copy(
    out / "03_QC_sensitivity/Bipolaris28_QC_ML.raxml.bestTree",
    "Bipolaris28_QC_ML.nwk"
)

for directory in ("06_branch_support", "07_EBG"):
    candidates = []

    for path in sorted((out / directory).glob("*.raxml.*")):
        if "support" not in path.name.lower():
            continue

        try:
            trees = list(Phylo.parse(path, "newick"))
        except Exception:
            continue

        if len(trees) != 1:
            continue

        tree = trees[0]
        names = [t.name for t in tree.get_terminals()]

        if len(names) == 28 and set(names) == taxa:
            candidates.append(path)

    assert candidates, f"No validated support trees in {directory}"

    for path in candidates:
        copy(path, path.name)

copy(
    out / "01_ML_comparison/Adaptive_ML_Ranking.tsv",
    "Adaptive_ML_Ranking.tsv"
)

copy(
    out / "01_ML_comparison/RF_Distance_Matrix.tsv",
    "RF_Distance_Matrix.tsv"
)

copy(
    out / "03_QC_sensitivity/Full_vs_QC_RF.txt",
    "Full_vs_QC_RF.txt"
)

for path in sorted((out / "05_combined_bootstrap").glob(
    "Bootstrap_Convergence.raxml.*"
)):
    if path.is_file():
        copy(path, path.name)

manifest = final / "SHA256_Manifest.tsv"

with manifest.open("w") as f:
    f.write("Filename\tSize_bytes\tSHA256\n")

    for path in sorted(final.iterdir()):
        if not path.is_file() or path == manifest:
            continue

        digest = hashlib.sha256(path.read_bytes()).hexdigest()

        f.write(
            f"{path.name}\t{path.stat().st_size}\t{digest}\n"
        )

print("Final result collection: PASS")
PY

{
    echo "BIPOLARIS FINAL PHYLOGENOMICS"
    echo "Model: $MODEL"
    echo "Original isolates: 29"
    echo "Nonredundant taxa: 28"
    echo "Orthogroups: 4997"
    echo "Effective alignment sites: 2449500"
    echo "Conventional bootstrap trees: 1000"
    echo "QC sensitivity analysis: completed"
    echo "FBP and TBE: executed"
    echo "EBG: executed"
    echo "Bootstrap convergence: see convergence report"
    echo "Rooting and duplicate representation: pending"
    echo "Independent biological interpretation: pending"
    echo "Completed: $(date)"
    echo "Execution status: PASS"
} > "$CHECK/MASTER_PIPELINE_COMPLETE.txt"

cat "$CHECK/MASTER_PIPELINE_COMPLETE.txt"

echo
echo "FINAL OUTPUT DIRECTORY:"
echo "$OUT/08_final_results"

ls -lh "$OUT/08_final_results"

