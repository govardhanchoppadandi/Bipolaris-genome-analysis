#!/usr/bin/env bash

set -euo pipefail

source "$HOME/conda/etc/profile.d/conda.sh"
conda activate bipolaris_of313

unset LD_LIBRARY_PATH
unset PYTHONPATH

WORK="/mnt/d/Bipolaris_genomes/ORTHOFINDER/Bipolaris29_PHYLOGENOMICS"

RAX="$WORK/06_raxml"
OLD="$RAX/10_FINAL_PHYLOGENOMICS"
OUT="$RAX/11_FAST_PHYLOGENOMICS"

MSA="$RAX/07_Model_Comparison/00_input/Bipolaris28_Model_Test.fa"

REF="$OLD/02_reference_tree/Best_ML.nwk"
MODEL="WAG+FC+I+R3"

BOOT="$OLD/04_bootstrap_batches"
CHECK="$OLD/09_checkpoints"

mkdir -p "$OUT"/{01_bootstraps,02_convergence,03_FBP,04_TBE,05_EBG,06_SH_aLRT,07_final_results,08_checkpoints,09_logs}

exec 9>"$OUT/pipeline.lock"

flock -n 9 || {
    echo "ERROR: Fast pipeline already running."
    exit 1
}

if pgrep -x raxml-ng >/dev/null; then
    echo "ERROR: Previous RAxML-NG process still running."
    exit 1
fi

test -s "$MSA"
test -s "$REF"

echo "6378bf981c3d24e500ae5ceaca69323c04ce238bbbc2c53f5afa67093f30c1cd  $MSA" |
    sha256sum -c -

sha256sum -c "$CHECK/01_ML_COMPLETE.txt"

export WORK OLD OUT MSA REF BOOT CHECK

echo "========================================"
echo "FAST BIPOLARIS PHYLOGENOMICS"
echo "Started: $(date)"
echo "========================================"

# ========================================
# 1. RECOVER COMPLETED BOOTSTRAP TREES
# ========================================

python - <<'PY'
import os
import hashlib
import subprocess
from pathlib import Path
from Bio import Phylo, SeqIO

out = Path(os.environ["OUT"])
boot = Path(os.environ["BOOT"])
check = Path(os.environ["CHECK"])

taxa = {
    r.id for r in SeqIO.parse(
        os.environ["MSA"], "fasta"
    )
}

assert len(taxa) == 28

trees = []
batches = []

for marker in sorted(
    check.glob("Bootstrap_*_COMPLETE.txt")
):
    subprocess.run(
        ["sha256sum", "-c", str(marker)],
        check=True
    )

    batch = marker.name.replace(
        "_COMPLETE.txt", ""
    )

    path = boot / f"{batch}.raxml.bootstraps"

    batch_trees = list(
        Phylo.parse(path, "newick")
    )

    assert len(batch_trees) == 50

    for tree in batch_trees:
        names = [
            t.name for t in tree.get_terminals()
        ]
        assert len(names) == 28
        assert set(names) == taxa

    trees.extend(batch_trees)
    batches.append(batch)

assert len(trees) >= 100

dest = out / "01_bootstraps/Recovered_Bootstraps.nwk"
temp = dest.with_suffix(".tmp")

Phylo.write(trees, temp, "newick", format_branch_length="%1.10f")

if dest.exists():
    assert dest.read_bytes() == temp.read_bytes(), \
        "Bootstrap collection changed; use a new output directory."
    temp.unlink()
else:
    temp.replace(dest)

summary = (
    f"Completed batches: {len(batches)}\n"
    f"Validated conventional bootstraps: {len(trees)}\n"
    f"Taxa per tree: {len(taxa)}\n"
    "Status: PASS\n"
)

(out / "01_bootstraps/Recovery_Summary.txt").write_text(summary)

print(summary)
PY

BS="$OUT/01_bootstraps/Recovered_Bootstraps.nwk"

N=$(grep -c ";" "$BS")

echo "Recovered conventional bootstrap trees: $N"

# ========================================
# 2. BOOTSTRAP CONVERGENCE
# ========================================

echo "===== BOOTSTRAP CONVERGENCE ====="

if [[ ! -s "$OUT/08_checkpoints/CONVERGENCE_PASS.txt" ]]; then

    raxml-ng --bsconverge \
        --bs-trees "$BS" \
        --bs-cutoff 0.03 \
        --threads 4 \
        --seed 900001 \
        --prefix "$OUT/02_convergence/Bipolaris_Convergence"

    date > "$OUT/08_checkpoints/CONVERGENCE_PASS.txt"

fi

# ========================================
# 3. FELSENSTEIN BOOTSTRAP SUPPORT
# ========================================

echo "===== FBP SUPPORT ====="

if [[ ! -s "$OUT/08_checkpoints/FBP_PASS.txt" ]]; then

    raxml-ng --support \
        --tree "$REF" \
        --bs-trees "$BS" \
        --bs-metric fbp \
        --threads 4 \
        --prefix "$OUT/03_FBP/Bipolaris_FBP"

    date > "$OUT/08_checkpoints/FBP_PASS.txt"

fi

# ========================================
# 4. TRANSFER BOOTSTRAP SUPPORT
# ========================================

echo "===== TBE SUPPORT ====="

if [[ ! -s "$OUT/08_checkpoints/TBE_PASS.txt" ]]; then

    raxml-ng --support \
        --tree "$REF" \
        --bs-trees "$BS" \
        --bs-metric tbe \
        --threads 4 \
        --prefix "$OUT/04_TBE/Bipolaris_TBE"

    date > "$OUT/08_checkpoints/TBE_PASS.txt"

fi

# ========================================
# 5. EDUCATED BOOTSTRAP GUESSER
# ========================================

echo "===== EBG SUPPORT ====="

if [[ ! -s "$OUT/08_checkpoints/EBG_PASS.txt" ]]; then

    raxml-ng --ebg \
        --msa "$MSA" \
        --model "$MODEL" \
        --tree "$REF" \
        --threads 4 \
        --workers 1 \
        --seed 900002 \
        --prefix "$OUT/05_EBG/Bipolaris_EBG"

    date > "$OUT/08_checkpoints/EBG_PASS.txt"

fi

# ========================================
# 6. SH-LIKE ALRT: 1000 REPLICATES
# ========================================

echo "===== SH-aLRT SUPPORT ====="

if [[ ! -s "$OUT/08_checkpoints/SH_PASS.txt" ]]; then

    raxml-ng --all \
        --msa "$MSA" \
        --model "$MODEL" \
        --tree "$REF" \
        --opt-topology off \
        --bs-metric sh \
        --sh-reps 1000 \
        --sh-epsilon 0.1 \
        --threads 4 \
        --workers 1 \
        --seed 900003 \
        --prefix "$OUT/06_SH_aLRT/Bipolaris_SH"

    date > "$OUT/08_checkpoints/SH_PASS.txt"

fi

# ========================================
# 7. VALIDATE AND COLLECT FINAL TREES
# ========================================

python - <<'PY'
import os
import shutil
import hashlib
from pathlib import Path
from Bio import Phylo

out = Path(os.environ["OUT"])
ref = Path(os.environ["REF"])
final = out / "07_final_results"

reference = Phylo.read(ref, "newick")
taxa = {t.name for t in reference.get_terminals()}

def splits(tree):
    result = set()
    for c in tree.find_clades():
        a = frozenset(
            t.name for t in c.get_terminals()
        )
        b = frozenset(taxa - a)
        if min(len(a), len(b)) < 2:
            continue
        result.add(
            min(
                (a, b),
                key=lambda x: (len(x), tuple(sorted(x)))
            )
        )
    return result

reference_splits = splits(reference)

shutil.copy2(ref, final / "Bipolaris28_Best_ML.nwk")

shutil.copy2(
    ref.parent / "Best_ML.model",
    final / "Bipolaris28_Best_Model.txt"
)

shutil.copy2(
    out / "01_bootstraps/Recovered_Bootstraps.nwk",
    final / "Conventional_Bootstrap_Trees.nwk"
)

for stage in (
    "03_FBP",
    "04_TBE",
    "05_EBG",
    "06_SH_aLRT"
):
    valid = []

    for path in sorted((out / stage).glob("*.raxml.*")):
        if "support" not in path.name.lower():
            continue

        try:
            tree = Phylo.read(path, "newick")
        except Exception:
            continue

        names = [t.name for t in tree.get_terminals()]

        if len(names) != 28 or set(names) != taxa:
            continue

        if splits(tree) != reference_splits:
            continue

        if not any(
            c.confidence is not None
            or c.name is not None
            for c in tree.get_nonterminals()
        ):
            continue

        shutil.copy2(path, final / path.name)
        valid.append(path.name)

    assert valid, f"No validated support tree: {stage}"

    print(f"{stage}: PASS")

for path in sorted(
    (out / "02_convergence").glob("*.log")
):
    shutil.copy2(path, final / path.name)

manifest = final / "SHA256_Manifest.tsv"

with manifest.open("w") as f:
    f.write("Filename\tSHA256\n")

    for path in sorted(final.iterdir()):
        if path.is_file() and path != manifest:
            digest = hashlib.sha256(
                path.read_bytes()
            ).hexdigest()
            f.write(f"{path.name}\t{digest}\n")

print("FINAL TREE VALIDATION: PASS")
PY

{
    echo "FAST PHYLOGENOMICS COMPLETE"
    echo "Model: $MODEL"
    echo "Taxa: 28"
    echo "Orthogroups: 4997"
    echo "Effective sites: 2449500"
    echo "Conventional bootstrap trees: $N"
    echo "FBP: PASS"
    echo "TBE: PASS"
    echo "EBG: PASS"
    echo "SH-aLRT replicates: 1000"
    echo "SH-aLRT: PASS"
    echo "Convergence: see report"
    echo "Completed: $(date)"
} > "$OUT/08_checkpoints/FAST_PIPELINE_COMPLETE.txt"

cat "$OUT/08_checkpoints/FAST_PIPELINE_COMPLETE.txt"

echo "FINAL RESULTS:"
ls -lh "$OUT/07_final_results"

