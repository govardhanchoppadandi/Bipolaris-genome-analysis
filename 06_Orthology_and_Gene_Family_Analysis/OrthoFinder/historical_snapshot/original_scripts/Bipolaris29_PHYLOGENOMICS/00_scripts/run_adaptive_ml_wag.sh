#!/usr/bin/env bash

set -euo pipefail

source "$HOME/conda/etc/profile.d/conda.sh"

conda activate bipolaris_of313

unset LD_LIBRARY_PATH
unset PYTHONPATH

WORK="/mnt/d/Bipolaris_genomes/ORTHOFINDER/Bipolaris29_PHYLOGENOMICS"

RAX="$WORK/06_raxml"

MODEL_OUT="$RAX/07_Model_Comparison"

MSA="$MODEL_OUT/00_input/Bipolaris28_Model_Test.fa"

TREE="$MODEL_OUT/00_input/Bipolaris28_Model_Test.nwk"

MODEL="$MODEL_OUT/04_MOOSE_2026/Bipolaris_MOOSE.raxml.moose.bestModel"

OUT="$RAX/09_Adaptive_ML_WAG"

PREFIX="$OUT/Bipolaris28_Adaptive_ML_Run01"

DONE="$WORK/10_checkpoints/CHUNK17E_RUN01_COMPLETE.txt"

mkdir -p "$OUT"

test -s "$WORK/10_checkpoints/CHUNK17D7_MOOSE_COMPLETE.txt"

test -s "$MSA"
test -s "$TREE"
test -s "$MODEL"

echo "===== VERIFY INPUT CHECKSUMS ====="

echo "6378bf981c3d24e500ae5ceaca69323c04ce238bbbc2c53f5afa67093f30c1cd  $MSA" \
    | sha256sum -c -

echo "d6381bc6a44f2580e1996f3f041972ff0374145f1d0ee372549c23bbcc8dd60c  $TREE" \
    | sha256sum -c -

echo "7efb07d6c127fc38861db24b24831409e504a7fd82e57999a8ca5fa2e3805b6e  $MODEL" \
    | sha256sum -c -

if [[ -s "$DONE" ]]; then
    test -s "$PREFIX.raxml.bestTree"
    test -s "$PREFIX.raxml.bestModel"
    echo "Adaptive ML Run01 already completed."
    cat "$DONE"
    exit 0
fi

if [[ -s "$PREFIX.raxml.bestTree" ]]; then
    echo "Existing tree detected. Validate before restarting."
    exit 1
fi

if pgrep -x raxml-ng >/dev/null; then
    echo "ERROR: Another RAxML-NG process is running."
    exit 1
fi

echo "=================================================="
echo "BIPOLARIS - ADVANCED ADAPTIVE ML SEARCH"
echo "=================================================="

echo "Started: $(date)"
echo "Model: WAG+FC+I+R3"
echo "Taxa: 28"
echo "Orthogroups: 4997"
echo "Effective sites: 2449500"
echo "Topology optimization: adaptive"
echo "Starting tree: Preliminary Run03"
echo "Threads: 4"
echo "Seed: 12345"

free -h

raxml-ng --search \
    --msa "$MSA" \
    --model WAG+FC+I+R3 \
    --tree "$TREE" \
    --opt-topology adaptive \
    --opt-model on \
    --opt-branches on \
    --lh-epsilon 0.1 \
    --threads 4 \
    --workers 1 \
    --seed 12345 \
    --prefix "$PREFIX"

test -s "$PREFIX.raxml.bestTree"
test -s "$PREFIX.raxml.bestModel"
test -s "$PREFIX.raxml.log"

grep -q "Final LogLikelihood" "$PREFIX.raxml.log"
grep -q "Elapsed time:" "$PREFIX.raxml.log"

{
    echo "BIPOLARIS - ADAPTIVE ML RUN01"
    echo "Model: WAG+FC+I+R3"
    echo "Topology optimization: adaptive"
    echo "Taxa: 28"
    echo "Effective sites: 2449500"

    grep -E \
        'Final LogLikelihood|AIC score|Free parameters|Elapsed time' \
        "$PREFIX.raxml.log"

    echo
    echo "Optimized model:"
    cat "$PREFIX.raxml.bestModel"

    echo
    echo "Output checksums:"
    sha256sum \
        "$PREFIX.raxml.bestTree" \
        "$PREFIX.raxml.bestModel"

    echo "Execution status: PASS"
    echo "Independent tree validation: PENDING"
    echo "Completed: $(date)"

} > "$DONE.tmp"

mv "$DONE.tmp" "$DONE"

cat "$DONE"

