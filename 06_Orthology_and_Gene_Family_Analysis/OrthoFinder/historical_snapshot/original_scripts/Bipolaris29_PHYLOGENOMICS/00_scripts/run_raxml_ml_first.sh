#!/usr/bin/env bash

set -euo pipefail

source "$HOME/conda/etc/profile.d/conda.sh"

conda activate bipolaris_of313

unset LD_LIBRARY_PATH
unset PYTHONPATH

export WORK="/mnt/d/Bipolaris_genomes/ORTHOFINDER/Bipolaris29_PHYLOGENOMICS"

RAX="$WORK/06_raxml"

RBA="$RAX/01_parse/Full_LG_G4.raxml.rba"

OUT="$RAX/02_ML_Full"

LOG="$WORK/09_logs"

CHECK="$WORK/10_checkpoints"

PREFIX="$OUT/Bipolaris29_ML_Run01"

mkdir -p "$OUT" "$LOG" "$CHECK"

test -s "$CHECK/CHUNK16_COMPLETE.txt"

test -s "$RBA"

if [ -s "$CHECK/CHUNK17B_COMPLETE.txt" ]; then

    echo "CHUNK 17B already completed."
    cat "$CHECK/CHUNK17B_COMPLETE.txt"
    exit 0

fi

if [ -s "$PREFIX.raxml.bestTree" ]; then

    echo "Existing best tree detected."
    echo "Inspect existing results before restarting."
    exit 0

fi

echo "======================================================"
echo "BIPOLARIS 29 - MAXIMUM LIKELIHOOD SEARCH"
echo "======================================================"

echo "Started: $(date)"
echo "Binary alignment: $RBA"
echo "Threads: 4"
echo "Workers: 1"
echo "Starting trees: pars{1}"
echo "Seed: 12345"
echo "Output prefix: $PREFIX"

echo
echo "===== AVAILABLE MEMORY ====="

free -h

echo
echo "===== START RAXML-NG ====="

raxml-ng --search \
    --msa "$RBA" \
    --model LG+G4 \
    --tree 'pars{1}' \
    --threads 4 \
    --workers 1 \
    --seed 12345 \
    --prefix "$PREFIX" \
    2>&1 | tee -a "$LOG/CHUNK17B_ML_Run01.log"

test -s "$PREFIX.raxml.bestTree"

test -s "$PREFIX.raxml.log"

echo
echo "===== MAXIMUM LIKELIHOOD OUTPUT ====="

ls -lh "$PREFIX".raxml.*

{
    echo "BIPOLARIS 29 - CHUNK 17B COMPLETE"
    echo "Starting trees: 1 parsimony tree"
    echo "Model: LG+G4"
    echo "Threads: 4"
    echo "Workers: 1"
    echo "Seed: 12345"
    echo "Best tree: $PREFIX.raxml.bestTree"
    echo "Execution log: $PREFIX.raxml.log"
    echo "Best tree SHA256:"
    sha256sum "$PREFIX.raxml.bestTree"
    echo "Search execution: PASS"
    echo "Independent tree validation: PENDING"
    echo "Completed: $(date)"
} > "$CHECK/CHUNK17B_COMPLETE.txt"

cat "$CHECK/CHUNK17B_COMPLETE.txt"

echo "CHUNK 17B SUCCESSFULLY COMPLETED."

