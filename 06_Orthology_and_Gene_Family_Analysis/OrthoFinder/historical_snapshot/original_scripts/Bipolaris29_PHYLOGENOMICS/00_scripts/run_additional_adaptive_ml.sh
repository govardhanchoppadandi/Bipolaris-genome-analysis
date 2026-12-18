#!/usr/bin/env bash

set -euo pipefail

source "$HOME/conda/etc/profile.d/conda.sh"
conda activate bipolaris_of313

unset LD_LIBRARY_PATH
unset PYTHONPATH

WORK="/mnt/d/Bipolaris_genomes/ORTHOFINDER/Bipolaris29_PHYLOGENOMICS"

RAX="$WORK/06_raxml"

MSA="$RAX/07_Model_Comparison/00_input/Bipolaris28_Model_Test.fa"

OUT="$RAX/09_Adaptive_ML_WAG"

CHECK="$WORK/10_checkpoints/Adaptive_ML_searches"

LOG="$WORK/09_logs"

mkdir -p "$OUT" "$CHECK" "$LOG"

test -s "$WORK/10_checkpoints/CHUNK17F_COMPLETE.txt"

echo "===== VERIFY ALIGNMENT CHECKSUM ====="

echo "6378bf981c3d24e500ae5ceaca69323c04ce238bbbc2c53f5afa67093f30c1cd  $MSA" \
    | sha256sum -c -

if pgrep -x raxml-ng >/dev/null; then
    echo "ERROR: Another RAxML-NG process is running."
    exit 1
fi

for RUN in 02 03 04; do

    case "$RUN" in
        02)
            START='pars{1}'
            SEED=23456
            ;;
        03)
            START='pars{1}'
            SEED=34567
            ;;
        04)
            START='rand{1}'
            SEED=45678
            ;;
    esac

    PREFIX="$OUT/Bipolaris28_Adaptive_ML_Run${RUN}"

    DONE="$CHECK/Run${RUN}_COMPLETE.txt"

    if [[ -s "$DONE" ]]; then

        test -s "$PREFIX.raxml.bestTree"
        test -s "$PREFIX.raxml.bestModel"

        echo "Run${RUN}: Already completed. Skipping."
        continue

    fi

    if [[ -s "$PREFIX.raxml.bestTree" ]]; then

        echo "Existing tree detected for Run${RUN}."
        echo "Validate existing results before restarting."
        exit 1

    fi

    echo "=========================================="
    echo "ADAPTIVE ML RUN${RUN}"
    echo "=========================================="

    echo "Starting tree: $START"
    echo "Seed: $SEED"
    echo "Started: $(date)"

    raxml-ng --search \
        --msa "$MSA" \
        --model WAG+FC+I+R3 \
        --tree "$START" \
        --opt-topology adaptive \
        --opt-model on \
        --opt-branches on \
        --lh-epsilon 0.1 \
        --threads 4 \
        --workers 1 \
        --seed "$SEED" \
        --prefix "$PREFIX" \
        2>&1 | tee -a "$LOG/CHUNK17G_Run${RUN}.log"

    test -s "$PREFIX.raxml.bestTree"
    test -s "$PREFIX.raxml.bestModel"
    test -s "$PREFIX.raxml.log"

    grep -q "Final LogLikelihood" "$PREFIX.raxml.log"
    grep -q "Elapsed time:" "$PREFIX.raxml.log"

    {
        echo "Adaptive ML Run${RUN}"
        echo "Starting tree: $START"
        echo "Seed: $SEED"
        echo "Model: WAG+FC+I+R3"

        grep -E \
            'Final LogLikelihood|AIC score|Free parameters|Elapsed time' \
            "$PREFIX.raxml.log"

        echo
        echo "Output checksums:"

        sha256sum \
            "$PREFIX.raxml.bestTree" \
            "$PREFIX.raxml.bestModel"

        echo "Execution status: PASS"
        echo "Completed: $(date)"

    } > "$DONE.tmp"

    mv "$DONE.tmp" "$DONE"

    cat "$DONE"

done

for RUN in 02 03 04; do
    test -s "$CHECK/Run${RUN}_COMPLETE.txt"
done

{
    echo "CHUNK17G EXECUTION COMPLETE"
    echo "Additional adaptive ML searches: 3"
    echo "Independent tree validation: PENDING"
    echo "Completed: $(date)"
} > "$WORK/10_checkpoints/CHUNK17G_COMPLETE.txt.tmp"

mv "$WORK/10_checkpoints/CHUNK17G_COMPLETE.txt.tmp" \
   "$WORK/10_checkpoints/CHUNK17G_COMPLETE.txt"

echo "ALL ADDITIONAL ADAPTIVE ML SEARCHES COMPLETED"

