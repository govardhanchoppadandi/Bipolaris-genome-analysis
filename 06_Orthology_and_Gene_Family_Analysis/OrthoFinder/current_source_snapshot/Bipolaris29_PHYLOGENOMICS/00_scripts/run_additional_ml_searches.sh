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

mkdir -p "$OUT" "$LOG" "$CHECK/ML_searches"

test -s "$CHECK/CHUNK17C_COMPLETE.txt"
test -s "$RBA"

EXPECTED_HASH="36a7bfa33b9376aa5b093f2650f7af123d676e85277255848ab870c98c1ad8b6"

ACTUAL_HASH=$(sha256sum "$RBA" | awk '{print $1}')

if [[ "$ACTUAL_HASH" != "$EXPECTED_HASH" ]]; then
    echo "ERROR: Binary alignment checksum mismatch."
    exit 1
fi

echo "======================================================"
echo "BIPOLARIS 29 - ADDITIONAL ML SEARCHES"
echo "======================================================"

echo "Started: $(date)"
echo "Binary alignment checksum: PASS"
echo "Additional searches: 5"
echo "Threads per search: 4"
echo "Concurrent workers: 1"

RUNS=(02 03 04 05 06)
SEEDS=(23456 34567 45678 56789 67890)
TREES=('pars{1}' 'pars{1}' 'rand{1}' 'rand{1}' 'rand{1}')

for i in "${!RUNS[@]}"; do

    RUN="${RUNS[$i]}"
    SEED="${SEEDS[$i]}"
    TREE="${TREES[$i]}"

    PREFIX="$OUT/Bipolaris29_ML_Run${RUN}"

    MARKER="$CHECK/ML_searches/Run${RUN}_COMPLETE.txt"

    echo
    echo "======================================================"
    echo "ML SEARCH RUN $RUN"
    echo "======================================================"

    if [[ -s "$MARKER" &&
          -s "$PREFIX.raxml.bestTree" &&
          -s "$PREFIX.raxml.bestModel" &&
          -s "$PREFIX.raxml.log" ]] &&
       grep -q "Final LogLikelihood:" "$PREFIX.raxml.log"
    then
        echo "Run $RUN already completed. Skipping."
        continue
    fi

    if [[ -s "$PREFIX.raxml.bestTree" ]] &&
       ! grep -q "Final LogLikelihood:" "$PREFIX.raxml.log"
    then
        echo "Existing tree without confirmed completion."
        echo "Inspect Run $RUN before proceeding."
        exit 1
    fi

    echo "Starting tree: $TREE"
    echo "Random seed: $SEED"
    echo "Started: $(date)"

    free -h

    if [[ ! -s "$PREFIX.raxml.bestTree" ]]; then

        raxml-ng --search \
            --msa "$RBA" \
            --tree "$TREE" \
            --threads 4 \
            --workers 1 \
            --seed "$SEED" \
            --prefix "$PREFIX" \
            2>&1 | tee -a "$LOG/CHUNK17D_ML_Run${RUN}.log"

    fi

    test -s "$PREFIX.raxml.bestTree"
    test -s "$PREFIX.raxml.bestModel"
    test -s "$PREFIX.raxml.log"

    grep -q "Final LogLikelihood:" "$PREFIX.raxml.log"

    {
        echo "BIPOLARIS 29 - ML RUN $RUN COMPLETE"
        echo "Starting tree: $TREE"
        echo "Seed: $SEED"
        echo "Threads: 4"
        echo "Workers: 1"
        grep "Final LogLikelihood:" "$PREFIX.raxml.log"
        grep "Elapsed time:" "$PREFIX.raxml.log"
        echo "Tree SHA256:"
        sha256sum "$PREFIX.raxml.bestTree"
        echo "Completed: $(date)"
    } > "$MARKER"

    cat "$MARKER"

done

{
    echo "BIPOLARIS 29 - CHUNK 17D.2 COMPLETE"
    echo "Additional ML searches: 5"
    echo "Total ML searches: 6"
    echo "Execution status: PASS"
    echo "Independent topology validation: PENDING"
    echo "Completed: $(date)"
} > "$CHECK/CHUNK17D2_COMPLETE.txt"

cat "$CHECK/CHUNK17D2_COMPLETE.txt"

