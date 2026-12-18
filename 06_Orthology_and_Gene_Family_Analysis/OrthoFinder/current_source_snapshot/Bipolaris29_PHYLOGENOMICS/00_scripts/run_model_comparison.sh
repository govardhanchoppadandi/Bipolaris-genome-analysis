#!/usr/bin/env bash

set -euo pipefail

source "$HOME/conda/etc/profile.d/conda.sh"

conda activate bipolaris_of313

unset LD_LIBRARY_PATH
unset PYTHONPATH

export WORK="/mnt/d/Bipolaris_genomes/ORTHOFINDER/Bipolaris29_PHYLOGENOMICS"

RAX="$WORK/06_raxml"

MODEL_OUT="$RAX/07_Model_Comparison"

MSA="$MODEL_OUT/00_input/Bipolaris28_Model_Test.fa"

TREE="$MODEL_OUT/00_input/Bipolaris28_Model_Test.nwk"

OUT="$MODEL_OUT/01_evaluation"

CHECK="$WORK/10_checkpoints/Model_Comparison"

LOG="$WORK/09_logs"

mkdir -p "$OUT" "$CHECK" "$LOG"

test -s "$WORK/10_checkpoints/CHUNK17D7_INPUT_COMPLETE.txt"

test -s "$MSA"
test -s "$TREE"

echo "===== VERIFY INPUT CHECKSUMS ====="

echo "6378bf981c3d24e500ae5ceaca69323c04ce238bbbc2c53f5afa67093f30c1cd  $MSA" \
    | sha256sum -c -

echo "d6381bc6a44f2580e1996f3f041972ff0374145f1d0ee372549c23bbcc8dd60c  $TREE" \
    | sha256sum -c -

IDS=(
    "01_LG_G4"
    "02_LG_G8"
    "03_LG_I_G4"
    "04_LG_R4"
    "05_LG_G4_F"
    "06_WAG_G4"
    "07_JTT_G4"
)

MODELS=(
    "LG+G4"
    "LG+G8"
    "LG+I+G4"
    "LG+R4"
    "LG+G4+F"
    "WAG+G4"
    "JTT+G4"
)

echo "======================================================"
echo "BIPOLARIS - EVOLUTIONARY MODEL COMPARISON"
echo "======================================================"

echo "Started: $(date)"
echo "Candidate models: ${#MODELS[@]}"
echo "Taxa: 28"
echo "Alignment sites: 2449500"
echo "Threads: 4"
echo "Workers: 1"
echo "Topology: Fixed Run03"
echo "Model optimization: ON"
echo "Branch length optimization: ON"

for i in "${!MODELS[@]}"; do

    ID="${IDS[$i]}"

    MODEL="${MODELS[$i]}"

    PREFIX="$OUT/$ID"

    DONE="$CHECK/${ID}_COMPLETE.txt"

    echo
    echo "======================================================"
    echo "MODEL: $MODEL"
    echo "ID: $ID"
    echo "======================================================"

    if [[ -s "$DONE" ]]; then

        if [[ -s "$PREFIX.raxml.log" &&
              -s "$PREFIX.raxml.bestModel" &&
              -s "$PREFIX.raxml.bestTree" ]] &&
           grep -q "Final LogLikelihood:" "$PREFIX.raxml.log" &&
           grep -q "Elapsed time:" "$PREFIX.raxml.log"; then

            echo "Previously completed. Skipping."
            cat "$DONE"

            continue

        else

            echo "ERROR: Checkpoint exists but output is incomplete."

            exit 1

        fi

    fi

    # Recover a finished evaluation if its checkpoint
    # was not written before an interruption.

    if [[ -s "$PREFIX.raxml.log" &&
          -s "$PREFIX.raxml.bestModel" &&
          -s "$PREFIX.raxml.bestTree" ]] &&
       grep -q "Final LogLikelihood:" "$PREFIX.raxml.log" &&
       grep -q "Elapsed time:" "$PREFIX.raxml.log"; then

        echo "Completed output detected."
        echo "Recovering checkpoint without rerunning."

    else

        echo "Started: $(date)"

        free -h

        raxml-ng --evaluate \
            --msa "$MSA" \
            --tree "$TREE" \
            --model "$MODEL" \
            --opt-model on \
            --opt-branches on \
            --lh-epsilon 0.1 \
            --threads 4 \
            --workers 1 \
            --seed 12345 \
            --prefix "$PREFIX" \
            2>&1 | tee -a "$LOG/Model_${ID}.log"

    fi

    test -s "$PREFIX.raxml.log"
    test -s "$PREFIX.raxml.bestModel"
    test -s "$PREFIX.raxml.bestTree"

    grep -q "Final LogLikelihood:" "$PREFIX.raxml.log"
    grep -q "AIC score:" "$PREFIX.raxml.log"
    grep -q "Elapsed time:" "$PREFIX.raxml.log"

    {
        echo "BIPOLARIS - MODEL EVALUATION COMPLETE"
        echo "Model: $MODEL"
        echo "Model ID: $ID"
        echo "Taxa: 28"
        echo "Alignment sites: 2449500"
        echo "Threads: 4"
        echo "Fixed topology: Run03"

        grep -E \
            'Final LogLikelihood|AIC score|Free parameters|Elapsed time' \
            "$PREFIX.raxml.log"

        echo "Optimized model:"
        cat "$PREFIX.raxml.bestModel"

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

{
    echo "BIPOLARIS - CHUNK 17D7 EVALUATION COMPLETE"
    echo "Candidate models evaluated: 7"
    echo "Taxa: 28"
    echo "Effective sites: 2449500"
    echo "Execution status: PASS"
    echo "Independent model ranking: PENDING"
    echo "Completed: $(date)"

} > "$WORK/10_checkpoints/CHUNK17D7_EVALUATION_COMPLETE.txt"

cat "$WORK/10_checkpoints/CHUNK17D7_EVALUATION_COMPLETE.txt"

echo "ALL SEVEN MODEL EVALUATIONS COMPLETED."

