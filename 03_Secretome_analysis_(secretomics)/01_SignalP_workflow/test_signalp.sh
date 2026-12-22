#!/usr/bin/env bash
set -Eeuo pipefail
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate secretome
TEST=$(mktemp -d "$HOME/signalp_test.XXXXXX")
cat > "$TEST/test.faa" <<'EOF'
>test_secretory_protein
MKWVTFISLLLLFSSAYSRGVFRRDTHKSEIAHRFKDLGE
>test_nonsecretory_protein
MARGKKIGYSAPRQTKEAIEKLAKELKQK
EOF
python -m signalp.predict --fastafile "$TEST/test.faa" --organism euk \
    --output_dir "$TEST/results" --format none --mode fast --bsize 32
cat "$TEST/results/prediction_results.txt"
