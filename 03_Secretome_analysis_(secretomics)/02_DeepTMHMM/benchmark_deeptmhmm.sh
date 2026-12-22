#!/usr/bin/env bash
# Stop the production batch before starting this comparison.
set -Eeuo pipefail
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate secretome
MODEL_ROOT="${DEEPTMHMM_DIR:-$HOME/software/DeepTMHMM/DeepTMHMM-Academic-License-v1.0}"
SOURCE="${BENCHMARK_FASTA:-/mnt/d/Bipolaris_genomes/SignalP analysis/Bipsor_BRIP10943a/signal_positive.faa}"
TEST_ROOT="$HOME/deeptmhmm_optimization_test"
mkdir -p "$TEST_ROOT"
TEST_RUN=$(mktemp -d "$TEST_ROOT/test.XXXXXX")
python - "$SOURCE" "$TEST_RUN/test20.faa" <<'PY'
from Bio import SeqIO
import sys
records = list(SeqIO.parse(sys.argv[1], "fasta"))
if len(records) < 20:
    raise SystemExit("At least 20 test proteins required")
SeqIO.write(records[:20], sys.argv[2], "fasta")
PY
cd "$MODEL_ROOT"
python -m py_compile predict_optimized.py utils_optimized.py
echo "Original predictor:"
time python -u predict.py --fasta "$TEST_RUN/test20.faa" --output-dir "$TEST_RUN/original"
echo "Optimized predictor:"
time python -u predict_optimized.py --fasta "$TEST_RUN/test20.faa" --output-dir "$TEST_RUN/optimized"
diff -s "$TEST_RUN/original/predicted_topologies.3line" "$TEST_RUN/optimized/predicted_topologies.3line"
diff -s "$TEST_RUN/original/TMRs.gff3" "$TEST_RUN/optimized/TMRs.gff3"
echo "Test output: $TEST_RUN"
