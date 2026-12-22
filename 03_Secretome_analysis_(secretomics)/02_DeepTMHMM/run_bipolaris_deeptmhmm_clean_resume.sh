#!/usr/bin/env bash
# Use PREDICTOR=predict.py for the original or predict_optimized.py after benchmarking.
set -uo pipefail
source "$HOME/miniconda3/etc/profile.d/conda.sh" || exit 1
conda activate secretome || exit 1
INPUT_ROOT="${INPUT_ROOT:-/mnt/d/Bipolaris_genomes/SignalP analysis}"
DEEPTMHMM_DIR="${DEEPTMHMM_DIR:-$HOME/software/DeepTMHMM/DeepTMHMM-Academic-License-v1.0}"
NEW_OUTPUT="${NEW_OUTPUT:-/mnt/d/Bipolaris_genomes/DeepTMHMM analysis}"
PREDICTOR="${PREDICTOR:-predict_optimized.py}"
LOG_ROOT="$NEW_OUTPUT/_batch_logs"
MIN_FREE_GB=5
MAX_FILES="${MAX_FILES:-0}"
[[ "$MAX_FILES" =~ ^(0|[1-9][0-9]*)$ ]] || { echo "Invalid MAX_FILES"; exit 1; }
[[ "$PREDICTOR" == predict.py || "$PREDICTOR" == predict_optimized.py ]] || exit 1
[[ -d "$INPUT_ROOT" && -d "$DEEPTMHMM_DIR" ]] || exit 1
mkdir -p "$LOG_ROOT" || exit 1
# Same lock path as the historical batch; do not delete or bypass a held lock.
exec 9>"$LOG_ROOT/.batch.lock"
flock -n 9 || { echo "ERROR: Another batch is running."; exit 1; }
cd "$DEEPTMHMM_DIR" || exit 1
STAMP=$(date +%Y%m%d_%H%M%S_%N)
BATCH_LOG="$LOG_ROOT/batch_$STAMP.log"
exec > >(tee -a "$BATCH_LOG") 2>&1
echo "Checking required models..."
for FILE in esm_model_args.pt esm_model_alphabet.pt esm_model_state_dict.pt deeptmhmm_cv_{0,1,2,3,4}.model; do
    [[ -s "$FILE" ]] || { echo "ERROR: Missing model: $FILE"; exit 1; }
    echo "FOUND: $FILE"
done
python -u -c 'import torch; print("PyTorch:", torch.__version__); print("CUDA available:", torch.cuda.is_available())' || exit 1
python "$PREDICTOR" --help >/dev/null || exit 1
check_space() {
    local AVAILABLE REQUIRED
    AVAILABLE=$(df -Pk "$NEW_OUTPUT" | awk 'NR==2 {print $4}') || return 1
    REQUIRED=$((MIN_FREE_GB * 1024 * 1024))
    if [[ ! "$AVAILABLE" =~ ^[0-9]+$ ]] || (( AVAILABLE < REQUIRED )); then
        echo "ERROR: Insufficient free disk space."; df -h "$NEW_OUTPUT"; return 1
    fi
}
validate_results() {
    local FASTA="$1" DIR="$2"
    [[ ! -L "$DIR" && -s "$DIR/predicted_topologies.3line" && -s "$DIR/TMRs.gff3" ]] || return 1
    python - "$FASTA" "$DIR/predicted_topologies.3line" <<'PY'
import sys
from Bio import SeqIO
try:
    proteins = {pid: str(r.seq).upper() for pid, r in SeqIO.to_dict(SeqIO.parse(sys.argv[1], "fasta")).items()}
    with open(sys.argv[2]) as f:
        lines = [x.strip() for x in f if x.strip()]
    if not proteins or len(lines) % 3:
        raise ValueError("Invalid prediction structure")
    predictions = {}
    for i in range(0, len(lines), 3):
        header, seq, topology = lines[i:i+3]
        if not header.startswith(">") or " | " not in header:
            raise ValueError("Invalid prediction header")
        pid, label = header[1:].rsplit(" | ", 1)
        pid = pid.split()[0]
        if pid in predictions or not seq or len(seq) != len(topology):
            raise ValueError("Duplicate ID or topology length mismatch")
        if label not in {"SP", "SP+TM", "TM", "GLOB", "BETA"}:
            raise ValueError(f"Unknown prediction class: {label}")
        predictions[pid] = seq.upper()
    if proteins != predictions:
        raise ValueError("Protein ID or sequence mismatch")
    print("VALIDATED:", len(proteins), "proteins")
except Exception as exc:
    print("VALIDATION FAILED:", exc)
    sys.exit(1)
PY
}
cleanup_results() {
    local DIR="$1" ITEM
    [[ "$(dirname "$DIR")" == "$NEW_OUTPUT" && ! -L "$DIR" && "$DIR" != "$LOG_ROOT" && "$DIR" != "$NEW_OUTPUT/_incomplete" ]] || return 1
    [[ -s "$DIR/predicted_topologies.3line" && -s "$DIR/TMRs.gff3" ]] || return 1
    echo "Storage before cleanup:"; du -sh "$DIR"
    # Delete only known DeepTMHMM-generated intermediates after validation.
    for ITEM in embeddings probabilities plot.png deeptmhmm_results.md; do
        if [[ -e "$DIR/$ITEM" || -L "$DIR/$ITEM" ]]; then rm -rf -- "$DIR/$ITEM" || return 1; fi
    done
    echo "Storage after cleanup:"; du -sh "$DIR"
    echo "Retained files:"; ls -lh "$DIR"
    if [[ $(find "$DIR" -mindepth 1 -maxdepth 1 | wc -l) -ne 2 ]]; then
        echo "Unexpected extra files retained; inspect manually."; return 1
    fi
    echo "CLEANUP SUCCESSFUL"
}
mapfile -d '' INPUTS < <(find "$INPUT_ROOT" -mindepth 2 -maxdepth 2 -type f -name signal_positive.faa -size +0c -print0 | sort -z)
TOTAL=${#INPUTS[@]}
[[ "$TOTAL" -eq 29 ]] || { echo "ERROR: Expected 29 non-empty inputs; found $TOTAL. Audit SignalP first."; exit 1; }
for FASTA in "${INPUTS[@]}"; do
    [[ -f "$(dirname "$FASTA")/signalp.done" ]] || { echo "Missing SignalP completion marker: $FASTA"; exit 1; }
done
COMPLETED=0 NEWLY_COMPLETED=0 FAILED=0 ATTEMPTED=0 INDEX=0
echo "BIPOLARIS DEEPTMHMM RESUME WITH AUTOMATIC CLEANUP"
echo "Total isolates: $TOTAL | Predictor: $PREDICTOR | Batch log: $BATCH_LOG"
for FASTA in "${INPUTS[@]}"; do
    ((INDEX+=1))
    ISOLATE=$(basename "$(dirname "$FASTA")"); NEW_DIR="$NEW_OUTPUT/$ISOLATE"
    echo "[$INDEX/$TOTAL] $ISOLATE"
    if validate_results "$FASTA" "$NEW_DIR"; then
        echo "SKIPPED: Complete results already exist."
        if cleanup_results "$NEW_DIR"; then ((COMPLETED+=1)); else ((FAILED+=1)); break; fi
        continue
    fi
    if (( MAX_FILES > 0 && ATTEMPTED >= MAX_FILES )); then echo "Requested test limit reached."; break; fi
    if ! check_space; then ((FAILED+=1)); break; fi
    if [[ -e "$NEW_DIR" || -L "$NEW_DIR" ]]; then
        RECOVERY="$NEW_OUTPUT/_incomplete"; mkdir -p "$RECOVERY" || exit 1
        BACKUP=$(mktemp -d "$RECOVERY/${ISOLATE}_${STAMP}_XXXXXX") || exit 1
        mv -- "$NEW_DIR" "$BACKUP/results" || exit 1
        echo "Previous incomplete results preserved: $BACKUP/results"
    fi
    # Original predictor requires non-existing output directory.
    ((ATTEMPTED+=1))
    ISOLATE_LOG="$LOG_ROOT/${ISOLATE}_${STAMP}.log"
    echo "Input: $FASTA"; echo "Output: $NEW_DIR"; echo "Started: $(date)"
    python -u "$PREDICTOR" --fasta "$FASTA" --output-dir "$NEW_DIR" 2>&1 | tee "$ISOLATE_LOG"
    STATUS=( "${PIPESTATUS[@]}" )
    if [[ "${STATUS[0]}" -eq 0 && "${STATUS[1]}" -eq 0 ]] && validate_results "$FASTA" "$NEW_DIR"; then
        echo "PREDICTION SUCCESSFUL: $ISOLATE"
        if cleanup_results "$NEW_DIR"; then ((NEWLY_COMPLETED+=1)); else ((FAILED+=1)); break; fi
    else
        echo "FAILED: $ISOLATE; exit status: ${STATUS[0]}; intermediate files preserved; log: $ISOLATE_LOG"
        ((FAILED+=1)); break
    fi
    echo "Current index: $INDEX/$TOTAL | Skipped: $COMPLETED | Newly completed: $NEWLY_COMPLETED | Failed: $FAILED"
    df -h "$NEW_OUTPUT"
done
printf '\nDEEPTMHMM FINAL SUMMARY\nTotal isolates: %s\nAlready completed: %s\nNewly completed: %s\nAttempted: %s\nFailed: %s\nOutput: %s\nBatch log: %s\n' "$TOTAL" "$COMPLETED" "$NEWLY_COMPLETED" "$ATTEMPTED" "$FAILED" "$NEW_OUTPUT" "$BATCH_LOG"
echo "Finished: $(date)"; df -h "$NEW_OUTPUT"
if (( FAILED > 0 )); then exit 1; fi
