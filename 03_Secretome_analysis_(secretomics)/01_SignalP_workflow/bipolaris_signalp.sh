#!/usr/bin/env bash
# Original sequential SignalP workflow; corrected TSV extraction and strict ID checks.
set -Eeuo pipefail
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate secretome

BASE="${BASE:-/mnt/d/Bipolaris_genomes/ALL BIPOLARIS.sorakaina_proteins}"
OUT="${OUT:-/mnt/d/Bipolaris_genomes/SignalP analysis}"
HERE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
HELPER="$HERE/signalp_fastas.py"
[[ -d "$BASE" ]] || { echo "ERROR: Input folder not found: $BASE"; exit 1; }
mkdir -p "$OUT"
exec 9>"$OUT/.signalp.lock"
flock -n 9 || { echo "ERROR: Another SignalP batch is running."; exit 1; }
shopt -s nullglob
FILES=("$BASE"/*.faa "$BASE"/*.fasta "$BASE"/*.fa "$BASE"/*.FAA "$BASE"/*.FASTA "$BASE"/*.FA)
TOTAL=${#FILES[@]}
(( TOTAL > 0 )) || { echo "ERROR: No FASTA files found."; exit 1; }
declare -A SEEN
for PROT in "${FILES[@]}"; do
    NAME=$(basename "$PROT"); NAME="${NAME%.*}"
    [[ -z "${SEEN[$NAME]+x}" ]] || { echo "Duplicate output name: $NAME"; exit 1; }
    SEEN[$NAME]="$PROT"
done
COMPLETED=0 SKIPPED=0 FAILED=0 COUNT=0
echo "SIGNALP 6 - VALIDATED FUNCTIONAL ANALYSIS"
echo "Input files: $TOTAL | Input: $BASE | Output: $OUT"
for PROT in "${FILES[@]}"; do
    COUNT=$((COUNT+1))
    NAME=$(basename "$PROT"); NAME="${NAME%.*}"
    DIR="$OUT/$NAME"; SIGOUT="$DIR/signalp"; SP="$DIR/signal_positive.faa"; DONE="$DIR/signalp.done"
    mkdir -p "$DIR"
    INPUT_SIZE=$(stat -c %s "$PROT"); INPUT_MTIME=$(stat -c %Y "$PROT")
    if [[ -f "$DONE" && -s "$SIGOUT/prediction_results.txt" && -f "$SP" ]] &&
       grep -Fxq "INPUT_SIZE=$INPUT_SIZE" "$DONE" &&
       grep -Fxq "INPUT_MTIME=$INPUT_MTIME" "$DONE"; then
        # Audit/repair legacy outputs separately before resuming (see README).
        SKIPPED=$((SKIPPED+1)); echo "[$COUNT/$TOTAL] SKIP: $NAME (already completed)"; continue
    fi
    echo "[$COUNT/$TOTAL] Processing: $NAME"
    TMP=$(mktemp -d "$DIR/.signalp_tmp.XXXXXX")
    TMP_SIG="$TMP/signalp"; TMP_INPUT="$TMP/validated_input.faa"; TMP_SP="$TMP/signal_positive.faa"; TMP_LOG="$TMP/signalp.log"
    mkdir -p "$TMP_SIG"
    record_failure() {
        FAILED=$((FAILED+1))
        mv "$TMP" "$DIR/signalp_failed_$(date +%Y%m%d_%H%M%S_%N)"
        echo "FAILED: $NAME ($1)"
    }
    # Step 1: validate and clean only a temporary copy of input.
    if ! python "$HELPER" clean "$PROT" "$TMP_INPUT" > "$TMP/validation.log" 2>&1; then
        record_failure VALIDATION; continue
    fi
    cat "$TMP/validation.log"
    # Step 2: tested parameters.
    if ! python -m signalp.predict --fastafile "$TMP_INPUT" --organism euk \
        --output_dir "$TMP_SIG" --format none --mode fast --bsize 32 > "$TMP_LOG" 2>&1; then
        record_failure PREDICTION; continue
    fi
    if [[ ! -s "$TMP_SIG/prediction_results.txt" ]]; then
        record_failure MISSING_PREDICTIONS; continue
    fi
    # Step 3: tab-separated parser; validate all IDs, not just SP positives.
    if ! python "$HELPER" extract "$TMP_INPUT" "$TMP_SIG/prediction_results.txt" "$TMP_SP" > "$TMP/extraction.log" 2>&1; then
        record_failure EXTRACTION; continue
    fi
    cat "$TMP/extraction.log"
    if [[ $(stat -c %s "$PROT") != "$INPUT_SIZE" || $(stat -c %Y "$PROT") != "$INPUT_MTIME" ]]; then
        record_failure INPUT_CHANGED; continue
    fi
    # Step 4: preserve previously published results, then publish success.
    BACKUP="$DIR/backup_$(date +%Y%m%d_%H%M%S_%N)"
    for OLD in "$DONE" "$SIGOUT" "$SP" "$DIR/signalp.log" "$DIR/validation.log" "$DIR/extraction.log"; do
        if [[ -e "$OLD" ]]; then mkdir -p "$BACKUP"; mv "$OLD" "$BACKUP/"; fi
    done
    mv "$TMP_SIG" "$SIGOUT"; mv "$TMP_SP" "$SP"; mv "$TMP_LOG" "$DIR/signalp.log"
    mv "$TMP/validation.log" "$TMP/extraction.log" "$DIR/"
    rm -f -- "$TMP_INPUT"; rmdir "$TMP"
    { echo "INPUT_SIZE=$INPUT_SIZE"; echo "INPUT_MTIME=$INPUT_MTIME"; echo "VALIDATION=completed"; echo "COMPLETED=$(date)"; } > "$DONE"
    COMPLETED=$((COMPLETED+1)); echo "COMPLETED: $NAME"
done
printf '\nSIGNALP RUN SUMMARY\nTotal input files: %s\nNewly completed: %s\nAlready completed/skipped: %s\nFailed: %s\nOutput folder: %s\n' "$TOTAL" "$COMPLETED" "$SKIPPED" "$FAILED" "$OUT"
(( FAILED == 0 ))
