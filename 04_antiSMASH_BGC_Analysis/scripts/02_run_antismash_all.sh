#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/common.sh"
mkdir -p "$BASE"/{results,logs,backup,docs}
exec 9>"$BASE/.batch.lock"
flock -n 9 || { echo "Another batch is running"; exit 1; }
[[ "$(antismash --version)" == "antiSMASH 8.0.4" ]] || { echo "Activate antiSMASH 8.0.4 first"; exit 1; }
antismash "${OPTIONS[@]}" --check-prereqs
# Optional arguments: selected genome IDs for pilot runs.
wanted=("$@")
total=0; skipped=0; success=0; failed=0
trap 'exit 130' INT
trap 'exit 143' TERM
while IFS=$'\t' read -r genome fasta gff; do
  gff="${gff%$'\r'}"
  [[ -n "$genome" ]] || continue
  if (( ${#wanted[@]} )); then
    found=0; for id in "${wanted[@]}"; do [[ "$id" != "$genome" ]] || found=1; done
    (( found )) || continue
  fi
  total=$((total+1))
  out="$BASE/results/$genome"; log="$BASE/logs/$genome.log"
  if complete "$genome"; then
    echo "$genome: ALREADY COMPLETED — SKIPPING"; skipped=$((skipped+1)); continue
  fi
  if [[ ! -s "$FASTA_DIR/$fasta" || ! -s "$GFF_DIR/$gff" ]]; then
    echo "$genome: MISSING INPUT"; failed=$((failed+1)); continue
  fi
  stamp=$(date +%Y%m%d_%H%M%S)_$$
  [[ ! -e "$out" ]] || mv -- "$out" "$BASE/backup/${genome}_$stamp"
  [[ ! -e "$log" ]] || mv -- "$log" "$BASE/backup/${genome}_$stamp.log"
  echo "$genome: START $(date -Is)"
  if /usr/bin/time -v antismash "${OPTIONS[@]}" --genefinding-gff3 "$GFF_DIR/$gff" --cpus "$CPUS" --verbose --output-dir "$out" "$FASTA_DIR/$fasta" 2>&1 | tee "$log"; then
    if complete "$genome"; then success=$((success+1)); else failed=$((failed+1)); fi
  else
    rc=$?; failed=$((failed+1)); echo "$genome: FAILED (exit $rc)"
    if [[ "$rc" == 130 || "$rc" == 143 ]]; then exit "$rc"; fi
  fi
done < <(tail -n +2 "$MAPPING")
printf 'Selected: %s\nSkipped: %s\nNew success: %s\nFailed: %s\n' "$total" "$skipped" "$success" "$failed"
(( total > 0 && failed == 0 ))
