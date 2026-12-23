#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/common.sh"
mkdir -p "$BASE/summary"
{
  printf 'Genome\tStatus\n'
  while IFS=$'\t' read -r genome fasta gff; do
    if complete "$genome"; then status=COMPLETE
    elif [[ -e "$BASE/results/$genome" || -e "$BASE/logs/$genome.log" ]]; then status=UNVERIFIED_OR_INCOMPLETE
    else status=PENDING; fi
    printf '%s\t%s\n' "$genome" "$status"
  done < <(tail -n +2 "$MAPPING")
} | tee "$BASE/summary/run_status.tsv"
