#!/usr/bin/env bash
MODULE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
source "$MODULE/config/project.env"
MAPPING="$MODULE/config/genome_mapping.tsv"
OPTIONS=(--taxon fungi --cb-knownclusters --cb-general --cb-subclusters --cc-mibig)
complete() {
  local genome="$1" out="$BASE/results/$1" log="$BASE/logs/$1.log" flag
  [[ -s "$out/index.html" && -s "$log" ]] || return 1
  grep -q 'antiSMASH status: SUCCESS' "$log" && grep -q 'Exit status: 0' "$log" || return 1
  for flag in --taxon --cb-knownclusters --cb-general --cb-subclusters --cc-mibig; do
    grep -q -- "$flag" "$log" || return 1
  done
  [[ -n "$(find "$out" -maxdepth 1 -type f -name '*.json' -size +0c -print -quit)" ]]
}
