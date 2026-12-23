#!/usr/bin/env bash
set -euo pipefail
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export BASE="$tmp"
source "$(dirname "$0")/../scripts/common.sh"
mkdir -p "$BASE/results/example" "$BASE/logs"
printf 'html\n' > "$BASE/results/example/index.html"
printf '{}\n' > "$BASE/results/example/example.json"
printf '%s\n' 'antiSMASH status: SUCCESS' 'Exit status: 0' 'antismash --taxon fungi --cb-knownclusters --cb-general --cb-subclusters --cc-mibig' > "$BASE/logs/example.log"
complete example
! complete missing
rm "$BASE/results/example/index.html"
! complete example
echo "Resume verification test passed"
