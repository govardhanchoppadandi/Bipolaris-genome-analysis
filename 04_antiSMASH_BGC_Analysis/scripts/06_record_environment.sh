#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/common.sh"
mkdir -p "$BASE/docs"
{ date -Is; antismash --version; python --version; diamond version; nproc; uname -srm; } > "$BASE/docs/software_versions.txt"
antismash --help-showall > "$BASE/docs/antismash_8.0.4_options.txt"
"$HOME/bin/micromamba" list -n antismash > "$BASE/docs/antismash_conda_environment.txt"
"$HOME/bin/micromamba" env export -n antismash > "$BASE/docs/antismash_environment.yml"
