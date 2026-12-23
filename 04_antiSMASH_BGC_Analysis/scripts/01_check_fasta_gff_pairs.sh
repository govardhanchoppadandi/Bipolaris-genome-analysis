#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/common.sh"
mkdir -p "$BASE/docs"
python "$(dirname "$0")/validate_inputs.py" "$MAPPING" "$FASTA_DIR" "$GFF_DIR" "$BASE/docs/input_validation.tsv"
