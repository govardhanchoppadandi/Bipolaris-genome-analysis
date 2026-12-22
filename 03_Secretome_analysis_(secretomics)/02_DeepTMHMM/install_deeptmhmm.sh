#!/usr/bin/env bash
set -Eeuo pipefail
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate secretome
ZIP="${DEEPTMHMM_ARCHIVE:-/mnt/c/Users/Admin/Documents/DeepTMHMM-Academic-License-v1.0.zip}"
ROOT="$HOME/software/DeepTMHMM"
mkdir -p "$ROOT"
unzip -n "$ZIP" -d "$ROOT"
cd "$ROOT/DeepTMHMM-Academic-License-v1.0"
# Preserve SignalP's existing core dependencies. Do not install the vendor's old torch pin.
python -m pip install "fair-esm==0.4.0" "PeptideBuilder==1.1.0" "h5py==3.7.0" "future==0.18.2" "tqdm==4.64.1" "matplotlib==3.9.4"
python -m pip check
# Plotting compatibility: preserve original and change only the style name.
python - <<'PY'
from pathlib import Path
p = Path("predict.py")
text = p.read_text()
backup = Path("predict_original.py")
if not backup.exists():
    backup.write_text(text)
updated = text.replace("'seaborn-whitegrid'", "'seaborn-v0_8-whitegrid'")
compile(updated, str(p), "exec")
p.write_text(updated)
PY
python predict.py --help
