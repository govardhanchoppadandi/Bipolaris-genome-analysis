#!/usr/bin/env bash
# Obtain the licensed Fast archive yourself first. Do not distribute model weights.
set -Eeuo pipefail
source "$HOME/miniconda3/etc/profile.d/conda.sh"
if ! conda env list | awk '$1=="secretome"{found=1} END{exit !found}'; then
    conda create -n secretome python=3.9 -y
fi
conda activate secretome
ARCHIVE="${SIGNALP_ARCHIVE:-/mnt/c/Users/Admin/Documents/signalp-6.0i.fast.tar.gz}"
mkdir -p "$HOME/software"
[[ -f "$ARCHIVE" ]] || { echo "Download SignalP fast archive first: $ARCHIVE"; exit 1; }
tar -xzf "$ARCHIVE" -C "$HOME/software"
PACKAGE="$HOME/software/signalp6_fast/signalp-6-package"
python -m pip install "numpy==1.26.4" "biopython==1.85"
python -m pip install "$PACKAGE"
cd "$HOME"
SIGNALP_DIR=$(python -c 'import signalp; print(signalp.__path__[0])')
MODEL=$(find "$HOME/software/signalp6_fast" -type f -name distilled_model_signalp6.pt -print -quit)
[[ -n "$MODEL" && -s "$MODEL" ]] || { echo "Fast model not found; inspect the archive."; exit 1; }
mkdir -p "$SIGNALP_DIR/model_weights"
cp -v "$MODEL" "$SIGNALP_DIR/model_weights/"
python -m pip check
python -m signalp.predict --help
