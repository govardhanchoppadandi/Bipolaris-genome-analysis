#!/usr/bin/env bash

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

source "${CONDA_HOME:-$HOME/miniconda3}/etc/profile.d/conda.sh"

ENV_NAME="${DEEPLOC_ENV_NAME:-deeploc21_recovered}"

SOFTWARE="${LOCAL_SOFTWARE_DIR:-/mnt/d/targetp and deeploc}"

DEEPLOC_DIR="$SOFTWARE/DeepLoc_local/deeploc2_package"

TARGETP_EXE="$SOFTWARE/TargetP_local/targetp-2.0/bin/targetp"

CONSTRAINTS="$HERE/deeploc21_constraints.txt"

test -f "$DEEPLOC_DIR/setup.py"
test -x "$TARGETP_EXE"
test -f "$CONSTRAINTS"

if conda activate "$ENV_NAME" 2>/dev/null; then

    echo "Existing environment found: $ENV_NAME"
    echo "Preserving installed packages."

else

    conda create -n "$ENV_NAME" python=3.9 pip -y

    conda activate "$ENV_NAME"

    python -m pip install "setuptools<81" wheel

    python -m pip install \
        "torch==1.13.1+cpu" \
        --index-url https://download.pytorch.org/whl/cpu

    python -m pip install \
        -c "$CONSTRAINTS" \
        numpy matplotlib pandas scipy Bio biopython \
        fair-esm transformers pytorch-lightning \
        torchmetrics sentencepiece onnxruntime tqdm

    cd "$DEEPLOC_DIR"

    python -m pip install \
        --no-build-isolation \
        -c "$CONSTRAINTS" \
        .

fi

python -m pip check

command -v deeploc2

deeploc2 --help

"$TARGETP_EXE" -version

python -c "import torch; print('PyTorch:', torch.__version__); print('CUDA:', torch.cuda.is_available())"

echo "DeepLoc and TargetP installation checks completed."
