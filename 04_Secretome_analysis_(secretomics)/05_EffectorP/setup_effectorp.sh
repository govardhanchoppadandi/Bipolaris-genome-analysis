#!/usr/bin/env bash

set -euo pipefail

source "${CONDA_HOME:-$HOME/miniconda3}/etc/profile.d/conda.sh"

conda activate "${SECRETOME_ENV:-secretome}"

EFFECTORP_DIR="${EFFECTORP_DIR:-/mnt/d/targetp and deeploc/EffectorP_3.0.0-beta}"

cd "$EFFECTORP_DIR"

test -f EffectorP.py
test -f functions.py

python --version

java -version

if [ ! -f weka-3-8-4/weka.jar ]; then

    test -f weka-3-8-4.zip

    unzip -n weka-3-8-4.zip

fi

test -f weka-3-8-4/weka.jar

python EffectorP.py -h

echo "EffectorP 3.0 installation checks completed."
