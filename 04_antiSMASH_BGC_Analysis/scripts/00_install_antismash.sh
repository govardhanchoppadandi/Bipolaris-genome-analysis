#!/usr/bin/env bash
set -euo pipefail
# Requires Linux x86_64, curl, tar and available storage.
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
mkdir -p "$HOME/bin"
if [[ ! -x "$HOME/bin/micromamba" ]]; then
  tmp=$(mktemp -d)
  trap 'rm -rf "$tmp"' EXIT
  curl -fL --retry 5 https://micro.mamba.pm/api/micromamba/linux-64/2.10.0 -o "$tmp/micromamba.tar.bz2"
  tar -xjf "$tmp/micromamba.tar.bz2" -C "$tmp" bin/micromamba
  install "$tmp/bin/micromamba" "$HOME/bin/micromamba"
fi
"$HOME/bin/micromamba" create -n antismash -c conda-forge -c bioconda --strict-channel-priority antismash=8.0.4 -y
"$HOME/bin/micromamba" run -n antismash antismash --version
"$HOME/bin/micromamba" run -n antismash download-antismash-databases
"$HOME/bin/micromamba" run -n antismash antismash --prepare-data
"$HOME/bin/micromamba" run -n antismash antismash --taxon fungi --cb-knownclusters --cb-general --cb-subclusters --cc-mibig --check-prereqs
