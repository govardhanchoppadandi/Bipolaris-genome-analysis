#!/usr/bin/env bash
set -euo pipefail

BASE="/mnt/d/Bipolaris_genomes/Orthoven3"
DEST="$BASE/recovery_phylogeny/compatibility"
TASK="50c893c4c1534328b9d5ae20c16bf832"

BUILD=$(ls -td "$HOME"/muscle38_build.* | head -n 1)

echo "========== EXISTING SOURCE =========="
echo "$BUILD"

MAKEFILE=$(find "$BUILD" -type f \
    -iname makefile -print -quit)

if [ -z "$MAKEFILE" ]; then
    echo "ERROR: Original Makefile not found"
    exit 1
fi

cd "$(dirname "$MAKEFILE")"

echo "========== ORIGINAL MAKEFILE =========="
cat "$MAKEFILE"

echo "========== COMPILING WITH ORIGINAL MAKEFILE =========="

nice -n 19 make -j1 -f "$(basename "$MAKEFILE")"

echo "========== LOCATING EXECUTABLE =========="

BIN=$(find "$PWD" -maxdepth 2 -type f \
    -name muscle -executable -print -quit)

if [ -z "$BIN" ]; then
    echo "ERROR: Compiled executable not found"
    find "$PWD" -maxdepth 2 -type f -executable
    exit 1
fi

echo "========== HOST VERSION TEST =========="

"$BIN" -version

cp "$BIN" "$DEST/muscle38_modern"

sha256sum "$DEST/muscle38_modern" \
    | tee "$DEST/executable.sha256"

echo "========== CONTAINER TEST =========="

docker cp "$DEST/muscle38_modern" \
    orthovenn3-api:/tmp/muscle38_modern

docker exec orthovenn3-api \
    chmod 755 /tmp/muscle38_modern

docker exec orthovenn3-api \
    /tmp/muscle38_modern -version

echo "========== ALIGNMENT TEST =========="

docker exec orthovenn3-api \
    nice -n 19 /tmp/muscle38_modern \
    -in "/home/orthovenn3/work/$TASK/single_copy/fasta/cluster1154.fasta" \
    -out /tmp/cluster1154_modern.aln.fasta \
    -quiet \
    -maxiters 1 \
    -diags \
    -sv \
    -distance1 kbit20_3

echo "========== VALIDATING ALIGNMENT =========="

docker exec -i orthovenn3-api \
    /home/conda/bin/python - <<'PY'
from pathlib import Path

def fasta(path):
    records = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            assert name not in records
            records[name] = ""
        elif line.strip():
            records[name] += line.strip()
    return records

original = fasta(
    "/home/orthovenn3/work/"
    "50c893c4c1534328b9d5ae20c16bf832/"
    "single_copy/fasta/cluster1154.fasta"
)

aligned = fasta("/tmp/cluster1154_modern.aln.fasta")

assert len(original) == len(aligned) == 29
assert set(original) == set(aligned)
assert len({len(s) for s in aligned.values()}) == 1

for name, sequence in original.items():
    assert sequence.upper() == \
        aligned[name].replace("-", "").upper(), name

print("Sequences: 29/29")
print("Protein IDs: PASS")
print("Sequence preservation: PASS")
print("Alignment lengths: PASS")
print("MODERN MUSCLE VALIDATION SUCCESSFUL")
PY

echo "========== ALL TESTS PASSED =========="
