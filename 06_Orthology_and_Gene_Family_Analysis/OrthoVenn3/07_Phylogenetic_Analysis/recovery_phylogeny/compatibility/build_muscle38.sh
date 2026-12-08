#!/usr/bin/env bash
set -euo pipefail

BASE="/mnt/d/Bipolaris_genomes/Orthoven3"
DEST="$BASE/recovery_phylogeny/compatibility"
BUILD=$(mktemp -d "$HOME/muscle38_build.XXXXXX")
TASK="50c893c4c1534328b9d5ae20c16bf832"

URL="https://mirrors.edge.kernel.org/ubuntu/pool/universe/m/muscle/muscle_3.8.31.orig.tar.gz"

echo "========== DOWNLOADING SOURCE =========="

cd "$BUILD"

wget -O muscle_source.tar.gz "$URL"

sha256sum muscle_source.tar.gz \
    | tee "$DEST/source.sha256"

tar -xzf muscle_source.tar.gz

SOURCE=$(find "$BUILD" -name muscle.cpp -print -quit)

if [ -z "$SOURCE" ]; then
    SOURCE=$(find "$BUILD" -name main.cpp -print -quit)
fi

test -n "$SOURCE"

cd "$(dirname "$SOURCE")"

echo "========== COMPILING MUSCLE =========="

g++ --version | head -n 1

nice -n 19 g++ \
    -std=gnu++98 \
    -O2 \
    -DNDEBUG \
    -static-libgcc \
    -static-libstdc++ \
    ./*.cpp \
    -o muscle38_modern \
    -lm

echo "========== HOST VERSION TEST =========="

./muscle38_modern -version

file muscle38_modern
ldd muscle38_modern

cp muscle38_modern "$DEST/"
cp muscle_source.tar.gz "$DEST/" 2>/dev/null || \
    cp "$BUILD/muscle_source.tar.gz" "$DEST/"

sha256sum "$DEST/muscle38_modern" \
    | tee "$DEST/executable.sha256"

echo "========== COPYING INTO CONTAINER =========="

docker cp "$DEST/muscle38_modern" \
    orthovenn3-api:/tmp/muscle38_modern

docker exec orthovenn3-api \
    chmod 755 /tmp/muscle38_modern

echo "========== CONTAINER VERSION TEST =========="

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

print("Protein sequences: 29/29")
print("Protein identifiers: PASS")
print("Sequence preservation: PASS")
print("Alignment lengths: PASS")
print("MODERN MUSCLE VALIDATION SUCCESSFUL")
PY

echo "========== ALL TESTS PASSED =========="
