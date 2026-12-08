import os
import sys
import json
import time
import shutil
import fcntl
import subprocess
from pathlib import Path
from datetime import datetime
from itertools import combinations_with_replacement
from collections import Counter

sys.path.insert(0, "/home/orthovenn3/src")

from db.dao import task_dao
from db.dao import task_work_path_dao
from db.dao import task_result_path_dao
from db.dao import collinear_dao
from pipeline import gff_feather
from path_config import mcscanx_path
import pyarrow.feather as feather

TASK = "50c893c4c1534328b9d5ae20c16bf832"

EXPECTED_GENOMES = 29
EXPECTED_GENES = 308532
EXPECTED_PAIRS = 435

started = time.time()


def log(message):
    print(
        datetime.now().strftime("[%Y-%m-%d %H:%M:%S]"),
        message,
        flush=True
    )


def concatenate(inputs, output):
    with open(output, "wb") as out:
        for path in inputs:
            with open(path, "rb") as src:
                shutil.copyfileobj(src, out)


def validate_collinearity(path):
    if not path.is_file():
        raise RuntimeError(f"Missing output: {path}")

    if path.stat().st_size == 0:
        raise RuntimeError(f"Empty output: {path}")

    blocks = 0
    anchors = 0

    with path.open() as f:
        for line in f:
            if line.startswith("## Alignment"):
                blocks += 1
            elif line.strip() and not line.startswith("#"):
                anchors += 1

    return blocks, anchors


task = task_dao.get_task(TASK)
twp = task_work_path_dao.get_task_work_path(TASK)
trp = task_result_path_dao.get_task_result_path(TASK)

assert task is not None
assert task.collinear
assert task.ortho_type == "ortho_mcl"

fastas = json.loads(task.sp_fasta)
gffs = json.loads(task.sp_gff)

species = sorted(fastas)
diamond = Path(twp.diamond_result_folder)

assert len(species) == EXPECTED_GENOMES
assert set(fastas) == set(gffs)

assert Path(mcscanx_path).is_file()
assert os.access(mcscanx_path, os.X_OK)

work = Path(twp.work_folder) / "mcscanx"
result = Path(trp.result_folder) / "mcscanx"

work.mkdir(parents=True, exist_ok=True)
result.mkdir(parents=True, exist_ok=True)

lock = open(work / "recovery.lock", "a")

try:
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
except BlockingIOError:
    raise RuntimeError("Another collinearity recovery is running")

pairs = list(combinations_with_replacement(species, 2))
assert len(pairs) == EXPECTED_PAIRS

expected_names = {
    a + "-vs-" + b for a, b in pairs
}

log("=" * 60)
log("STAGE 3: MCScanX COLLINEARITY RECOVERY")
log(f"Task: {TASK}")
log(f"Genomes: {len(species)}")
log(f"Comparisons: {len(pairs)}")

# Validate all input files before starting.

gene_total = 0
expected_gene_counts = {}

for sp in species:
    path = Path(gffs[sp])
    assert path.is_file(), path

    seen = set()

    with path.open() as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")

            assert len(fields) == 5, (sp, fields)
            assert fields[0].startswith(sp + "|")
            assert fields[1].startswith(sp + "|")
            assert int(fields[2]) <= int(fields[3])
            assert fields[1] not in seen

            seen.add(fields[1])

    expected_gene_counts[sp] = len(seen)
    gene_total += len(seen)

assert gene_total == EXPECTED_GENES

for a in species:
    for b in species:
        path = diamond / (a + "-vs-" + b)

        assert path.is_file(), path
        assert path.stat().st_size > 0, path

# Check merged GFF required by the original Feather converter.

merged_gff = Path(twp.all_gff_file)
assert merged_gff.is_file()

merged_counts = Counter()

with merged_gff.open() as f:
    for line in f:
        if not line.strip() or line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")
        assert len(fields) == 5

        sp = fields[1].split("|", 1)[0]
        merged_counts[sp] += 1

assert dict(merged_counts) == expected_gene_counts

log(f"Validated GFF records: {gene_total}")
log("Validated directional DIAMOND files: 841")
log("Merged GFF validation successful")

# Refuse unexpected or duplicate existing database records.

existing = collinear_dao.get_collinears(TASK)
existing_counts = Counter(row.ab_name for row in existing)

assert all(
    name in expected_names
    for name in existing_counts
)

assert all(
    count == 1
    for count in existing_counts.values()
)

task_work_path_dao.update_task_work_path_field(
    TASK, "mcscanx_folder", str(work)
)

# Update website using the original registered status.

status = "Calculating collinearity scores between species"

task_dao.update_task_status(TASK, status)

updated = task_dao.get_task(TASK)

assert updated.status == status
assert int(updated.percent) == 77

log("Website progress updated to 77%")

completed = 0
total_blocks = 0
total_anchors = 0
reused = 0

for index, (a, b) in enumerate(pairs, 1):

    name = a + "-vs-" + b
    reverse = b + "-vs-" + a

    pair_work = work / name
    pair_work.mkdir(exist_ok=True)

    output = result / (name + ".collinear")
    checkpoint = pair_work / "completed.json"

    log(f"[{index}/{EXPECTED_PAIRS}] {name}")

    # Reuse only previously checkpointed outputs.

    if checkpoint.is_file() and output.is_file():

        metadata = json.loads(checkpoint.read_text())

        assert metadata["pair"] == name
        assert metadata["size"] == output.stat().st_size

        blocks, anchors = validate_collinearity(output)

        assert blocks == metadata["blocks"]
        assert anchors == metadata["anchors"]

        reused += 1
        log("Reusing completed comparison")

    else:

        # Remove only incomplete temporary files for this pair.
        # Never delete original GFF or DIAMOND inputs.

        for filename in [
            "all.blast",
            "all.gff",
            "all.collinearity"
        ]:
            path = pair_work / filename

            if path.is_symlink() or path.is_file():
                path.unlink()

        blast_file = pair_work / "all.blast"
        gff_file = pair_work / "all.gff"

        if a == b:

            blast_file.symlink_to(diamond / name)
            gff_file.symlink_to(Path(gffs[a]))

        else:

            concatenate(
                [diamond / name, diamond / reverse],
                blast_file
            )

            concatenate(
                [Path(gffs[a]), Path(gffs[b])],
                gff_file
            )

        pair_log = pair_work / "mcscanx.log"

        with pair_log.open("w") as stream:

            subprocess.run(
                [
                    mcscanx_path,
                    str(pair_work / "all"),
                    "-a"
                ],
                cwd=str(pair_work),
                stdout=stream,
                stderr=subprocess.STDOUT,
                check=True
            )

        generated = pair_work / "all.collinearity"

        blocks, anchors = validate_collinearity(generated)

        # Publish output only after successful execution.

        temporary = result / (name + ".collinear.tmp")

        shutil.copyfile(generated, temporary)
        os.replace(temporary, output)

        metadata = {
            "pair": name,
            "size": output.stat().st_size,
            "blocks": blocks,
            "anchors": anchors
        }

        temporary_checkpoint = pair_work / "completed.tmp"

        temporary_checkpoint.write_text(
            json.dumps(metadata, indent=2)
        )

        os.replace(temporary_checkpoint, checkpoint)

    # Register each validated result without duplicate rows.

    row = collinear_dao.get_collinear(TASK, name)

    if row is None:

        collinear_dao.add_collinear(
            TASK, name, str(output)
        )

    elif row.ab_file != str(output):

        collinear_dao.update_collinear_field(
            TASK, name, "ab_file", str(output)
        )

    row = collinear_dao.get_collinear(TASK, name)

    assert row is not None
    assert row.ab_file == str(output)

    # Remove temporary pair inputs to save disk space.

    for filename in [
        "all.blast",
        "all.gff",
        "all.collinearity"
    ]:
        path = pair_work / filename

        if path.is_symlink() or path.is_file():
            path.unlink()

    completed += 1
    total_blocks += blocks
    total_anchors += anchors

    log(
        f"Completed: {completed}/{EXPECTED_PAIRS} | "
        f"Blocks: {blocks} | Anchors: {anchors}"
    )

assert completed == EXPECTED_PAIRS

# Validate database registrations.

rows = collinear_dao.get_collinears(TASK)

assert len(rows) == EXPECTED_PAIRS
assert {row.ab_name for row in rows} == expected_names

# Merge only the expected comparison outputs.

log("Merging collinearity results")

all_output = result / "all.collinearity"
temporary = result / "all.collinearity.tmp"

pair_outputs = [
    result / (a + "-vs-" + b + ".collinear")
    for a, b in pairs
]

concatenate(pair_outputs, temporary)

merged_blocks, merged_anchors = validate_collinearity(
    temporary
)

assert merged_blocks == total_blocks
assert merged_anchors == total_anchors

os.replace(temporary, all_output)

task_result_path_dao.update_task_result_path_field(
    TASK,
    "all_collinearity_file",
    str(all_output)
)

# Generate original OrthoVenn3-compatible Feather file.

log("Generating GFF Feather database")

feather_file = gff_feather.gff2feather(TASK)

assert feather_file
assert Path(feather_file).is_file()

df = feather.read_feather(feather_file)

assert len(df) == EXPECTED_GENES
assert dict(Counter(df["sp_name"])) == expected_gene_counts

assert not df.duplicated(
    subset=["sp_name", "gene_id"]
).any()

trp = task_result_path_dao.get_task_result_path(TASK)

assert trp.all_collinearity_file == str(all_output)
assert trp.all_gff_feather_file == feather_file

summary = {
    "genomes": len(species),
    "comparisons": completed,
    "reused_comparisons": reused,
    "collinearity_blocks": total_blocks,
    "anchor_records": total_anchors,
    "feather_records": len(df),
    "runtime_minutes": round(
        (time.time() - started) / 60, 2
    )
}

(result / "recovery_summary.json").write_text(
    json.dumps(summary, indent=2)
)

log("=" * 60)
log("COLLINEARITY RECOVERY SUCCESSFUL")

for key, value in summary.items():
    log(f"{key}: {value}")

log("Original GFF, DIAMOND and MCL inputs preserved")
log("Ready for evolutionary relationship analysis")
log("=" * 60)

