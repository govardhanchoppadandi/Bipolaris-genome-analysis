import os
import sys
import json
import time
import fcntl
import hashlib
import subprocess
from pathlib import Path
from datetime import datetime

sys.path.insert(0, "/home/orthovenn3/src")

from db.dao import task_dao
from db.dao import task_work_path_dao
from db.dao import task_statistic_dao

TASK = "50c893c4c1534328b9d5ae20c16bf832"

BASE = Path("/home/orthovenn3")
WORK = BASE / "work" / TASK
RESULT = BASE / "result" / TASK

INPUT = WORK / "single_copy/fasta"
MUSCLE = RESULT / "muscle"
TRIMAL = RESULT / "trimal"
PROCESSED = RESULT / "processed_fasttree"
TREE = RESULT / "fasttree"

CHECKPOINT = WORK / "phylogeny_checkpoints"

EXPECTED_FAMILIES = 5376
EXPECTED_SPECIES = 29

MUSCLE_BIN = Path("/tmp/muscle38_modern")
TRIMAL_BIN = Path("/home/conda/bin/trimal")
FASTTREE_BIN = Path("/home/conda/bin/fasttree")
FASTROOT = BASE / "bin/fastroot/FastRoot.py"

START = time.time()

def log(message):
    print(
        datetime.utcnow().strftime("[%Y-%m-%d %H:%M:%S]"),
        message,
        flush=True
    )

def require(condition, message):
    if not condition:
        raise RuntimeError(message)

def atomic_write(path, content):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(content)
    os.replace(tmp, path)

def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1048576), b""):
            h.update(block)
    return h.hexdigest()

def read_fasta(path):
    records = {}
    name = None

    with path.open() as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                name = line[1:].split()[0]

                require(
                    name not in records,
                    f"Duplicate FASTA ID: {path}: {name}"
                )

                records[name] = ""
            else:
                require(name is not None, f"Invalid FASTA: {path}")
                records[name] += line

    require(records, f"Empty FASTA: {path}")
    require(all(records.values()), f"Empty sequence: {path}")

    return records

def species_records(records):
    result = {}

    for name, sequence in records.items():
        species = name.split("|", 1)[0]

        require(
            species not in result,
            f"Duplicate species: {species}"
        )

        result[species] = sequence

    return result

def validate_alignment(path, expected_ids):
    records = read_fasta(path)

    require(
        set(records) == expected_ids,
        f"Alignment IDs changed: {path}"
    )

    lengths = {len(seq) for seq in records.values()}

    require(
        len(lengths) == 1,
        f"Unequal alignment lengths: {path}"
    )

    return records

def run(command, stdout=None):
    subprocess.run(
        [str(x) for x in command],
        check=True,
        stdout=stdout
    )

for folder in (
    MUSCLE, TRIMAL, PROCESSED, TREE, CHECKPOINT
):
    folder.mkdir(parents=True, exist_ok=True)

lock = (CHECKPOINT / "run.lock").open("w")
fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)

files = sorted(
    INPUT.glob("*.fasta"),
    key=lambda p: int(
        "".join(filter(str.isdigit, p.stem))
    )
)

require(
    len(files) == EXPECTED_FAMILIES,
    "Unexpected single-copy family count"
)

species = sorted(
    species_records(read_fasta(files[0]))
)

require(
    len(species) == EXPECTED_SPECIES,
    "Unexpected species count"
)

task = task_dao.get_task(TASK)

require(
    task.phylogenetic_model == "JTT+CAT",
    "Unexpected phylogenetic model"
)

log("Validating all single-copy input families")

for p in files:
    records = species_records(read_fasta(p))

    require(
        set(records) == set(species),
        f"Species mismatch: {p}"
    )

log("INPUT VALIDATION SUCCESSFUL")
log(f"Families: {len(files)}")
log(f"Species: {len(species)}")

task_dao.update_task_status(
    TASK,
    "Calculating the evolutionary relationship between species"
)

log("PHYLOGENETIC RECOVERY STARTED")

merged = {sp: [] for sp in species}
completed = 0
reused = 0
total_sites = 0

for source in files:

    stem = source.stem

    aln = MUSCLE / (stem + ".aln.fasta")
    trim = TRIMAL / (stem + ".trim.fasta")
    processed = PROCESSED / (stem + ".processed.fasta")
    marker = CHECKPOINT / (stem + ".json")

    input_hash = digest(source)
    expected_ids = set(read_fasta(source))

    valid = False

    if marker.exists() and aln.exists() and trim.exists():
        try:
            saved = json.loads(marker.read_text())

            require(
                saved["input_sha256"] == input_hash,
                "Input changed"
            )

            require(
                saved["alignment_sha256"] == digest(aln),
                "Alignment changed"
            )

            require(
                saved["trimmed_sha256"] == digest(trim),
                "Trimmed alignment changed"
            )

            validate_alignment(aln, expected_ids)
            validate_alignment(trim, expected_ids)

            valid = True
            reused += 1

        except Exception:
            valid = False

    if not valid:

        aln_tmp = aln.with_name(aln.name + ".tmp")
        trim_tmp = trim.with_name(trim.name + ".tmp")

        run([
            MUSCLE_BIN,
            "-in", source,
            "-out", aln_tmp,
            "-quiet",
            "-maxiters", "1",
            "-diags",
            "-sv",
            "-distance1", "kbit20_3"
        ])

        validate_alignment(aln_tmp, expected_ids)
        os.replace(aln_tmp, aln)

        run([
            TRIMAL_BIN,
            "-in", aln,
            "-out", trim_tmp,
            "-automated1"
        ])

        validate_alignment(trim_tmp, expected_ids)
        os.replace(trim_tmp, trim)

        atomic_write(marker, json.dumps({
            "input_sha256": input_hash,
            "alignment_sha256": digest(aln),
            "trimmed_sha256": digest(trim)
        }))

    records = validate_alignment(trim, expected_ids)

    atomic_write(
        processed,
        "".join(
            f">{name}\n{seq}\n"
            for name, seq in records.items()
        )
    )

    by_species = species_records(records)

    require(
        set(by_species) == set(species),
        f"Species mismatch: {trim}"
    )

    sites = len(next(iter(by_species.values())))
    total_sites += sites

    for sp in species:
        merged[sp].append(by_species[sp])

    completed += 1

    if completed % 25 == 0 or completed == len(files):
        log(
            f"Completed alignments: {completed}/{len(files)} "
            f"({completed / len(files) * 100:.2f}%) "
            f"Reused: {reused}"
        )

        atomic_write(
            RESULT / "phylogeny_progress.json",
            json.dumps({
                "stage": "Alignment and trimming",
                "completed": completed,
                "total": len(files),
                "percent": completed / len(files) * 100,
                "reused": reused,
                "validated": False
            }, indent=2)
        )

merged_file = TREE / "all_merged_file.fasta"

atomic_write(
    merged_file,
    "".join(
        f">{sp}\n{''.join(merged[sp])}\n"
        for sp in species
    )
)

validate_alignment(merged_file, set(species))

task_work_path_dao.update_task_work_path_field(
    TASK,
    "fasttree_merge_file",
    str(merged_file)
)

log(f"Concatenated alignment sites: {total_sites}")
log("Starting FastTree JTT+CAT")

atomic_write(
    RESULT / "phylogeny_progress.json",
    json.dumps({
        "stage": "FastTree",
        "completed": completed,
        "total": len(files),
        "percent": 100,
        "validated": False
    }, indent=2)
)

raw = TREE / "fasttree_results_raw.tree"
rooted = TREE / "fasttree_results_processed.tree"

raw_tmp = raw.with_name(raw.name + ".tmp")
rooted_tmp = rooted.with_name(rooted.name + ".tmp")

with raw_tmp.open("w") as handle:
    run([FASTTREE_BIN, merged_file], stdout=handle)

import treeswift

def validate_tree(path):
    tree = treeswift.read_tree_newick(str(path))

    tips = [
        str(node.label)
        for node in tree.traverse_leaves()
    ]

    require(len(tips) == EXPECTED_SPECIES, "Wrong tip count")
    require(set(tips) == set(species), "Wrong tree species")

validate_tree(raw_tmp)
os.replace(raw_tmp, raw)

log("FastTree validated: 29 species")
log("Starting FastRoot midpoint rooting")

run([
    "/home/conda/bin/python",
    FASTROOT,
    "-m", "MP",
    "-i", raw,
    "-o", rooted_tmp
])

validate_tree(rooted_tmp)
os.replace(rooted_tmp, rooted)

task_statistic_dao.update_task_statistic_field(
    TASK,
    "fast_tree_file",
    str(rooted)
)

summary = {
    "stage": "Completed",
    "completed": completed,
    "total": EXPECTED_FAMILIES,
    "percent": 100,
    "species": EXPECTED_SPECIES,
    "alignment_sites": total_sites,
    "reused": reused,
    "model": "JTT+CAT",
    "rooting": "Midpoint",
    "validated": True,
    "runtime_minutes": round((time.time()-START)/60, 2)
}

atomic_write(
    RESULT / "phylogeny_progress.json",
    json.dumps(summary, indent=2)
)

atomic_write(
    RESULT / "phylogeny_recovery_summary.json",
    json.dumps(summary, indent=2)
)

log(json.dumps(summary, indent=2))
log("PHYLOGENETIC RECOVERY SUCCESSFUL")
log("Ready for expansion and contraction analysis")
