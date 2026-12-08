import sys
import os
import json
import gzip
import tarfile
import shutil
import hashlib
import subprocess
import fcntl

from pathlib import Path
from datetime import datetime

sys.path.insert(0, "/home/orthovenn3/src")

from db.dao import task_work_path_dao
from db.dao import task_result_path_dao
from path_config import blast_make_db_path, blastp_path

TASK = "50c893c4c1534328b9d5ae20c16bf832"

twp = task_work_path_dao.get_task_work_path(TASK)
trp = task_result_path_dao.get_task_result_path(TASK)

W = Path(twp.work_folder)
R = Path(trp.result_folder)

lock = (W / "independent_recovery.lock").open("a")
fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)

stamp = datetime.now().strftime("%Y%m%d_%H%M%S")

O = R / ("independent_recovery_" + stamp)
O.mkdir(exist_ok=False)

D = O / "download"
D.mkdir()

def log(msg):
    print(datetime.now(), msg, flush=True)

def require(p):
    assert p.is_file() and p.stat().st_size > 0, str(p)

def sha(stream):
    h = hashlib.sha256()
    for chunk in iter(lambda: stream.read(1048576), b""):
        h.update(chunk)
    return h.hexdigest()

def run(args):
    subprocess.run(list(map(str, args)), check=True)

fasta = Path(trp.all_fasta_file)
require(fasta)

specs = [
    ("Orthologous analysis", "Orthogroups",
     W/"orthagogue/out.all.abc.I15", "Orthogroups.txt.gz"),

    ("Orthologous analysis", "Co-orthologs",
     W/"orthagogue/co_orthologs.abc", "Co-orthologs.txt.gz"),

    ("Orthologous analysis", "Inparalogs",
     W/"orthagogue/inparalogs.abc", "Inparalogs.txt.gz"),

    ("Orthologous analysis", "Orthologs",
     W/"orthagogue/orthologs.abc", "Orthologs.txt.gz"),

    ("Phylogenetic", "Species_phylogenetic_tree",
     R/"fasttree/fasttree_results_processed.tree",
     "Species_phylogenetic_tree.nwk.gz"),

    ("Phylogenetic", "Multiple_sequence_alignment",
     R/"fasttree/all_merged_file.fasta",
     "Multiple_sequence_alignment.fasta.gz"),

    ("Collinear", "Result_all_species_collinearity",
     R/"mcscanx/all.collinearity",
     "Result_all_species_collinearity.txt.gz")
]

for _, _, source, _ in specs:
    require(source)

single = W/"single_copy/fasta"
files = sorted(single.glob("*.fasta"))
assert len(files) == 5376

for f in files:
    require(f)

needed = (
    fasta.stat().st_size * 5
    + sum(s.stat().st_size for _, _, s, _ in specs)
    + sum(f.stat().st_size for f in files)
    + 5 * 1024**3
)

assert shutil.disk_usage(R).free > needed

log("PREFLIGHT VALIDATION PASSED")

progress = {
    "blast_validated": False,
    "archives_validated": 0,
    "archives_total": 8,
    "cafe5_validated": False,
    "task_done": False
}

def update(message):
    progress["message"] = message
    progress["updated"] = datetime.now().isoformat()

    p = R/"independent_recovery_progress.json"
    t = p.with_suffix(".tmp")
    t.write_text(json.dumps(progress, indent=2))
    os.replace(t, p)
    log(message)

update("Building BLAST database")

B = O/"blastdb"
B.mkdir()

prefix = B/"proteins"

run([
    blast_make_db_path,
    "-in", fasta,
    "-out", prefix,
    "-dbtype", "prot",
    "-parse_seqids",
    "-hash_index"
])

query = O/"validation_query.fasta"

lines = []

with fasta.open() as f:
    for line in f:
        if line.startswith(">") and lines:
            break
        lines.append(line)

assert len(lines) > 1
query.write_text("".join(lines))

hits = O/"validation_hits.tsv"

run([
    blastp_path,
    "-query", query,
    "-db", prefix,
    "-out", hits,
    "-outfmt", "6",
    "-evalue", "0.01",
    "-num_threads", "1"
])

require(hits)

task_result_path_dao.update_task_result_path_field(
    TASK, "blast_db_folder", str(prefix)
)

assert task_result_path_dao.get_task_result_path(
    TASK
).blast_db_folder == str(prefix)

progress["blast_validated"] = True
update("BLAST DATABASE VALIDATED")

downloads = {
    "Orthologous analysis": {},
    "Phylogenetic": {},
    "Collinear": {}
}

target = D/"single_copy.tar.gz"

update("Creating single-copy archive")

with tarfile.open(target, "w:gz") as t:
    for f in files:
        t.add(f, arcname="fasta/"+f.name)

with tarfile.open(target, "r:gz") as t:
    members = t.getmembers()
    assert len(members) == 5376

    for member in members:
        with t.extractfile(member) as archived:
            with (single/Path(member.name).name).open("rb") as original:
                assert sha(archived) == sha(original)

downloads["Orthologous analysis"][
    "Single_copy_clusters"
] = str(target)

progress["archives_validated"] = 1
update("Archive 1/8 validated")

for category, key, source, name in specs:

    target = D/name

    with source.open("rb") as src:
        with gzip.open(target, "wb") as dst:
            shutil.copyfileobj(src, dst, 1048576)

    with source.open("rb") as original:
        with gzip.open(target, "rb") as archived:
            assert sha(original) == sha(archived)

    downloads[category][key] = str(target)

    progress["archives_validated"] += 1

    update(
        f"Archive {progress['archives_validated']}/8 "
        f"validated: {key}"
    )

assert progress["archives_validated"] == 8

old = task_result_path_dao.get_task_result_path(TASK)

(O/"previous_download_registration.json").write_text(
    old.download_files or "{}"
)

(O/"download_manifest.json").write_text(
    json.dumps(downloads, indent=2)
)

task_result_path_dao.update_task_result_path_field(
    TASK, "download_files", json.dumps(downloads)
)

assert json.loads(
    task_result_path_dao.get_task_result_path(
        TASK
    ).download_files
) == downloads

progress["database_registered"] = True

update("INDEPENDENT RECOVERY SUCCESSFUL")

(O/"recovery_summary.json").write_text(
    json.dumps(progress, indent=2)
)

log("CAFE5-dependent results remain pending")
log(str(O))
