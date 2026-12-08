import os
import sys
import json
import time
import traceback
from collections import Counter

sys.path.insert(0, "/home/orthovenn3/src")

from db.dao import (
    task_dao,
    task_work_path_dao,
    task_result_path_dao,
    task_statistic_dao,
    overlap_dao,
    single_copy_dao
)

from pipeline import overlap
from pipeline import overlap_statistic
from pipeline import cluster_statistic
from util import file_util

TASK = "50c893c4c1534328b9d5ae20c16bf832"

EXPECTED_GENOMES = 29
EXPECTED_CLUSTERS = 14045
EXPECTED_PROTEINS = 304536
EXPECTED_PATTERNS = 1794
EXPECTED_CORE = 6386
EXPECTED_SINGLE_COPY = 5376

def log(message):
    print(
        time.strftime("[%Y-%m-%d %H:%M:%S]"),
        message,
        flush=True
    )

task = task_dao.get_task(TASK)
twp = task_work_path_dao.get_task_work_path(TASK)
trp = task_result_path_dao.get_task_result_path(TASK)

species = list(json.loads(task.sp_fasta).keys())
cluster_file = twp.protein_clustering_file

# --------------------------------------------------
# SAFETY CHECKS
# --------------------------------------------------

assert len(species) == EXPECTED_GENOMES
assert os.path.isfile(cluster_file)
assert task.ortho_type == "ortho_mcl"

if overlap_dao.get_overlaps(TASK):
    raise RuntimeError(
        "Existing overlap database records detected. "
        "Stopping to prevent duplicate results."
    )

if single_copy_dao.get_single_copy(TASK):
    raise RuntimeError(
        "Existing single-copy database record detected."
    )

for folder in [twp.overlap_folder, trp.overlap_folder,
               trp.cluster_folder]:
    if os.listdir(folder):
        raise RuntimeError(
            "Existing output detected: " + folder
        )

# --------------------------------------------------
# VALIDATE EXISTING MCL RESULTS
# --------------------------------------------------

patterns = Counter()
species_set = set(species)
cluster_counts = Counter()
protein_counts = Counter()

total_clusters = 0
total_proteins = 0
single_copy_core = 0

with open(cluster_file) as handle:
    for line in handle:
        proteins = line.rstrip("\n").split("\t")

        if not line.strip():
            raise RuntimeError("Unexpected blank MCL line")

        members = Counter()

        for protein in proteins:
            genome, protein_id = protein.split("|", 1)

            if genome not in species_set:
                raise RuntimeError(
                    "Unknown genome: " + genome
                )

            members[genome] += 1
            protein_counts[genome] += 1

        overlap_bin = "".join(
            "1" if genome in members else "0"
            for genome in species
        )

        patterns[overlap_bin] += 1

        for genome in members:
            cluster_counts[genome] += 1

        total_clusters += 1
        total_proteins += len(proteins)

        if (
            len(members) == len(species)
            and all(v == 1 for v in members.values())
        ):
            single_copy_core += 1

assert total_clusters == EXPECTED_CLUSTERS
assert total_proteins == EXPECTED_PROTEINS
assert len(patterns) == EXPECTED_PATTERNS
assert patterns["1" * len(species)] == EXPECTED_CORE
assert single_copy_core == EXPECTED_SINGLE_COPY

log("Existing MCL results validated")
log("Genomes: " + str(len(species)))
log("Clusters: " + str(total_clusters))
log("Clustered proteins: " + str(total_proteins))
log("Observed patterns: " + str(len(patterns)))
log("Single-copy core: " + str(single_copy_core))

# --------------------------------------------------
# REPLACE EXPONENTIAL OVERLAP INITIALIZATION
# Only affects this recovery process.
# --------------------------------------------------

def sparse_init_bin_folder(
    task_id,
    overlap_work_folder,
    overlap_result_folder,
    species_name_list
):
    if task_id != TASK:
        raise RuntimeError("Unexpected task ID")

    if species_name_list != species:
        raise RuntimeError("Genome order mismatch")

    bin_sp_combine_name = {}
    bin_species_list_dict = {}

    for index, overlap_bin in enumerate(
        sorted(patterns), 1
    ):
        members = [
            genome
            for genome, bit in zip(
                species_name_list, overlap_bin
            )
            if bit == "1"
        ]

        overlap_name = "-vs-".join(members)

        bin_sp_combine_name[overlap_bin] = overlap_name
        bin_species_list_dict[overlap_bin] = members

        file_util.create_folder(
            os.path.join(
                overlap_work_folder, overlap_bin
            )
        )

        file_util.create_folder(
            os.path.join(
                overlap_result_folder, overlap_bin
            )
        )

        overlap_dao.add_overlap(
            task_id, overlap_bin, overlap_name
        )

        overlap_dao.update_overlap_field(
            task_id,
            overlap_bin,
            "cluster_file",
            os.path.join(
                overlap_result_folder,
                overlap_bin,
                "overlap_cluster.txt"
            )
        )

        if index % 100 == 0:
            log(
                "Initialized overlap patterns: "
                + str(index)
                + "/"
                + str(len(patterns))
            )

    return (
        bin_sp_combine_name,
        bin_species_list_dict
    )

overlap.init_bin_folder = sparse_init_bin_folder

# --------------------------------------------------
# CORRECT PROTEIN SEARCH LOOP PERFORMANCE
# Reset protein_name_list for each cluster.
# --------------------------------------------------

import inspect
import textwrap

source = textwrap.dedent(
    inspect.getsource(
        overlap_statistic.split_and_statistic_all_cluster_file
    )
)

old = "cluster_mun += 1"

assert source.count(old) == 1

source = source.replace(
    old,
    old + "\n                protein_name_list = []"
)

exec(
    compile(source, "<recovery_overlap_statistic>", "exec"),
    overlap_statistic.__dict__
)

# --------------------------------------------------
# CORRECT EXACT GENOME MATCHING
# --------------------------------------------------

source = textwrap.dedent(
    inspect.getsource(
        cluster_statistic.statistics_cluster
    )
)

old = "if sp_name in line :"

assert source.count(old) == 1

source = source.replace(
    old,
    'if sp_name in {p.split("|", 1)[0] for p in sp_pro_list}:'
)

exec(
    compile(source, "<recovery_cluster_statistic>", "exec"),
    cluster_statistic.__dict__
)

# --------------------------------------------------
# RESUME EXISTING TASK
# --------------------------------------------------

try:
    log("RESUMING EXISTING ORTHOVENN3 TASK")

    task_dao.update_task_status(
        TASK,
        "Orthologous overlap annotation and clusters GO enrichment"
    )

    start = time.time()

    overlap.statistic_and_annotation(TASK)

    log(
        "Overlap annotation completed in "
        + str(round((time.time() - start) / 60, 2))
        + " minutes"
    )

    records = overlap_dao.get_overlaps(TASK)

    assert len(records) == EXPECTED_PATTERNS

    observed_counts = {
        record.overlap_bin: int(record.cluster_count or 0)
        for record in records
    }

    assert observed_counts == dict(patterns)

    log("All overlap cluster counts validated")

    task_dao.update_task_status(
        TASK, "Cluster statistics"
    )

    cluster_statistic.statistics_cluster(TASK)

    sc = single_copy_dao.get_single_copy(TASK)

    assert sc is not None
    assert int(sc.cluster_count) == EXPECTED_SINGLE_COPY

    stats = task_statistic_dao.get_track_statistic(TASK)

    saved_cluster_counts = json.loads(
        stats.sp_cluster_count
    )

    saved_protein_counts = json.loads(
        stats.sp_protein_count
    )

    assert saved_cluster_counts == dict(cluster_counts)
    assert saved_protein_counts == dict(protein_counts)

    unassigned = json.loads(
        stats.sp_unassigned_count
    )

    assert sum(unassigned.values()) == 3996

    fasta_folder = sc.single_copy_fasta_folder

    fasta_files = [
        name for name in os.listdir(fasta_folder)
        if name.endswith(".fasta")
    ]

    assert len(fasta_files) == EXPECTED_SINGLE_COPY

    for name in fasta_files:
        path = os.path.join(fasta_folder, name)

        with open(path) as handle:
            headers = [
                line[1:].strip().split()[0]
                for line in handle
                if line.startswith(">")
            ]

        genomes = [
            header.split("|", 1)[0]
            for header in headers
        ]

        assert len(headers) == EXPECTED_GENOMES, path
        assert set(genomes) == species_set, path

    task_dao.update_task_status(
        TASK,
        "Recovery stage 1 completed"
    )

    log("=" * 60)
    log("RECOVERY STAGE 1 SUCCESSFUL")
    log("Total clusters: 14045")
    log("Core clusters: 6386")
    log("Single-copy core clusters: 5376")
    log("Unassigned proteins: 3996")
    log("Overlap patterns: 1794")
    log("Original MCL results preserved")
    log("Ready for remaining enabled analyses")
    log("=" * 60)

except Exception:
    traceback.print_exc()

    task_dao.update_task_status(
        TASK, "Recovery stage 1 failed"
    )

    raise

