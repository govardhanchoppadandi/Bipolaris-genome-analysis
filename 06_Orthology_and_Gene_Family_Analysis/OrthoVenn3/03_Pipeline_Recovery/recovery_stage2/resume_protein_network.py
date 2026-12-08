#!/usr/bin/env python3

import os
import sys
import json
import time
import sqlite3
import tempfile
from pathlib import Path
from datetime import datetime

sys.path.insert(0, "/home/orthovenn3/src")
os.chdir("/home/orthovenn3/src")

from db.dao import (
    task_dao,
    task_work_path_dao,
    task_result_path_dao,
    overlap_dao
)

TASK = "50c893c4c1534328b9d5ae20c16bf832"

def log(message):
    print(
        datetime.now().strftime("[%Y-%m-%d %H:%M:%S]"),
        message,
        flush=True
    )

def read_json(path):
    with open(path) as f:
        return json.load(f)

def atomic_json(path, data):
    path = Path(path)

    fd, temp = tempfile.mkstemp(
        prefix=".network_",
        dir=str(path.parent)
    )

    try:
        with os.fdopen(fd, "w") as f:
            json.dump(data, f)

        os.replace(temp, path)

    finally:
        if os.path.exists(temp):
            os.unlink(temp)

def main():

    started = time.time()

    task = task_dao.get_task(TASK)
    twp = task_work_path_dao.get_task_work_path(TASK)
    trp = task_result_path_dao.get_task_result_path(TASK)

    assert task.protein_reaction == 1

    clustering = Path(twp.protein_clustering_file)
    interactions = Path(twp.protein_interaction_file)
    cluster_folder = Path(trp.cluster_folder)

    assert clustering.is_file()
    assert interactions.is_file()
    assert cluster_folder.is_dir()

    clusters = {}
    membership = {}

    with clustering.open() as f:
        for number, line in enumerate(f, 1):

            proteins = line.rstrip("\n").split("\t")

            if len(proteins) <= 1:
                continue

            clusters[number] = proteins

            for protein in proteins:
                if protein in membership:
                    raise RuntimeError(
                        "Duplicate membership: " + protein
                    )

                membership[protein] = number

    assert len(clusters) == 14045
    assert len(membership) == 304536

    log("Original MCL results validated")
    log(f"Clusters: {len(clusters)}")
    log(f"Clustered proteins: {len(membership)}")

    overlap_metadata = {}

    for overlap in overlap_dao.get_overlaps(TASK):

        if not overlap.cluster_list_file:
            continue

        for cluster in read_json(overlap.cluster_list_file):

            name = cluster["cluster_name"]

            if name in overlap_metadata:
                raise RuntimeError(
                    "Duplicate overlap assignment: " + name
                )

            overlap_metadata[name] = (
                overlap.overlap_name,
                overlap.overlap_bin
            )

    for number in clusters:

        name = f"cluster{number}"

        assert name in overlap_metadata

        assert (
            cluster_folder / name / "cluster_info.json"
        ).is_file()

    log("Existing cluster annotations validated")

    # SQLite database stored on the mounted work drive.
    db_path = clustering.parent / "recovery_network.sqlite"

    if db_path.exists():
        raise RuntimeError(
            f"Database already exists: {db_path}. "
            "Inspect previous recovery before restarting."
        )

    conn = sqlite3.connect(str(db_path))

    conn.execute("PRAGMA journal_mode=DELETE")
    conn.execute("PRAGMA synchronous=NORMAL")
    conn.execute("PRAGMA temp_store=FILE")
    conn.execute("PRAGMA cache_size=-65536")

    conn.execute("""
        CREATE TABLE edges (
            cluster_id INTEGER NOT NULL,
            low_id TEXT NOT NULL,
            high_id TEXT NOT NULL,
            source_id TEXT NOT NULL,
            target_id TEXT NOT NULL,
            weight REAL NOT NULL,
            PRIMARY KEY (cluster_id, low_id, high_id)
        ) WITHOUT ROWID
    """)

    log("Building disk-backed interaction database")

    total = 0
    within = 0
    between = 0
    unknown = 0
    batch = []

    sql = """
        INSERT OR IGNORE INTO edges
        VALUES (?, ?, ?, ?, ?, ?)
    """

    with interactions.open() as f:

        for line in f:

            total += 1

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 3:
                raise RuntimeError(
                    f"Invalid interaction at line {total}"
                )

            a, b, weight = fields

            ca = membership.get(a)
            cb = membership.get(b)

            if ca is None or cb is None:
                unknown += 1
                continue

            if ca != cb:
                between += 1
                continue

            within += 1

            low, high = sorted((a, b))

            batch.append((
                ca, low, high, a, b, float(weight)
            ))

            if len(batch) >= 25000:

                conn.executemany(sql, batch)
                conn.commit()
                batch.clear()

            if total % 1000000 == 0:

                log(f"Interaction records scanned: {total:,}")

    if batch:
        conn.executemany(sql, batch)
        conn.commit()

    unique = conn.execute(
        "SELECT COUNT(*) FROM edges"
    ).fetchone()[0]

    log(f"Total records: {total:,}")
    log(f"Within-cluster records: {within:,}")
    log(f"Between-cluster records: {between:,}")
    log(f"Unknown protein records: {unknown:,}")
    log(f"Unique retained edges: {unique:,}")

    assert total == 10406294
    assert within == 10321800
    assert between == 84494
    assert unknown == 0

    log("Interaction input counts validated")
    log("Generating individual cluster networks")

    completed = 0
    written_edges = 0
    ambiguous_clusters = 0

    for number, proteins in clusters.items():

        name = f"cluster{number}"

        positions = {
            protein: index
            for index, protein in enumerate(proteins)
        }

        elements = []
        raw_ids = []

        for protein in proteins:

            parts = protein.split("|")

            species = parts[0]
            raw_id = parts[1]

            raw_ids.append(raw_id)

            elements.append({
                "data": {
                    "id": raw_id,
                    "species": species
                }
            })

        if len(raw_ids) != len(set(raw_ids)):
            ambiguous_clusters += 1

        edges = conn.execute("""
            SELECT source_id, target_id, weight
            FROM edges
            WHERE cluster_id = ?
        """, (number,)).fetchall()

        # Match the original nested-loop edge order.
        edges.sort(
            key=lambda edge: (
                positions[edge[0]],
                positions[edge[1]]
            )
        )

        for a, b, weight in edges:

            source = a.split("|")[1]
            target = b.split("|")[1]

            elements.append({
                "data": {
                    "id": source + "-" + target,
                    "source": source,
                    "target": target,
                    "weight": weight
                }
            })

        path = (
            cluster_folder / name / "cluster_info.json"
        )

        info = read_json(path)

        overlap_name, overlap_bin = overlap_metadata[name]

        info["interactions"] = json.dumps(elements)
        info["overlap_name"] = overlap_name
        info["overlap_bin"] = overlap_bin

        atomic_json(path, info)

        written_edges += len(edges)
        completed += 1

        if completed % 250 == 0:

            log(
                f"Cluster networks: "
                f"{completed}/{len(clusters)}"
            )

    assert completed == 14045
    assert written_edges == unique

    conn.close()

    log("=" * 60)
    log("PROTEIN NETWORK RECOVERY SUCCESSFUL")
    log(f"Cluster networks generated: {completed}")
    log(f"Edges written: {written_edges}")
    log(f"Clusters with ambiguous raw IDs: {ambiguous_clusters}")
    log(f"Runtime: {(time.time()-started)/60:.2f} minutes")
    log("Original MCL results preserved")
    log("=" * 60)

if __name__ == "__main__":
    main()
