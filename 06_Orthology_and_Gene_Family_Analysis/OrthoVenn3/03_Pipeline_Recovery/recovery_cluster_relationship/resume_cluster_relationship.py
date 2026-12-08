import sys
import os
import json
import time
from pathlib import Path
from collections import defaultdict, Counter
from datetime import datetime

sys.path.insert(0, "/home/orthovenn3/src")

from db.dao import (
    task_dao,
    task_work_path_dao,
    task_result_path_dao,
    task_statistic_dao
)

TASK = "50c893c4c1534328b9d5ae20c16bf832"

def log(message):
    print(
        f"[{datetime.now():%Y-%m-%d %H:%M:%S}] {message}",
        flush=True
    )

started = time.time()

log("CLUSTER RELATIONSHIP RECOVERY STARTED")

task = task_dao.get_task(TASK)
twp = task_work_path_dao.get_task_work_path(TASK)
trp = task_result_path_dao.get_task_result_path(TASK)
stat = task_statistic_dao.get_track_statistic(TASK)

assert task.cluster_relationship == 1

mcl_file = Path(twp.protein_clustering_file)
interaction_file = Path(twp.protein_interaction_file)
cluster_folder = Path(trp.cluster_folder)

assert mcl_file.is_file()
assert interaction_file.is_file()
assert cluster_folder.is_dir()

with open(stat.cluster_protein_count_file) as handle:
    protein_counts = json.load(handle)

membership = {}
cluster_sizes = {}

with mcl_file.open() as handle:
    for number, line in enumerate(handle, 1):
        proteins = line.strip().split("\t")

        if len(proteins) <= 1:
            continue

        cluster = f"cluster{number}"
        cluster_sizes[cluster] = len(proteins)

        for protein in proteins:
            assert protein not in membership
            membership[protein] = cluster

assert len(cluster_sizes) == 14045
assert len(membership) == 304536

for cluster, size in cluster_sizes.items():
    assert int(protein_counts[cluster]) == size
    assert (
        cluster_folder / cluster / "cluster_info.json"
    ).is_file()

log(f"Validated clusters: {len(cluster_sizes)}")
log(f"Validated memberships: {len(membership)}")

task_dao.update_task_status(
    TASK,
    "Calculating orthologous clusters relationship"
)

seen_pairs = set()
relationships = {}
counts = Counter()

log("Streaming original protein interactions")

with interaction_file.open() as handle:
    for line in handle:
        p1, p2, weight = line.rstrip("\n").split("\t")

        counts["total"] += 1

        c1 = membership.get(p1)
        c2 = membership.get(p2)

        if c1 is None or c2 is None:
            counts["unknown"] += 1

        elif c1 == c2:
            counts["within"] += 1

        else:
            counts["between"] += 1

            pair = tuple(sorted((p1, p2)))

            if pair not in seen_pairs:
                seen_pairs.add(pair)

                # Preserve first protein-pair orientation.
                # Preserve original repeated 0.1 addition.
                key = (c1, c2)

                relationships[key] = (
                    relationships.get(key, 0.0) + 0.1
                )

        if counts["total"] % 1000000 == 0:
            log(
                f"Interactions processed: "
                f"{counts['total']}/10406294"
            )

assert counts["total"] == 10406294
assert counts["within"] == 10321800
assert counts["between"] == 84494
assert counts["unknown"] == 0

log(f"Unique between-cluster protein pairs: {len(seen_pairs)}")
log(f"Directed cluster relationships: {len(relationships)}")

neighbors = defaultdict(set)
outgoing = defaultdict(dict)

for (c1, c2), weight in relationships.items():
    neighbors[c1].add(c2)
    neighbors[c2].add(c1)
    outgoing[c1][c2] = weight

def cluster_order(name):
    return int(name[len("cluster"):])

targets = sorted(neighbors, key=cluster_order)
total = len(targets)

log(f"Relationship networks required: {total}")

written = 0
edge_records = 0

for index, cluster in enumerate(targets, 1):

    node_set = neighbors[cluster] | {cluster}
    node_list = sorted(node_set, key=cluster_order)

    nodes = [
        {
            "data": {
                "id": node,
                "weight": int(protein_counts[node])
            }
        }
        for node in node_list
    ]

    edges = []

    # Preserve the original induced-subgraph algorithm:
    # include edges between neighboring clusters as well.
    for source in node_list:
        destinations = outgoing[source].keys() & node_set

        for target in sorted(
            destinations,
            key=cluster_order
        ):
            edges.append({
                "data": {
                    "id": source + "-" + target,
                    "source": source,
                    "target": target,
                    "weight": outgoing[source][target]
                }
            })

    path = cluster_folder / cluster / "cluster_info.json"

    with path.open() as handle:
        info = json.load(handle)

    assert "interactions" in info

    info["relationships"] = json.dumps(nodes + edges)

    temporary = path.with_name(
        "cluster_info.relationship.tmp"
    )

    with temporary.open("w") as handle:
        json.dump(info, handle)

    os.replace(temporary, path)

    written += 1
    edge_records += len(edges)

    if index % 100 == 0 or index == total:
        log(
            f"Relationship networks completed: "
            f"{index}/{total}"
        )

assert written == total

log("Validating saved relationship networks")

validated = 0

for cluster in cluster_sizes:
    path = cluster_folder / cluster / "cluster_info.json"

    with path.open() as handle:
        info = json.load(handle)

    assert "interactions" in info

    if cluster not in neighbors:
        assert "relationships" not in info
        continue

    elements = json.loads(info["relationships"])

    assert isinstance(elements, list)

    network = {
        "nodes": [
            item for item in elements
            if "source" not in item["data"]
        ],
        "edges": [
            item for item in elements
            if "source" in item["data"]
        ]
    }

    expected_nodes = neighbors[cluster] | {cluster}

    actual_nodes = {
        node["data"]["id"]
        for node in network["nodes"]
    }

    assert actual_nodes == expected_nodes

    expected_edges = {
        (source, target): weight
        for source in expected_nodes
        for target, weight in outgoing[source].items()
        if target in expected_nodes
    }

    actual_edges = {
        (edge["data"]["source"], edge["data"]["target"]):
        edge["data"]["weight"]
        for edge in network["edges"]
    }

    assert actual_edges == expected_edges
    assert len(network["edges"]) == len(expected_edges)

    validated += 1

assert validated == total

summary = {
    "total_clusters": len(cluster_sizes),
    "protein_memberships": len(membership),
    "interaction_records": counts["total"],
    "between_cluster_records": counts["between"],
    "unique_between_cluster_pairs": len(seen_pairs),
    "directed_cluster_relationships": len(relationships),
    "relationship_networks": written,
    "validated_networks": validated,
    "clusters_without_relationships": (
        len(cluster_sizes) - total
    ),
    "network_edge_records": edge_records,
    "runtime_minutes": round(
        (time.time() - started) / 60, 2
    )
}

summary_path = (
    cluster_folder.parent /
    "cluster_relationship_recovery_summary.json"
)

temporary = summary_path.with_suffix(".json.tmp")
temporary.write_text(json.dumps(summary, indent=2))
os.replace(temporary, summary_path)

log("=" * 60)
log("CLUSTER RELATIONSHIP RECOVERY SUCCESSFUL")

for key, value in summary.items():
    log(f"{key}: {value}")

log("Original MCL and protein interactions preserved")
log("=" * 60)
