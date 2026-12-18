import os
import csv
import math
import shutil
import hashlib
import subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from Bio import Phylo, SeqIO

WORK = Path(os.environ["WORK"])
OUT = Path(os.environ["OUT"])
PHY = Path(os.environ["PHY"])

taxa = {
    r.id for r in SeqIO.parse(
        os.environ["MSA"], "fasta"
    )
}

assert len(taxa) == 28

fasttree = (
    shutil.which("fasttree")
    or shutil.which("FastTree")
)

assert fasttree, "FastTree executable not found"

source = WORK / "03_trimmed_alignments"
dest = PHY / "05_gene_trees"

for sub in ["alignments", "trees", "logs"]:
    (dest / sub).mkdir(exist_ok=True)

manifest = WORK / "08_statistics/Final_Trimmed_MSA_Manifest.tsv"

with manifest.open() as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

assert len(rows) == 4997

def validate(path):

    tree = Phylo.read(path, "newick")

    names = [t.name for t in tree.get_terminals()]

    assert len(names) == len(set(names)) == 28
    assert set(names) == taxa

    for c in tree.find_clades():
        if c.branch_length is not None:
            assert math.isfinite(c.branch_length)
            assert c.branch_length >= 0

def run(row):

    og = row["Orthogroup"]

    candidates = list(source.glob(f"{og}.*"))

    matches = [
        p for p in candidates
        if p.is_file()
        and hashlib.sha256(
            p.read_bytes()
        ).hexdigest() == row["Output_SHA256"]
    ]

    assert len(matches) == 1, (
        og, "Cannot locate validated trimmed alignment"
    )

    records = list(
        SeqIO.parse(matches[0], "fasta")
    )

    assert len(records) == 29

    records = [r for r in records if r.id in taxa]

    assert len(records) == 28
    assert {r.id for r in records} == taxa

    aa = set("ACDEFGHIKLMNPQRSTVWY")

    # Exclude loci with no observed standard residues
    # for a taxon or no variable standard-AA sites.

    seqs = [str(r.seq).upper() for r in records]

    if any(not (set(s) & aa) for s in seqs):
        return [og, "NO_OBSERVED_RESIDUES", ""]

    if not any(
        len(set(col) & aa) > 1
        for col in zip(*seqs)
    ):
        return [og, "NO_VARIABLE_SITES", ""]

    aln = dest / "alignments" / f"{og}.fa"
    tree = dest / "trees" / f"{og}.nwk"
    log = dest / "logs" / f"{og}.log"

    marker = dest / "trees" / f"{og}.sha256"

    if marker.exists():

        validate(tree)

        assert marker.read_text().strip() == (
            hashlib.sha256(tree.read_bytes()).hexdigest()
        )

        return [og, "PASS", str(tree)]

    for record in records:
        record.description = record.id

    SeqIO.write(records, aln, "fasta")

    tmp = tree.with_suffix(".tmp")

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"

    with tmp.open("w") as stdout, log.open("w") as stderr:

        subprocess.run(
            [fasttree, "-wag", "-gamma", str(aln)],
            stdout=stdout,
            stderr=stderr,
            env=env,
            check=True
        )

    validate(tmp)
    tmp.replace(tree)

    marker.write_text(
        hashlib.sha256(tree.read_bytes()).hexdigest()
    )

    return [og, "PASS", str(tree)]

results = []

with ThreadPoolExecutor(max_workers=4) as pool:

    for i, result in enumerate(pool.map(run, rows), 1):

        results.append(result)

        if i % 100 == 0:
            print(
                f"Gene trees processed: {i}/4997",
                flush=True
            )

with (dest / "Gene_Tree_Manifest.tsv").open("w") as f:

    w = csv.writer(f, delimiter="\t")
    w.writerow(["Orthogroup", "Status", "Tree"])
    w.writerows(results)

valid = [r for r in results if r[1] == "PASS"]

assert valid

combined = dest / "Validated_Gene_Trees.nwk"

with combined.open("w") as f:

    for og, status, path in valid:
        f.write(Path(path).read_text().strip() + "\n")

print("Valid independent gene trees:", len(valid))
print("Excluded loci:", len(results) - len(valid))
