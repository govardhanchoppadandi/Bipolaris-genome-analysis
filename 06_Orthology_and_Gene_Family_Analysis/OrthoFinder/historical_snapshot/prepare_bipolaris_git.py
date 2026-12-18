#!/usr/bin/env python3
"""Collect a read-only snapshot of the Bipolaris analysis code on the user's WSL machine."""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import tempfile
import zipfile

DEFAULT_BASE = Path("/mnt/d/Bipolaris_genomes/ORTHOFINDER")
KEYS = ("OrthoFinder_29genomes_chunked_2026", "Bipolaris29_PHYLOGENOMICS",
        "Bipolaris29_COMPARATIVE_GENOMICS")
SOURCE_EXT = {".sh", ".bash", ".py", ".r", ".rmd", ".qmd", ".pl", ".awk",
              ".smk", ".nf", ".jl", ".ps1", ".bat", ".cmd"}
EXTRA_NAMES = {"Snakefile", "Makefile", "Dockerfile", "environment.yml",
               "environment.yaml", "requirements.txt", "pyproject.toml",
               "nextflow.config"}
EXCLUDED = {".git", ".svn", "__pycache__", ".venv", "venv", "node_modules",
            "InputProteomes", "WorkingDirectory", "OrthoFinder_Fresh_Run",
            "Orthogroup_Sequences", "Single_Copy_Orthologue_Sequences",
            "MultipleSequenceAlignments", "Orthologues", "Gene_Trees",
            "Resolved_Gene_Trees", "Phylogenetic_Hierarchical_Orthogroups",
            "Orthogroups", "Phylogenetically_Misplaced_Genes", "Putative_Xenologs",
            ".ipynb_checkpoints", ".cache", "conda-meta", "site-packages"}
EXPECTED = (
    "audit_single_copy_msas.py", "verify_single_copy_membership.py",
    "recover_verified_single_copy.py", "validate_recover_msas.py",
    "generate_pending_famsa_msas.py", "trim_validated_msas.py",
    "recover_failed_trimmed_msas.py", "final_validate_trimmed_msas.py",
    "concatenate_validated_msas.py", "validate_raxml_inputs.py",
    "run_raxml_ml_first.sh", "validate_first_ml_tree.py",
    "run_additional_ml_searches.sh", "compare_ml_searches.py",
    "prepare_model_comparison.py", "run_model_comparison.sh",
    "run_adaptive_ml_wag.sh", "validate_adaptive_ml_tree.py",
    "run_additional_adaptive_ml.sh", "run_final_phylogenomics.sh",
    "run_fast_phylogenomics.sh", "run_all_pending.sh", "compare_fast_support.py",
)
SECRET_PATTERNS = [
    re.compile(r"gh[pousr]_[A-Za-z0-9]{20,}"),
    re.compile(r"github_pat_[A-Za-z0-9_]{20,}"),
    re.compile(r"-----BEGIN (?:[A-Z]+ )?PRIVATE KEY-----"),
    re.compile(r"(?i)https?://[^/\s:@]+:[^/\s@]+@"),
    re.compile(r"(?i)\b(?:api[_-]?key|access[_-]?token|password|secret)\s*=\s*['\"][^'\"\n]{8,}"),
]
MAX_BYTES = 8 * 1024 * 1024

def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()

def write_tsv(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)

def source_files(root):
    """Yield candidate source files only; do not follow links or read datasets."""
    for dirname, dirs, names in os.walk(root, followlinks=False):
        dirs[:] = sorted(d for d in dirs if d not in EXCLUDED
                         and not d.startswith(".")
                         and not Path(dirname, d).is_symlink())
        for name in sorted(names):
            p = Path(dirname, name)
            if name.startswith(".") or p.is_symlink():
                continue
            if p.suffix.lower() in SOURCE_EXT or name in EXTRA_NAMES or (
                p.parent.name in {"00_scripts", "scripts", "Scripts"} and
                (name.endswith((".yml", ".yaml", ".toml", ".json", ".cfg", ".ini"))
                 or name.endswith("_explicit.txt"))
            ):
                yield p
            elif p.parent.name in {"00_scripts", "scripts", "Scripts"} and not p.suffix:
                # Extensionless executables: only include source with a shebang.
                try:
                    if p.is_file():
                        with p.open("rb") as f:
                            if f.read(2) == b"#!":
                                yield p
                except OSError:
                    pass

def status(base, stamp):
    work, out = (base / KEYS[1], base / KEYS[2])
    check = work / "10_checkpoints"
    downstream = out / "11_checkpoints"
    rows = []
    for name in ("CHUNK17C_COMPLETE.txt", "CHUNK17D6_COMPLETE.txt",
                 "CHUNK17D7_MOOSE_COMPLETE.txt", "CHUNK17F_COMPLETE.txt",
                 "CHUNK17G_COMPLETE.txt"):
        p = check / name
        rows.append((name, "MARKER_PRESENT" if p.is_file() else "NOT_FOUND", str(p.relative_to(base))))
    for name, p in (("FAST_PIPELINE_COMPLETE",
                     work / "06_raxml/11_FAST_PHYLOGENOMICS/08_checkpoints/FAST_PIPELINE_COMPLETE.txt"),
                    ("MASTER_COMPLETE", downstream / "MASTER_COMPLETE.txt")):
        rows.append((name, "MARKER_PRESENT" if p.is_file() else "NOT_FOUND", str(p.relative_to(base))))
    boot = out / "08_phylogenomics/01_bootstrap_batches"
    total = 0
    for i in range(1, 21):
        name = f"Bootstrap_{i:03d}"
        tree = boot / (name + ".raxml.bootstraps")
        marker = downstream / (name + "_PASS.txt")
        if tree.is_file():
            count = tree.read_text(encoding="utf-8", errors="replace").count(";")
            state = f"{count}_tree_terminators"
            if marker.is_file():
                state += "_PASS_marker_present"
            if count == 50 and marker.is_file():
                total += count
        elif (boot / (name + ".raxml.bootstraps.TMP")).is_file():
            state = "PARTIAL_TEMP_FILE_PRESENT_NOT_COUNTED"
        else:
            state = "NOT_FOUND"
        rows.append((name, state, str(tree.relative_to(base))))
    return rows, total

def env_inventory(repo):
    envdir = repo / "environments"
    envdir.mkdir()
    home = Path.home()
    rows = []
    envs = [
        home / "conda/envs/bipolaris_of313",
        home / "conda/envs/bipolaris_trimal",
        home / "conda/envs/bipolaris_downstream",
        home / "conda/envs/bipolaris_phylo",
        home / "conda/envs/bipolaris_phylo_313",
        home / "miniconda3",
    ]
    for env in envs:
        meta = env / "conda-meta"
        label = env.name if env.name != "miniconda3" else "miniconda3_base"
        if not meta.is_dir():
            rows.append((label, "NOT_FOUND", 0))
            continue
        pkgs = []
        for p in sorted(meta.glob("*.json")):
            try:
                d = json.loads(p.read_text(encoding="utf-8"))
                pkgs.append(tuple(str(d.get(k, "")) for k in ("name", "version", "build", "subdir")))
            except (ValueError, OSError):
                continue
        write_tsv(envdir / (label + "_packages.tsv"), ["package", "version", "build", "subdir"], sorted(pkgs))
        rows.append((label, "PACKAGE_INVENTORY", len(pkgs)))
    write_tsv(envdir / "environment_inventory.tsv", ["environment", "status", "packages"], rows)

OBSERVED = """# Recorded analysis commands (reconstructed command notes)

These commands were reported in the analysis logs/chat. This is documentation,
not a claim that the original launch scripts were recovered. The original
saved scripts are under `original_scripts/`. Do not execute this entire page
or rerun completed stages. The commands below use variables in place of
machine-specific paths; change output prefixes for new analyses.

## Locations on the original WSL machine

```bash
BASE=/mnt/d/Bipolaris_genomes/ORTHOFINDER
PROJECT="$BASE/OrthoFinder_29genomes_chunked_2026"
WORK="$BASE/Bipolaris29_PHYLOGENOMICS"
OUT="$BASE/Bipolaris29_COMPARATIVE_GENOMICS"
RAX="$WORK/06_raxml"
MSA="$RAX/07_Model_Comparison/00_input/Bipolaris28_Model_Test.fa"
TREE="$RAX/07_Model_Comparison/00_input/Bipolaris28_Model_Test.nwk"
source "$HOME/conda/etc/profile.d/conda.sh"
conda activate bipolaris_of313
```

## Original OrthoFinder command (recorded invocation)

```bash
orthofinder -f "$PROJECT/InputProteomes" \\
  -o "$PROJECT/OrthoFinder_Fresh_Run" \\
  -t 4 -a 1 -M msa -S diamond -A famsa -T fasttree -I 1.2
```

If reproducing this analysis, use a new output directory rather than the
existing completed OrthoFinder result. Input proteomes are not included.

## MOOSE model testing (RAxML-NG 2.0.3)

```bash
raxml-ng --moose --msa "$MSA" --data-type AA --tree "$TREE" \\
  --moose-options 'criterion=BIC/substitution-models=LG,WAG,JTT/rhas=E,I,G,I+G,R,I+R/freerate-categories=2-4' \\
  --threads 4 --workers 1 --seed 12345 \\
  --prefix "$RAX/07_Model_Comparison/04_MOOSE_2026/Bipolaris_MOOSE"
```

Reported selected model: WAG+FC+I+R3 (heuristic model selection, 15 evaluated
from an initial 60 candidates); BIC 20358324.054072.

## Selected-model search (first adaptive run)

```bash
raxml-ng --search --msa "$MSA" --model WAG+FC+I+R3 --tree "$TREE" \\
  --opt-topology adaptive --opt-model on --opt-branches on --lh-epsilon 0.1 \\
  --threads 4 --workers 1 --seed 12345 \\
  --prefix "$RAX/09_Adaptive_ML_WAG/Bipolaris28_Adaptive_ML_Run01"
```

Use the archived scripts for the other searches, likelihood ranking and
validation. The reported best selected-model tree was Run04
(LogLikelihood -10178480.327950).

## Conventional bootstrap (example: actual batch 020)

```bash
raxml-ng --bootstrap --msa "$MSA" --model WAG+FC+I+R3 \\
  --bs-trees 50 --bs-metric fbp --bs-write-msa off \\
  --threads 4 --workers 1 --seed 820180 \\
  --prefix "$OUT/08_phylogenomics/01_bootstrap_batches/Bootstrap_020"
```

This is one of 20 batches in the original master pipeline; keep the other
batches' original seeds and checkpoints. Do not restart an active job.
The SH-aLRT run with 1000 local-test replicates and conventional Felsenstein
bootstrap with 1000 replicate trees are not interchangeable.

## Support from the recovered 163-tree snapshot (historical interim run)

```bash
FAST="$OUT/08_phylogenomics/09_ACCELERATED_SUPPORT"
REF="$RAX/10_FINAL_PHYLOGENOMICS/02_reference_tree/Best_ML.nwk"
BS="$FAST/01_recovered/Recovered_163_Bootstraps.nwk"
raxml-ng --bsconverge --bs-trees "$BS" --bs-cutoff 0.03 --seed 900001 \\
  --threads 4 --prefix "$FAST/02_convergence/Recovered163"
raxml-ng --support --tree "$REF" --bs-trees "$BS" --bs-metric fbp \\
  --threads 4 --prefix "$FAST/03_support/Bipolaris_FBP163"
raxml-ng --support --tree "$REF" --bs-trees "$BS" --bs-metric tbe \\
  --threads 4 --prefix "$FAST/03_support/Bipolaris_TBE163"
```

The 163-tree convergence test did not converge. It is only an interim
analysis, not evidence for completed or converged 1000-replicate bootstrapping.
"""

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--base", type=Path, default=DEFAULT_BASE)
    ap.add_argument("--output-parent", type=Path, default=None)
    args = ap.parse_args()
    base = args.base.resolve()
    if not base.is_dir():
        ap.error(f"Analysis root not found: {base}. Run this on your WSL machine.")
    for key in KEYS:
        if not (base / key).is_dir():
            ap.error(f"Expected analysis folder missing: {base / key}")

    parent = (args.output_parent or base).resolve()
    for key in KEYS:
        if parent.is_relative_to(base / key):
            ap.error("Keep the archive outside the source analysis directories.")
    parent.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%SZ")
    repo = Path(tempfile.mkdtemp(prefix=f"Bipolaris29_GitHub_{stamp}_", dir=parent))
    print(f"Snapshot folder: {repo}", flush=True)
    original = repo / "original_scripts"
    original.mkdir()
    docs = repo / "docs"
    docs.mkdir()
    records, skipped = [], []
    seen = set()
    candidates = []
    for key in KEYS:
        candidates.extend(source_files(base / key))
    for dirname in ("00_scripts", "scripts", "Scripts"):
        if (base / dirname).is_dir() and not (base / dirname).is_symlink():
            candidates.extend(source_files(base / dirname))
    candidates.extend(p for p in base.iterdir()
                      if p.is_file() and not p.is_symlink()
                      and p.suffix.lower() in SOURCE_EXT)
    for p in sorted(set(candidates)):
        rel = p.relative_to(base)
        try:
            if p.stat().st_size > MAX_BYTES:
                skipped.append((str(rel), "OVERSIZE_SOURCE_REVIEW_MANUALLY"))
                continue
            data = p.read_bytes()
            if not data:
                skipped.append((str(rel), "EMPTY"))
                continue
            if b"\x00" in data:
                skipped.append((str(rel), "BINARY_CONTENT"))
                continue
            s = data.decode("utf-8", errors="replace")
            if any(pt.search(s) for pt in SECRET_PATTERNS):
                skipped.append((str(rel), "POSSIBLE_CREDENTIAL_MANUAL_REVIEW"))
                continue
            dest = original / rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(data)
            if p.suffix.lower() in {".sh", ".bash"}:
                dest.chmod(0o755)
            dig = sha(data)
            if sha(dest.read_bytes()) != dig:
                raise RuntimeError(f"Destination checksum mismatch: {rel}")
            if sha(p.read_bytes()) != dig:
                dest.unlink()
                skipped.append((str(rel), "SOURCE_CHANGED_DURING_COLLECTION_RETRY_LATER"))
                continue
            records.append((str(rel), str(dest.relative_to(repo)), len(data), dig,
                            "YES" if "/mnt/" in s or "/home/" in s else "NO"))
            seen.add(p.name)
        except OSError as e:
            skipped.append((str(rel), f"READ_OR_WRITE_ERROR: {e.__class__.__name__}"))
    write_tsv(docs / "source_inventory.tsv",
              ["original_relative_path", "archive_relative_path", "bytes", "sha256", "absolute_WSL_path_detected"], records)
    write_tsv(docs / "skipped_source_files.tsv", ["path", "reason"], skipped)
    write_tsv(docs / "expected_scripts.tsv", ["script", "collection_status"],
              [(n, "COLLECTED" if n in seen else "NOT_COLLECTED_REVIEW") for n in EXPECTED])
    status_rows, count = status(base, stamp)
    write_tsv(docs / "analysis_status.tsv", ["stage", "observed_status", "original_relative_path"], status_rows)
    env_inventory(repo)
    (docs / "recorded_commands.md").write_text(OBSERVED, encoding="utf-8")
    (repo / ".gitignore").write_text("""# Do not commit datasets, outputs, credentials, or caches
__pycache__/
*.py[cod]
.ipynb_checkpoints/
.env
.env.*
*.pem
*.key
*.faa
*.fasta
*.fa
*.fna
*.phy
*.phylip
*.rba
*.ckp
*.TMP
*.bootstraps
*.bootstrapMSA.*
*.log
Results_*/
WorkingDirectory/
InputProteomes/
""", encoding="utf-8")
    (repo / ".gitattributes").write_text(
        "# Preserve original script bytes and line endings for checksum verification.\n* -text\n",
        encoding="utf-8")
    (repo / "README.md").write_text(f"""# Bipolaris 29 comparative genomics and phylogenomics

Code archive collected from the original WSL project at {stamp} (UTC).
This is a source-code snapshot, not a rerun or a biological dataset.

## Contents
- `original_scripts/`: original saved analysis scripts, preserving project-relative paths and bytes.
- `docs/source_inventory.tsv`: source paths and SHA-256 checksums.
- `docs/expected_scripts.tsv`: inventory of known scripts, including any missing ones.
- `docs/skipped_source_files.tsv`: files needing manual review.
- `docs/recorded_commands.md`: historical commands reconstructed from recorded invocations; not original script files.
- `docs/analysis_status.tsv`: locally observed checkpoint presence and bootstrap counts; not independent scientific validation.
- `environments/`: installed Conda package versions/builds from available relevant environments at collection time.
- `SHA256SUMS`: integrity manifest for this snapshot.

## Analysis scope
The project includes OrthoFinder orthogroup/orthologue inference for 29 input
proteomes, single-copy orthologue membership auditing, alignment recovery and
FAMSA, trimAl, supermatrix construction, maximum-likelihood phylogenomics
(RAxML-NG), MOOSE model assessment, bootstrap and additional branch-support
analyses, and comparative-genomics scripts where available.

The reported final concatenated dataset used 4,997 orthogroups. The
nonredundant model-testing alignment contained 28 taxa and 2,449,500 effective
amino-acid sites. Bipsor_ND90Pr and Bipsor_ND90Pr.ref had identical sequences
in the supermatrix; one representative was retained for phylogenetic inference.
The comparative-genomics input comprised 29 labeled proteomes.
The selected model was WAG+FC+I+R3.

## Snapshot status
- Original source files collected: {len(records)}
- Expected script names not collected: {sum(n not in seen for n in EXPECTED)}
- Files skipped/requiring review: {len(skipped)}
- Conventional bootstrap tree terminators in 50-tree batches with PASS markers: {count}/1000

These counts describe files observed during collection. A completion marker
alone does not establish convergence, scientific validity, or publication readiness.
Review the actual final logs and convergence outputs before reporting results.

## Reproducibility and review
The archived scripts may contain absolute paths or assumptions about existing
checkpoints and software installations. Their bytes are deliberately not
changed. The package inventories describe the current machine, not a fully
solved environment lock or guaranteed installation recipe. Data accessions,
input checksums, software citations and licensing information should be added
before public release. Do not commit raw proteomes, alignments, replicate
MSAs, private logs, or credentials. Review all scripts and configuration files
for sensitive information; automatic screening is incomplete. Any code pasted
into the terminal but never saved as a project script may be absent. The
recorded commands are partial recovery documentation, not a full replacement
for missing source scripts.

Verify integrity before editing:
```bash
sha256sum -c SHA256SUMS
```

The archive is not automatically committed or pushed. Review it, then
initialize a Git repository and choose a suitable repository visibility.
""", encoding="utf-8")
    # Include the collector itself as part of the reproducible archive.
    (repo / "prepare_bipolaris_git.py").write_bytes(Path(__file__).read_bytes())

    files = sorted(p for p in repo.rglob("*") if p.is_file())
    (repo / "SHA256SUMS").write_text(
        "".join(f"{sha(p.read_bytes())}  {p.relative_to(repo).as_posix()}\n" for p in files), encoding="utf-8")
    for line in (repo / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        if sha((repo / name).read_bytes()) != digest:
            raise RuntimeError(f"Checksum failed: {name}")
    zip_path = repo.with_suffix(".zip")
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(repo.rglob("*")):
            if p.is_file():
                z.write(p, arcname=f"{repo.name}/{p.relative_to(repo).as_posix()}")
    with zipfile.ZipFile(zip_path) as z:
        if z.testzip() is not None:
            raise RuntimeError("ZIP integrity check failed")
        for p in repo.rglob("*"):
            if p.is_file() and sha(z.read(f"{repo.name}/{p.relative_to(repo).as_posix()}")) != sha(p.read_bytes()):
                raise RuntimeError(f"ZIP SHA256 mismatch: {p.name}")
    print(f"Collected source files: {len(records)}")
    print(f"Expected scripts missing: {sum(n not in seen for n in EXPECTED)}")
    print(f"Skipped candidate files: {len(skipped)}")
    print(f"Observed completed bootstrap count: {count}/1000")
    print("Snapshot SHA256 and ZIP validation: PASS")
    print(f"Repository folder: {repo}")
    print(f"ZIP archive: {zip_path}")
    print("REVIEW BEFORE UPLOAD. Original analysis files were not changed.")
    print("No analysis launched, no existing process interrupted, no git push performed.")

if __name__ == "__main__":
    main()
