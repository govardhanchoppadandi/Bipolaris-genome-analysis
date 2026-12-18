# Bipolaris 29 comparative genomics and phylogenomics

Code archive collected from the original WSL project at 20261217_141107Z (UTC).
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
- Original source files collected: 28
- Expected script names not collected: 0
- Files skipped/requiring review: 0
- Conventional bootstrap tree terminators in 50-tree batches with PASS markers: 950/1000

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
