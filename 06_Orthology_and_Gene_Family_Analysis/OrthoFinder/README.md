# OrthoFinder comparative genomics and phylogenomics of Bipolaris

This module is independent of the OrthoVenn3 analysis in the parent repository.
It preserves saved analysis code, documented original commands, model-selection
evidence, validated outputs, and comparative tables for 29 input proteomes.
Figures are intentionally deferred for later R plotting.

## Contents
- `historical_snapshot/`: byte-for-byte previous source and methods snapshot,
  including historical 950/1000 bootstrap status. That earlier status is superseded
  by the current 1000/1000 evidence. See its `docs/METHODS_QC_MODEL_SELECTION.md`
  and `validation/verify_bipolaris_model_selection.py`.
- `current_source_snapshot/`: current saved scripts, preserving project-relative paths.
- `results/orthofinder_original/`: original OrthoFinder tables; not the reconciled audited totals.
- `results/comparative_genomics/`: audited pan-proteome, distribution, copy number,
  overlap and accumulation tables where present, for subsequent R plotting.
- `results/phylogenomics/`: MOOSE model selection and ML search logs, final
  trees, 1000 conventional bootstrap trees, Booster and gCF cross-validation.
- `audit_and_run_records/`: selected existing QC reports, logs and checkpoints.
- `docs/FINAL_RESULTS_AND_LIMITATIONS.md`: current results, methods and caveats.
- `docs/Source_Inventory.tsv`, `docs/Skipped_Files_Review.tsv`: provenance and exclusions.
- `SHA256SUMS`: package integrity manifest.

## Current scientific status
See the final results document. Maximum likelihood used 28 nonredundant taxa
from 29 labeled proteomes. Branch supports are not all strong; formal bootstrap
convergence was not reached. Biological rooting was not established.

## Reproducibility
The original code is unchanged and may use local WSL paths/checkpoints.
Do not run historical scripts as a single pipeline without inspecting them.
Full input proteomes, sequence alignments, binary alignment files, bootstrap
replicate alignments and complete per-locus/HOG/orthologue datasets are not
included. Original input/model hashes are in `docs/Verified_Input_Model_SHA256.tsv`.
The historical methods and command notes distinguish saved source from
reconstructed invocations; terminal commands never saved may be missing.
Add exact accession information, permitted dataset links, citations and license
before public release. No GitHub login credentials should be uploaded.

Verify before editing: `sha256sum -c SHA256SUMS`.

Snapshot UTC: 20261218_142244Z. The generator copied existing results only. No biological
analysis, plotting, Git commit, or push was performed.
