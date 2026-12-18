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


## Alignment quality control

The phylogenomic analysis retained 4,997 validated single-copy
orthogroups. Existing alignments were recovered where membership and
sequence validation passed, while missing alignments were generated
using FAMSA. Alignments were trimmed using trimAl and independently
validated before concatenation.

| Parameter | Value |
|---|---:|
| Comparative proteomes | 29 |
| Independently inferred taxa | 28 |
| Concatenated orthogroups | 4,997 |
| Effective amino-acid sites | 2,449,500 |
| Unique site patterns | 128,796 |
| Gaps | 3.09% |
| Observed invariant sites | 88.70% |

ND90Pr and ND90Pr.ref possessed identical sequences in the concatenated
alignment. One representative was retained for independent phylogenetic
inference. The 29-label display tree does not establish independent
phylogenetic placement of the duplicate.

## Substitution model selection

Model selection was conducted using the integrated MOOSE procedure in
RAxML-NG version 2.0.3.

LG, WAG and JTT amino-acid substitution matrices were considered with
alternative frequency and rate-heterogeneity configurations, including
invariant sites, discrete gamma and FreeRate models with two to four
rate categories.

The initial candidate space contained 60 models. MOOSE heuristic
screening resulted in evaluation of 15 distinct models using the
preliminary reference topology.

The Bayesian Information Criterion was used to rank candidate models:

BIC = -2 ln(L) + k ln(n)

where L is the optimized likelihood, k is the parameter count used
by the criterion, and n is the sample size.

Lower BIC values indicate a preferred balance between model fit and
complexity within the evaluated candidate set.

### Complete evaluated model ranking

| Rank | Model | Log-likelihood | BIC | Delta BIC |
|---:|---|---:|---:|---:|
| 1 | WAG+FC+I+R3 | -10178595.638349 | 20358324.054072 | 0.000000 |
| 2 | JTT+FC+I+R3 | -10198978.097004 | 20399088.971382 | 40764.917310 |
| 3 | WAG+I+R3 | -10212066.232369 | 20424985.725619 | 66661.671547 |
| 4 | JTT+I+R3 | -10216477.566286 | 20433808.393453 | 75484.339381 |
| 5 | LG+FC+I+R3 | -10220511.991559 | 20442156.760494 | 83832.706422 |
| 6 | LG+FC+I+R4 | -10220512.023877 | 20442186.247918 | 83862.193846 |
| 7 | LG+FC+R4 | -10220925.222373 | 20442997.933516 | 84673.879444 |
| 8 | LG+FC+I+R2 | -10222543.122934 | 20446189.600453 | 87865.546381 |
| 9 | LG+FC+R3 | -10222539.604323 | 20446197.274627 | 87873.220555 |
| 10 | LG+FC+R2 | -10227833.720427 | 20456756.084046 | 98432.029974 |
| 11 | LG+FC+I+G4 | -10239757.001623 | 20480602.646438 | 122278.592366 |
| 12 | LG+FC+I | -10253242.003919 | 20507557.939635 | 149233.885563 |
| 13 | LG+FC+G4 | -10262841.872257 | 20526757.676310 | 168433.622238 |
| 14 | LG+I+R3 | -10265326.095186 | 20531505.451252 | 173181.397180 |
| 15 | LG+FC | -10393161.116318 | 20787381.453038 | 429057.398966 |


### Justification for the selected model

WAG+FC+I+R3 was retained because it produced the minimum BIC
among the evaluated candidates.

- WAG represents the selected empirical amino-acid substitution matrix.
- FC uses amino-acid frequencies calculated from the alignment.
- I estimates the proportion of invariant sites.
- R3 accommodates across-site rate heterogeneity through three
  FreeRate categories.

The selected model had a BIC advantage of approximately 40,764.92
over the next-ranked model, JTT+FC+I+R3.

The selection was therefore based on statistical model comparison,
rather than arbitrary use of a conventional substitution matrix.
It does not establish that the model is biologically correct or
optimal among all possible models.

### Maximum-likelihood tree selection

Four adaptive maximum-likelihood searches were conducted using
WAG+FC+I+R3 and different starting trees.

| Rank | Run | Final log-likelihood |
|---:|---|---:|
| 1 | Run04 | -10178480.327950 |
| 2 | Run01 | -10178540.268613 |
| 3 | Run02 | -10178836.970232 |
| 4 | Run03 | -10179088.547233 |

Run04 was selected because it returned the highest recorded likelihood.

The full-data and separately QC-filtered phylogenetic trees had an
unrooted Robinson-Foulds distance of zero, supporting robustness
to the specific filtering comparison.

### Branch support and independent validation

- Conventional bootstrap: 1,000 validated replicate trees.
- FBP: independently cross-validated.
- TBE: independently calculated and confirmed using Booster.
- SH-aLRT: 1,000 resamples.
- EBG: additional predicted branch-support metric.
- gCF: 4,872 validated gene trees, with 125 excluded loci.
- Gene concordance: cross-validation completed for all 25 branches.

The formal autoMRE bootstrap convergence criterion was not met
after 1,000 replicates. Biological rooting remains unresolved.
These limitations are retained explicitly.

### Supporting evidence

- [Detailed methodology and model-selection QC](historical_snapshot/docs/METHODS_QC_MODEL_SELECTION.md)
- [Model-selection verification code](historical_snapshot/validation/verify_bipolaris_model_selection.py)
- [Model and alignment checksums](docs/Verified_Input_Model_SHA256.tsv)
- [MOOSE and ML analysis files](results/phylogenomics/model_and_ML/)
- [Final phylogenomic results](results/phylogenomics/FinalVerified/)
- [Booster validation](results/phylogenomics/BoosterQC/)
- [Final scientific limitations](docs/FINAL_RESULTS_AND_LIMITATIONS.md)


## Complete workflow, methodology and scientific justification

The complete analysis methodology documents the original workflow,
recorded commands, software parameters, scientific rationale,
quality-control procedures, model-selection results, bootstrap
validation, gene-concordance recovery and reproducibility evidence.

**Detailed documentation:**
[Complete Workflow, Methods and Quality Control](docs/COMPLETE_WORKFLOW_METHODS_QC.md)

This document explains the analytical decisions and supersedes
the earlier interim bootstrap status.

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


## CAFE5 gene-family expansion and contraction

The downstream CAFE5 workflow includes membership auditing,
relative ultrametric tree construction, family filtering,
birth-death model fitting, ancestral reconstruction,
multiple-testing correction and publication plotting.

The analysis evaluated 9,081 families across 28 modeled taxa
from 29 labelled proteomes. All 54 incoming branches were
validated, and 522 families met the BH-adjusted threshold of 0.05.

Detailed documentation: [CAFE5](CAFE5/README.md).
