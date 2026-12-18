# Complete OrthoFinder workflow: methods, decisions, quality control and reproducibility

**Evidence cutoff:** 18 December 2026. This consolidated record supersedes the earlier 17 December interim methods/status document. It is grounded in the researcher-supplied execution logs, archived source inventory, final verification reports and GitHub upload confirmation (initial OrthoFinder module commit a77a982). Earlier source files remain unchanged. Original full WSL datasets were not directly accessed by the documentation author; where an exact parameter/decision is not established by the logs, consult the linked saved code and report instead of guessing. This is reproducibility documentation, not proof of biological model adequacy.

**Analysis population:** 29 labelled proteomes. Phylogenetic model selection, selected-model maximum likelihood (ML) inference and conventional bootstrap inference used 28 nonredundant concatenated amino-acid sequences. The original two ND90Pr labels are retained in the 29-proteome comparative analyses.

## 1. Overall workflow and the reason for each step

| Stage | Procedure and purpose | Quality criterion / evidence |
|---|---|---|
| Input proteomes | Use the predicted protein sets for 29 labelled genomes. Protein-level comparisons allow inference of homologous gene families and amino-acid sequence relationships. | Retain unambiguous genome/protein identifiers; check counts, uniqueness, input accessions, assembly and annotation information. Proteome count was 29; independent assembly/BUSCO metrics were not provided here. |
| Orthology inference | OrthoFinder with DIAMOND searches, MCL inflation 1.2, FAMSA alignment and FastTree trees. | Audit actual orthogroup membership against protein identifiers; check assigned/unassigned accounting and membership consistency. |
| Single-copy orthogroup selection | Select one protein from each of the 29 genomes in the same verified orthogroup. | 4,997 strictly single-copy groups in the audited matrix. This minimizes paralog ambiguity; it does not guarantee orthology or absence of gene-tree discordance. |
| Alignment | Recover existing alignments where their contents match verified membership; generate missing alignments with FAMSA. | 3,035 recovered, 1,962 newly generated; 4,997 reported valid and 0 invalid in the FAMSA validation output. |
| Trimming | Remove unreliable alignment columns with trimAl; use recorded fallback settings only where primary trimming failed. | Check complete taxon representation, aligned length, nonempty sequences and post-trimming validity. Trimming is not a guarantee that all retained columns are homologous. |
| Concatenation | Concatenate validated protein alignments in a fixed taxon order with a locus/site index. | 4,997 orthogroups, 29 labels, 2,449,502 concatenated sites in the full dataset. |
| Nonredundant input | Remove one identical supermatrix row and two fully undetermined columns from the model-testing input. | 28 labels, 2,449,500 effective sites, 128,796 unique patterns; verified alignment/tree taxon match. |
| Preliminary ML | Six independent searches using LG+G4, with three parsimony and three random starting trees. | Compare final likelihoods, topology and tree integrity; select the highest-likelihood candidate for MOOSE. |
| Model selection | MOOSE with BIC, on the preliminary best topology and effective 28-taxon alignment. | 15 evaluated candidates from an initially advertised 60; lowest BIC was WAG+FC+I+R3. |
| Selected-model ML | Four independent searches using WAG+FC+I+R3, adaptive topology optimization and re-optimized parameters. | Highest-likelihood run was Run04, which is the recorded reference tree. |
| Sensitivity analysis | Compare the full-data reference topology with the separate QC-filtered dataset tree. | Reported RF distance 0. This addresses one filtering sensitivity, not all potential errors. |
| Branch support | Conventional Felsenstein bootstrap, transfer bootstrap, SH-aLRT and EBG, with separate interpretation of each metric. | All 1,000 conventional trees validated; formal autoMRE nonconvergence explicitly retained; FBP and TBE independently confirmed with Booster. |
| Comparative genomics | Audit orthogroups, calculate presence/absence and copy-number matrices, pan-proteome categories, shared groups and accumulation curves; inspect duplication tables. | Preserve definitions, denominators, membership checks and full tables. Avoid equating orthogroups, proteins and duplication events. |
| Publication and reproducibility | Final figure scripts, reference tree, support results, tables, script archive, versions, SHA-256 manifest. | The final 7,534-file source/result snapshot passed SHA-256/ZIP verification and was uploaded. Figures intentionally deferred for R. |

## 2. OrthoFinder analysis and membership QC

### Recorded launch command

On the original WSL computer, the recorded launch was equivalent to:

```bash
BASE=/mnt/d/Bipolaris_genomes/ORTHOFINDER
PROJECT="$BASE/OrthoFinder_29genomes_chunked_2026"
RES="$PROJECT/OrthoFinder_Fresh_Run/Results_Dec02"
WORK="$BASE/Bipolaris29_PHYLOGENOMICS"
OUT="$BASE/Bipolaris29_COMPARATIVE_GENOMICS"
RAX="$WORK/06_raxml"

source "$HOME/conda/etc/profile.d/conda.sh"
conda activate bipolaris_of313

orthofinder -f "$PROJECT/InputProteomes" \
    -o "$PROJECT/OrthoFinder_Fresh_Run" \
    -t 4 -a 1 -M msa -S diamond -A famsa -T fasttree -I 1.2
```

This is the historical launch command, not a command to rerun over existing output. Use a new directory for any independent reproduction. Verify the exact installed OrthoFinder and dependency versions from WSL; the environment name alone is not definitive version evidence.

DIAMOND performs protein similarity searches; the orthogroup clustering uses homologous relationships, while gene trees and species-tree inference support orthology and duplication analysis. FAMSA and FastTree were explicitly requested in this run. MCL inflation 1.2 was the recorded choice; no inflation-parameter sensitivity test has been reported, so it should not be described as empirically optimized for this dataset.

### Audit discrepancies (must retain both records)

| Statistic | Original OrthoFinder summary | Later verified membership audit |
|---|---:|---:|
| Labelled genomes/proteomes | 29 | 29 |
| Input proteins | 308,532 | 308,532 |
| Assigned proteins | 305,529 | 305,585 |
| Unassigned proteins | 3,003 | 2,947 |
| Orthogroups | 13,879 | 13,832 |
| Groups present in all 29 | 6,305 | 6,314 |
| Strict single-copy groups | 5,000 reported | 4,997 verified |
| Isolate-specific orthogroups | 58 | 58 |

The later audit reported zero membership errors and zero discrepancies with the unassigned-protein table under its own rules. This is evidence of the later table's internal consistency, not an explanation of the differences between summaries. Do not claim that 47 orthogroups were deleted or identify the cause without comparing actual output versions, identifier mappings and audit logic.

Three problematic orthogroup identifiers appearing in the early diagnostic transcript were OG0000993, OG0000998 and OG0001039. The transcript also showed a line-count result of 4,999 for the original single-copy list; a line count is not a reliable record count when the last line lacks a newline. The final analysis used 4,997 verified groups. Retain the mapping and exclusion tables to establish why individual groups were accepted or rejected.

**Why strict single-copy genes?** A concatenation with one verified orthologue per genome per locus avoids blindly aligning multiple paralogous copies. At 29 genomes this yields 4,997 × 29 = 144,913 locus-level protein entries. This is not the count of all proteins in the proteome dataset.

**Archived checking code:**

- `audit_single_copy_msas.py`
- `verify_single_copy_membership.py`
- `recover_verified_single_copy.py`
- `validate_recover_msas.py`
- `comparative_genomics.py`

Review the actual membership checks and identifiers in these saved scripts; the original code bodies and associated QC files are the authoritative implementation evidence; see the source appendix for selected excerpts collected from the actual repository.

## 3. Protein alignment, trimming and concatenation

### Multiple sequence alignment

The recorded FAMSA alignment log reported:

| Measure | Count |
|---|---:|
| Verified orthogroups | 4,997 |
| Recovered and validated original alignments | 3,035 |
| Newly generated FAMSA alignments | 1,962 |
| Total valid final alignments | 4,997 |
| Invalid final alignments | 0 |
| Concurrent FAMSA workers | 4 |
| Threads per FAMSA job | 1 |
| Batch size | 100 |

Existing MSAs were not automatically trusted just because a file existed. Reusing a verified MSA avoids unnecessary computation; generating the missing alignments restores a complete collection.

**FAMSA QC:** require the correct group and protein membership, expected taxon labels, equal aligned sequence lengths, unique labels and no missing/empty records. Match ungapped alignments against input proteins where required by the archived validator.

**Relevant scripts:** `generate_pending_famsa_msas.py`, `validate_recover_msas.py`.

### trimAl

The prior analysis record described trimAl `-automated1` for 4,994 alignments, with two recovered using `-gt 0.1` and one using `-gt 0.3` (4,997 total). Confirm these counts and fallback conditions against the final trimming summary before manuscript submission; the complete trimming log is not supplied here.

The automated trimming procedure attempts to remove unreliable alignment regions. The gap-threshold fallbacks use explicit column-occupancy rules instead of the primary automated heuristic; they were used only in recovery. They must be documented explicitly, and the retained loci checked again rather than assumed safe.

**Archived scripts:** `trim_validated_msas.py`, `recover_failed_trimmed_msas.py`, `final_validate_trimmed_msas.py`.

Do not invent general thresholds for sequence occupancy, minimum alignment length or variable sites; take them exactly from the original scripts and QC tables. A stricter QC-filtered dataset of 4,763 loci was previously reported; confirm this count and the exact exclusion thresholds in the final concatenation report.

### Concatenation and deduplication

| Property | Reported value |
|---|---:|
| Full concatenated orthogroups | 4,997 |
| Original taxon labels | 29 |
| Original concatenated length | 2,449,502 amino-acid columns |
| Fully undetermined columns removed for effective model test | 2 |
| Nonredundant taxon labels | 28 |
| Effective model-test alignment length | 2,449,500 columns |
| Unique site patterns | 128,796 |
| Gaps | 3.09% |
| Observed invariant sites | 88.70% |
| RAxML-NG partition count | 1 (unpartitioned model) |

The two labels Bipsor_ND90Pr and Bipsor_ND90Pr.ref had identical concatenated sequences (zero-length separation in the initial 29-label ML output). The analysis retained Bipsor_ND90Pr for nonredundant inference. This demonstrates identity at the selected concatenated protein sites, not complete identity of genomes or proteomes.

Both labels remained part of the comparative-genomics analysis. A 29-label visualization, if generated, can depict the redundant label with a zero-length branch, clearly indicating that it adds no independent phylogenetic information. Do not assign independent bootstrap support to the artificial duplicate-pair split. Report 28 distinct supermatrix sequences used for inference.

**Archived scripts:** `concatenate_validated_msas.py`, `validate_raxml_inputs.py`, `prepare_model_comparison.py`.

### Input integrity and the binary alignment warning

The prepared 28-taxon model testing alignment SHA-256 was:

`6378bf981c3d24e500ae5ceaca69323c04ce238bbbc2c53f5afa67093f30c1cd`

The corresponding preliminary tree SHA-256 was:

`d6381bc6a44f2580e1996f3f041972ff0374145f1d0ee372549c23bbcc8dd60c`

The first RAxML-NG binary alignment contained LG+G4m internally. Passing another model on the command line while loading that binary can cause the supplied model to be ignored. For alternative-model selection and selected-model inference, the analysis correctly used the original prepared FASTA with explicit model settings, not a binary alignment carrying the old LG model.

## 4. Preliminary maximum-likelihood searches under LG+G4

Six searches, one starting tree each, were conducted with RAxML-NG 2.0.3 (four threads, one worker). They used the same original parsed alignment and model.

| Run | Starting tree | Seed | Final log-likelihood | Unrooted topology |
|---|---|---:|---:|---|
| 01 | Parsimony | 12345 | -10307959.027263 | T01 |
| 02 | Parsimony | 23456 | -10307959.027437 | T01 |
| 03 | Parsimony | 34567 | -10307503.759110 | T02 |
| 04 | Random | 45678 | -10307959.027428 | T01 |
| 05 | Random | 56789 | -10307959.027823 | T01 |
| 06 | Random | 67890 | -10307959.027560 | T01 |

Run03 was selected because its log-likelihood was the largest (least negative), about 455.268 higher than the next best run. Five searches returned T01, but repeated recovery of a topology does not make it the highest-likelihood result. The RF distance of 6 between T01 and T02 represented three differing internal splits per tree (under the standard unrooted RF definition).

The preliminary LG+G4 model estimated gamma alpha around 0.020134. The reported extremely unequal discretized rates and 88.70% observed invariant sites motivated checking alternative forms of rate variation. Alpha alone does not mean the alignment or model was invalid.

Tree QC confirmed all 29 reported labels, no unexpected/missing/duplicate labels, finite nonnegative branch lengths, and matching file hashes. The program internally optimized the 28 unique sequences and restored identical labels in the initial tree outputs.

**Archived scripts:** `run_raxml_ml_first.sh`, `validate_first_ml_tree.py`, `run_additional_ml_searches.sh`, `compare_ml_searches.py`.

## 5. MOOSE model selection — exact command and rationale

MOOSE (MOdel Of Sequence Evolution) is integrated into RAxML-NG 2.0. Its automated, heuristic evaluation was used instead of completing every manually specified alternative-model fit. The earlier manual evaluation script was interrupted during LG+R4; it is historical work, not a completed exhaustive comparison.

The actual successful model-selection command, with equivalent path variables, was:

```bash
MSA="$RAX/07_Model_Comparison/00_input/Bipolaris28_Model_Test.fa"
TREE="$RAX/07_Model_Comparison/00_input/Bipolaris28_Model_Test.nwk"
MOOSE="$RAX/07_Model_Comparison/04_MOOSE_2026"

raxml-ng --moose \
  --msa "$MSA" --data-type AA --tree "$TREE" \
  --moose-options 'criterion=BIC/substitution-models=LG,WAG,JTT/rhas=E,I,G,I+G,R,I+R/freerate-categories=2-4' \
  --threads 4 --workers 1 --seed 12345 \
  --prefix "$MOOSE/Bipolaris_MOOSE"
```

This is the historical invocation. Do not run it over an existing prefix. The user-supplied tree was the best preliminary topology after removing the duplicate label. Model testing optimized likelihood on a common reference topology; final topology optimization was performed separately.

### Why these candidate components?

| Component | Scientific rationale |
|---|---|
| LG, WAG and JTT | Alternative empirical amino-acid exchangeability matrices; the data rather than an assumed universal best matrix determines relative support. |
| Model and empirical frequencies | Alternative residue-frequency treatments; empirical frequencies may better represent the amino-acid composition of the analyzed dataset. |
| E | Equal rates across sites as a simple baseline. |
| I | An explicitly estimated proportion of invariant sites. |
| G / I+G | Gamma-distributed among-site rate heterogeneity, with or without an invariant class. |
| R / I+R | FreeRate heterogeneity with separately estimated class rates and weights, with or without an invariant class. |
| R2 to R4 | Limited candidate category counts selected to compare model flexibility under practical computational constraints. More categories are not automatically preferable. |

The recorded command restricted testing to three empirical matrices and two to four FreeRate categories. The analysis used the default model-selection heuristics, including RHAS and FreeRate pruning. The candidate list initially displayed 60, but 15 evaluations were actually reported. **Do not write that all 60 models were fitted or that this was a global exhaustive search across all published amino-acid models.** Mixture models, other matrices, more categories and partition-specific models were not assessed by this command.

### Why BIC?

BIC = -2 log L + k ln n, where log L is the maximized log-likelihood, k the parameter count as defined by the software, and n the effective sample size used by the program.

Lower BIC indicates a better fit after penalizing complexity among the compared models. This matters because allowing more rate classes or empirical composition can improve the likelihood while increasing model complexity. It is a relative selection criterion, not an absolute model adequacy test. For the current supermatrix, report the software's actual BIC values rather than silently changing its definition of the sample size or parameter count.

### Complete ranking of the 15 logged evaluations

Model, log-likelihood and BIC below are transcribed from the successful MOOSE log. Delta BIC is calculated by subtracting the lowest logged BIC.

| Model | Log-likelihood | BIC | Delta BIC |
|---|---:|---:|---:|
| WAG+FC+I+R3 | -10178595.638349 | 20358324.054072 | 0.000000 |
| JTT+FC+I+R3 | -10198978.097004 | 20399088.971382 | 40764.917310 |
| WAG+I+R3 | -10212066.232369 | 20424985.725619 | 66661.671547 |
| JTT+I+R3 | -10216477.566286 | 20433808.393453 | 75484.339381 |
| LG+FC+I+R3 | -10220511.991559 | 20442156.760494 | 83832.706422 |
| LG+FC+I+R4 | -10220512.023877 | 20442186.247918 | 83862.193846 |
| LG+FC+R4 | -10220925.222373 | 20442997.933516 | 84673.879444 |
| LG+FC+I+R2 | -10222543.122934 | 20446189.600453 | 87865.546381 |
| LG+FC+R3 | -10222539.604323 | 20446197.274627 | 87873.220555 |
| LG+FC+R2 | -10227833.720427 | 20456756.084046 | 98432.029974 |
| LG+FC+I+G4 | -10239757.001623 | 20480602.646438 | 122278.592366 |
| LG+FC+I | -10253242.003919 | 20507557.939635 | 149233.885563 |
| LG+FC+G4 | -10262841.872257 | 20526757.676310 | 168433.622238 |
| LG+I+R3 | -10265326.095186 | 20531505.451252 | 173181.397180 |
| LG+FC | -10393161.116318 | 20787381.453038 | 429057.398966 |

**Decision: WAG+FC+I+R3.** It had the best observed BIC (20,358,324.054072) and log-likelihood (-10,178,595.638349). JTT+FC+I+R3 ranked second, with a BIC difference of 40,764.917310. The best evaluated LG configuration was LG+FC+I+R3 (delta BIC 83,832.706422). R3 was selected by the heuristic procedure, not because all possible WAG+R4 variants were tested. The choice is strongly supported relative to the evaluated set; it is not proof that alternative untested models could not improve fit.

| Selected component | Meaning |
|---|---|
| WAG | Whelan and Goldman empirical amino-acid substitution matrix (fixed exchangeabilities). |
| +FC | Residue frequencies calculated empirically from the input alignment, as confirmed by the RAxML-NG optimized-model log. |
| +I | Estimated invariant-site component. |
| +R3 | Three FreeRate categories, with estimated weights and rates for variable-site rate heterogeneity. |

Unlike equal rates or a simple discretized gamma distribution, the combination of invariant sites and FreeRate allows flexible rate variation. The observed 88.70% constant columns make variation in evolutionary rates a particularly relevant feature, but a constant alignment column is not automatically a biologically invariant site. The estimated invariant fraction is a model parameter.

MOOSE wall-clock time was 7,355.764 s (approximately 2 h 02 min 36 s). The `.raxml.moose.bestModel` correctly recorded the selected model family; it did not contain all fully optimized numerical parameter estimates. Those came from the subsequent selected-model ML search.

### Evidence and read-only checks

Preserve these small model selection outputs, if sharing is permitted:
- `Bipolaris_MOOSE.raxml.log`
- `Bipolaris_MOOSE.raxml.moose.json`
- `Bipolaris_MOOSE.raxml.moose.bestModel`
- a SHA-256 table for those outputs and the binary/input alignment (large alignments and RBA need not be uploaded).

Read-only WSL verification:

```bash
P="$RAX/07_Model_Comparison/04_MOOSE_2026/Bipolaris_MOOSE"

test -s "$P.raxml.moose.bestModel"
test -s "$P.raxml.moose.json"
test -s "$P.raxml.log"
python3 -m json.tool "$P.raxml.moose.json" >/dev/null
grep -E 'Evaluated model|Best model\(s\)|Partition #0:|Elapsed time:' "$P.raxml.log"
cat "$P.raxml.moose.bestModel"
sha256sum "$P.raxml.moose.bestModel" "$P.raxml.moose.json" "$P.raxml.rba"
```

Expected SHA-256 values:

| File | SHA-256 |
|---|---|
| .raxml.moose.bestModel | 7efb07d6c127fc38861db24b24831409e504a7fd82e57999a8ca5fa2e3805b6e |
| .raxml.moose.json | d8f367f80d6d8bacf5b5f08e73c911436b9efe371ecfe68c518f161df349e87e |
| .raxml.rba | a1b611eaf89111c281b77e32531116b3d7193cc9b9e4c634a6307361623e61c3 |

The companion `verify_bipolaris_model_selection.py` independently parses the model log, calculates its ranking, checks that the highest-ranked model is the recorded selected model, verifies reported hashes and the 29-to-28 FASTA label transition, and checks the four adaptive ML rankings. It does not re-run MOOSE, alter analysis files, test model adequacy, or validate every aspect of the original ML trees.

## 6. Final selected-model adaptive maximum likelihood

First selected-model search, from the preliminary topology:

```bash
raxml-ng --search --msa "$MSA" --model WAG+FC+I+R3 \
    --tree "$TREE" --opt-topology adaptive \
    --opt-model on --opt-branches on --lh-epsilon 0.1 \
    --threads 4 --workers 1 --seed 12345 \
    --prefix "$RAX/09_Adaptive_ML_WAG/Bipolaris28_Adaptive_ML_Run01"
```

Additional runs were made with two randomized parsimony starts (seeds 23456 and 34567) and one random start (seed 45678). The adaptive RAxML-NG algorithm adjusts its search behavior to the alignment difficulty; predicted difficulty was around 0.34–0.35 in the reported searches. This is a search diagnostic, not a confidence/support score.

| Rank | Run | Starting tree | Seed | Final log-likelihood | BIC |
|---:|---|---|---:|---:|---:|
| 1 | 04 | Random | 45678 | -10178480.327950 | 20358093.433275 |
| 2 | 01 | Preliminary Run03 | 12345 | -10178540.268613 | 20358213.314601 |
| 3 | 02 | Parsimony | 23456 | -10178836.970232 | 20358806.717839 |
| 4 | 03 | Parsimony | 34567 | -10179088.547233 | 20359309.871841 |

Run04 ranked highest by ML; it improved on Run01 by 59.940663 log-likelihood units. Run04 and Run01 shared the same unrooted topology (RF = 0); the other selected-model searches yielded different topologies. RF distances between these four trees ranged from 0 to 12.

The selected-model reference tree is `06_raxml/10_FINAL_PHYLOGENOMICS/02_reference_tree/Best_ML.nwk`. Its source is Run04, with tree SHA-256 `d4ed937ebb0a503b0e0da542a97e39eb07e77a378047c0647cee0659a90c0fba`. The optimized model file was copied as Best_ML.model; Run04 bestModel SHA-256 was `44c54eeeab079e0fbb8574e664bcec6f6a6ab0388f63945ea1f84243a412bcc1`. Verify the copy hashes before publication.

The optimized Run04 model estimated an invariant-site fraction of 0.628312; its FreeRate output reported:

| Class | Weight | Rate |
|---:|---:|---:|
| 1 | 0.916597 | 0.513992 |
| 2 | 0.077679 | 5.100154 |
| 3 | 0.005724 | 23.183106 |

Class numbers are those printed by RAxML-NG. Rates and weights are relative model parameters, not proportions of observed invariant columns or biological categories of genes.

**Decision:** retain the best recorded ML result under the selected model, not the most frequently recovered topology or the preliminary LG tree. The RF=0 between Run01 and Run04 and between the full and separate QC-filtered tree suggests robustness to those specific comparisons. Only four starts were examined under this model; a global optimum, all model sensitivity, and absence of long-branch or compositional artifacts are not proven.

**Checking code:** `run_adaptive_ml_wag.sh`, `run_additional_adaptive_ml.sh`, `validate_adaptive_ml_tree.py`, `compare_adaptive_ml.py`, `validate_trees.py`, `run_final_phylogenomics.sh`.

## 7. Conventional bootstrap — completion, recovery and uncertainty

### Design and implementation

A fixed target of 1,000 conventional, nonparametric site-bootstrap replicates was selected by the researcher. This provided substantially more replicate trees than the initial 100-tree interim run. Each replicate samples columns from the concatenated protein alignment with replacement and estimates a replicate tree under the selected model. These are site-bootstrap replicates, not 1,000 independent loci, ultrafast bootstrap trees or SH-aLRT resamples.

The selected 28-taxon FASTA was used with WAG+FC+I+R3. The analysis ran as 20 sequential batches of 50 trees with distinct recorded seeds, four threads and one worker. Batches and checkpoint files allowed recovery on the available WSL machine without repeating successful searches. Explicit numeric replicate counts meant that the full 1,000-tree target was pursued, even though separate convergence assessments were performed.

Recorded batch 020 invocation (using variables defined in section 2):

```bash
MSA="$RAX/07_Model_Comparison/00_input/Bipolaris28_Model_Test.fa"
REF="$RAX/10_FINAL_PHYLOGENOMICS/02_reference_tree/Best_ML.nwk"
raxml-ng --bootstrap --msa "$MSA" --model WAG+FC+I+R3     --bs-trees 50 --bs-metric fbp --bs-write-msa off     --threads 4 --workers 1 --seed 820180     --prefix "$OUT/08_phylogenomics/01_bootstrap_batches/Bootstrap_020"
```

The exact batch commands, seeds, run durations, checkpoints and original bootstraps are preserved under the run records and in the master script. Some logs reported writing replicate MSAs despite the off setting; the large intermediate replicate alignments are not part of the submission.

### Why recovery was used rather than changing the inferential method

1. The initial 100 trees were collected and conventional support mapped to the reference; autoMRE did not converge.
2. Slow execution prompted a safe suspension of the master process and RAxML-NG, with backups of the partial batch, checkpoints, logs and binary alignment; 150 complete trees plus 13 complete temporary trees were recovered and audited. The 163-tree support and nonconvergence were interim results only.
3. The ongoing conventional bootstrap was resumed because the intended target was 1,000. No ultrafast or SH-aLRT resamples were substituted for conventional trees. Later interrupted jobs reused recorded checkpoints; completed batches were retained.
4. Final validation independently confirmed 20 batches of 50 trees, 1,000 replicate trees total, expected nonredundant taxa, reference bipartitions and checksums. The partial 163-tree archive was not appended as additional replicates.

### Convergence and stability are separate questions

The recorded autoMRE tests used cutoff 0.03 (3%). The 100-tree and 163-tree tests returned nonconvergence, and the final report explicitly stated **Bootstopping test did not converge after 1000 trees**. At 1,000 trees the target count was complete, not the convergence criterion.

An independent split-frequency comparison of the first and last 500 replicate trees found a maximum absolute FBP difference of 3.8 percentage points. Examples:

| Branch | All 1,000 FBP (%) | First 500 (%) | Last 500 (%) | Absolute difference (percentage points) |
|---|---:|---:|---:|---:|
| B21 | 45.1 | 47.0 | 43.2 | 3.8 |
| B05 | 71.0 | 72.8 | 69.2 | 3.6 |
| B19 | 48.1 | 49.8 | 46.4 | 3.4 |
| B13 | 94.2 | 95.6 | 92.8 | 2.8 |
| B09 | 53.4 | 54.2 | 52.6 | 1.6 |

This comparison is descriptive; it is not evidence that the autoMRE criterion was fulfilled. B19 and B21 have weak exact split-frequency support despite high TBE and SH-aLRT. Do not describe every branch as robust or assert directional ancestry.

**Evidence:** [Final bootstrap convergence](../results/phylogenomics/FinalVerified/Bootstrap_Convergence.log), [batch validation](../results/phylogenomics/FinalVerified/Bootstrap_Batch_Validation.tsv), [1,000 replicate trees](../results/phylogenomics/FinalVerified/Validated_1000_Bootstrap_Trees.nwk), [batch stability](../results/phylogenomics/BoosterQC/Bootstrap_Batch_Stability.tsv).

## 8. Branch-support estimation and independent cross-validation

### Why use multiple support statistics?

| Statistic | Meaning | What it does not establish |
|---|---|---|
| FBP | Percentage of bootstrap trees containing the exact reference bipartition. | Not the probability the tree is true. |
| TBE | Support based on near-matching splits, weighting the distance to the closest replicate split. | Not the exact split frequency; it can be high when individual taxa move. |
| SH-aLRT | Local likelihood-based support from alternative nearby topologies, with 1,000 local-test resamples in this analysis. | Not 1,000 independent conventional bootstrap trees. |
| EBG | A model-based prediction of bootstrap support (Educated Bootstrap Guesser). | Not a count of replicate trees. |
| gCF | Fraction of decisive locus trees containing the reference bipartition. | Not a conventional bootstrap probability; low gCF can reflect unresolved or poorly informative gene trees as well as conflict. |

FBP on a branch equals 100 times the number of replicate trees containing its bipartition divided by the number of trees. For TBE, let p be the size of the smaller reference split side. Across bootstrap trees take the mean minimum number of taxon transfers needed to reproduce that split; TBE on the percentage scale is 100 times [1 - mean transfer distance/(p-1)]. Consider both orientations as equivalent and terminal splits when calculating the minimum. This method and the appropriate comparison with FBP are described in the [transfer-bootstrap literature](https://pmc.ncbi.nlm.nih.gov/articles/PMC7141843/).

The reference tree is the highest-likelihood selected-model Run04, with 28 distinct taxa and 25 internal splits. Comparison was by canonical unrooted bipartition, not node numbering or raw Newick branch order. Final FBP and TBE use the same 1,000 trees. SH-aLRT and EBG were computed in earlier completed separate runs on the reference topology and retained after topology validation. The recorded SH-aLRT invocation used `--all --opt-topology off --bs-metric sh --sh-reps 1000 --sh-epsilon 0.1 --threads 4 --workers 1 --seed 900003 --model WAG+FC+I+R3`; the software also reported a final NNI step, so the matching output topology was specifically checked rather than inferred from the command alone. EBG used `--ebg` and seed 900002 on the same reference and alignment. The reference branch lengths and model remain those of Run04.

### TBE discrepancy and resolution

Initial TBE mapping from RAxML-NG and a separate IQ-TREE support-mapping run produced values matching or rounding the exact FBP, including on larger bipartitions where the independent minimum-transfer calculation differed. The original cross-validation stopped rather than silently accepting a scale multiplier. Repeating the RAxML support mapping did not resolve the difference. Across 25 branches, discrepancies from independently calculated TBE reached 44.77777778 percentage points for RAxML and 44.87777778 for the reported IQ-TREE check. The exact software cause was not established.

A separate Booster computation using the same validated 1,000 replicate trees confirmed the independent calculations:

| Cross-validation | Maximum absolute difference (percentage points) | Status |
|---|---:|---|
| FBP vs Booster | 1.4210854715202004e-14 | PASS |
| TBE vs Booster | 0.00003333 | PASS |

Use the independently calculated and Booster-confirmed TBE, not the earlier disagreement outputs. Both the erroneous-for-this-purpose mapping evidence and its resolution were archived; this is not a general claim that the software implementations are always wrong.

### Final branch support summary (all values on 0–100 scale)

| Method | Internal branches | Minimum (%) | Maximum (%) | Mean (%) |
|---|---:|---:|---:|---:|
| FBP (1,000 trees) | 25 | 45.10 | 100.00 | 89.192 |
| TBE (1,000 trees, Booster-confirmed) | 25 | 53.40 | 100.00 | 94.7158 |
| SH-aLRT (1,000 resamples) | 25 | 96.00 | 100.00 | 99.76 |
| EBG | 25 | 11.00 | 100.00 | 64.96 |
| gCF (4,872 locus trees) | 25 | 0.00 | 30.0082 | 2.7094 |

The metrics answer different questions and should not be combined into a mean across methods. High local support does not override weaker bootstrap or gene-concordance support.

**Evidence:** [final branch comparison](../results/phylogenomics/FinalVerified/Branch_Support_Comparison.tsv), [summary](../results/phylogenomics/FinalVerified/Branch_Support_Summary.tsv), [TBE software audit](../results/phylogenomics/FinalVerified/TBE_Software_Audit.tsv), [Booster FBP/TBE branch validation](../results/phylogenomics/BoosterQC/Booster_Branch_Validation.tsv), [Booster final validation](../results/phylogenomics/BoosterQC/Booster_Final_Validation.txt).

## 9. Gene-tree concordance — polytomy-aware recovery

For each of the 4,997 concatenated orthogroups the gene-tree collection was processed by the saved master workflow. The validated collection retained 4,872 locus-level trees and excluded 125 loci; the exclusion criteria and individual loci are in the archived gene-tree audit and source. Do not claim that 4,997 new independent per-gene ML searches were performed without verifying the source provenance. Per-locus trees are distinct evidence from the 1,000 site-bootstrap trees.

The initial RAxML-NG gCF attempt failed because its replicate-tree reader rejected multifurcating gene trees. Independent auditing found 4,872 trees not fully resolved (none classified as fully resolved in that audit). A first IQ-TREE attempt also failed because 249 trees were interpreted as rooted and the `__root__` pseudo-taxon was not present in the unrooted ML reference.

The 249 root representations were then corrected to unrooted Newick representations without inventing edges or resolving any polytomies. Every input/output taxon set and canonical unrooted bipartition set was checked for equivalence. All 4,872 validated gene trees were retained, with 0 artificial resolutions. IQ-TREE 3.1.4 accepted all as unrooted and completed gCF on the 28-taxon Run04 reference.

Recorded successful invocation:

```bash
GCF="$OUT/08_phylogenomics/06_gCF/Unrooted_GCF_DaTxDl"
iqtree3 -t "$REF" --gcf "$GCF/Unrooted_4872_Gene_Trees.nwk"     -T 4 --seed 900004 --prefix "$GCF/Bipolaris_gCF"
```

For all 25 reference splits, the counts of concordant gene trees from IQ-TREE matched independent split counts (25/25 PASS). The gCF table reports 4,872 decisive trees per reference branch and distinguishes unresolved trees. The strongest gCF branch was approximately 30.01% (1,462 concordant trees); several branches were 0%. These observations must be interpreted in light of unresolved individual gene trees, not taken alone as proof of hybridization, incomplete lineage sorting or other biological discordance. Gene concordance complements conventional bootstrap support; no site concordance or coalescent species-tree analysis is certified in the current module.

**Evidence:** [validated unrooted gene trees](../results/phylogenomics/gCF/Unrooted_4872_Gene_Trees.nwk), [IQ-TREE concordance statistics](../results/phylogenomics/gCF/Bipolaris_gCF.cf.stat), [25-branch independent cross-validation](../results/phylogenomics/gCF/IQTree_gCF_Cross_Validation.tsv), [IQ-TREE concordance documentation](https://iqtree.github.io/doc/Concordance-Factor).

## 10. Comparative genomics, pan-proteome and gene duplication

### Audited pan-proteome

The analysis retained all 29 labeled proteomes, independent of the reduction to 28 distinct concatenated sequences for phylogenetics. If one genome has multiple copies in an orthogroup, presence/absence counts it once, whereas copy-number analyses use the protein count. Unassigned proteins are separate from orthogroup categories.

| Category | Orthogroups | Assigned proteins |
|---|---:|---:|
| Core | 6,314 | 187,046 |
| Soft core | 1,712 | 48,559 |
| Shell | 3,046 | 62,451 |
| Cloud | 2,702 | 7,361 |
| Isolate-specific | 58 | 168 |
| Total | 13,832 | 305,585 |

The core contains orthogroups present in all 29 genomes; isolate-specific means present in only one. Intermediate occupancy cutoffs must come from the exact archived comparative script rather than another software package's conventions. See the generated source appendix and the audited tables. The 2,947 unassigned proteins are not counted as additional orthogroups. The original 13,879-group OrthoFinder summary remains archived separately and is not substituted for this membership-audited table.

### Other completed comparative tables

- Per-genome statistics count assigned/unassigned proteins, category membership, orthogroups present and multicopy orthogroups. These document gene-family content and assignment efficiency rather than assembly completeness.
- Presence/absence matrices use one cell per orthogroup and genome. Copy-number matrices retain actual counts. The shared orthogroup matrix calculates the count of groups present in both genomes; the diagonal is the count for the genome itself. No arbitrary species grouping is imposed.
- Accumulation curves use 1,000 genome-order permutations. At each sample size the pan count is the union of orthogroups observed so far, while the core count is the intersection. The plotted 2.5th and 97.5th percentiles summarize variation across ordering permutations, not confidence intervals on independent biological population means. These curves do not by themselves establish an open or closed pangenome.
- Copy-number variation, overlaps and extended orthology metrics are stored in the comparative output directories. Exact category boundaries, random seeds and table names are determined from the saved code and recorded command files; the appendix surfaces relevant source lines without inventing thresholds.

### Duplication events

The original OrthoFinder `Duplications.tsv` has 4,853 rows: 2,040 terminal, 2,749 non-terminal, and 64 non-terminal STRIDE events. Recording the software's event type is not evidence of a separate genome duplication mechanism.

| OrthoFinder event support threshold | Recorded events |
|---|---:|
| All | 4,853 |
| >= 0.50 | 2,549 |
| >= 0.70 | 2,367 |
| >= 0.90 | 2,317 |
| >= 0.95 | 2,316 |
| >= 0.98 | 2,316 |
| >= 1.00 | 2,316 |

The high-confidence threshold of 0.98 was selected for a conservative visualization subset; it was not selected by a statistical model comparison. Report both the full and filtered sets. Gene membership and label mapping should be checked against the orthogroup table rather than splitting prefixes indiscriminately.

Final packaging QC counted 35 event rows with at least one blank daughter field. Blank cells are retained and reported; they are not evidence of biological absence, and missing daughter genes are not imputed. The event totals above remain the recorded event counts. A link between genes on opposite daughters can only be constructed from represented gene labels in both sets, after label-resolution validation. A cross product of daughter sets may produce multiple links per event, so links, events and genes must be counted separately. Physical chromosome position/synteny requires real genomic coordinates; a circular schematic of event relationships does not establish collinearity. Gene-family expansion/contraction modelling requires a separate appropriately rooted/time-scaled tree and filtered family data (e.g., CAFE5), and is not certified here.

**Evidence:** [pan-proteome summary](../results/comparative_genomics/02_pan_proteome/Pan_Proteome_Summary.tsv), [per-genome statistics](../results/comparative_genomics/02_pan_proteome/Per_Genome_Statistics.tsv), [comparative tables](../results/comparative_genomics/), [orthogroup membership](../results/orthofinder_original/Orthogroups/Orthogroups.tsv), [original duplication events](../results/orthofinder_original/Gene_Duplication_Events/Duplications.tsv).

## 11. Software, reproducibility and manuscript limitations

RAxML-NG 2.0.3 was used for the final phylogenomic analysis. IQ-TREE 3.1.4 performed the successful gCF computation. Booster independently confirmed FBP and TBE. The exact environment names, package/build inventories, logs and recorded commands provide version provenance; verify all other software version strings from those evidence files rather than inferring them from environment names. The repository preserves source code as used, including absolute WSL paths, and keeps historical diagnostic scripts distinct from final results. Four available CPU threads and approximately 11 GiB RAM were constraints of the original machine; checkpoint recovery addressed practical runtime limitations.

Initial GitHub archive: 7,534 checksum-listed files plus its manifest; source and result ZIP verification passed, then the OrthoFinder module was uploaded alongside OrthoVenn3. This count describes the 18 December snapshot, not the count after subsequent documentation additions. Some commands were recorded in the terminal but never saved as standalone scripts; historical command notes and actual logs preserve what was recovered. Raw proteomes, complete full alignments, large binary files and bootstrap MSAs are excluded. Exact accessions, annotations/provenance, data availability and permitted licensing need to be supplied before journal submission. Do not include credentials or publish data not authorized for sharing.

The independently verified reference and branch-support results should be taken from [FinalVerified](../results/phylogenomics/FinalVerified/) and [BoosterQC](../results/phylogenomics/BoosterQC/). The [current final-results document](FINAL_RESULTS_AND_LIMITATIONS.md) lists the status and caveats; the [historical methods snapshot](../historical_snapshot/docs/METHODS_QC_MODEL_SELECTION.md) is retained for early-stage provenance, not the current bootstrap status.

### Publication figure plan (not yet executed)

1. Phylogenomic relationships: reference 28-taxon tree with explicitly labeled empirical support, or a 29-label display noting the duplicate and arbitrary drawing root. Report a scale bar only on a branch-length phylogram.
2. Pan-proteome composition and accumulation: audited orthogroups and recorded 1,000-order percentiles.
3. Shared orthogroups: 29-genome matrix with diagonal meaning and counts.
4. Duplication visualization: all recorded and conservative support subsets, distinguish event vs pair-link counts and handle incomplete daughters.

Figures will be produced in R later. No publication figures are claimed to exist as part of the final GitHub snapshot.

### Verification and audit trail

```bash
# Within the OrthoFinder module of a reviewed checkout:
sha256sum -c SHA256SUMS
```

This verifies bytes, not scientific adequacy. Read the actual command logs, the [source inventory](Source_Inventory.tsv), and [input/model checksums](Verified_Input_Model_SHA256.tsv). The independent MOOSE verification code and its saved JSON report reside in the historical snapshot. No verification here establishes bootstrap convergence, a biological root, exact locus-specific species relationships, model adequacy, or completed externally dependent analyses. CAFE5, GO/KEGG enrichment, CAZymes, secretome/effectors, PHI-base, secondary metabolites, codon-level selection, synteny, HOG interpretation and site concordance are separate where they require further inputs or analysis; OrthoVenn3 and other modules are independent.

## 12. Manuscript-ready methodology draft (one paragraph)

Protein orthology was inferred for 29 labelled Bipolaris proteomes using OrthoFinder with DIAMOND similarity searches, FAMSA multiple sequence alignment, FastTree gene trees and MCL inflation 1.2. Orthogroup membership was independently audited and 4,997 groups with one verified protein per genome were retained for concatenated phylogenomic analysis. Valid existing protein alignments were recovered and missing alignments generated using FAMSA, followed by trimAl trimming, validation and concatenation. The full supermatrix contained 2,449,502 amino-acid positions; one redundant ND90Pr reference sequence matching ND90Pr at all concatenated positions and two fully undetermined columns were removed, yielding 28 nonredundant taxa and 2,449,500 sites. Six preliminary ML searches under LG+G4 provided a starting topology for model selection using MOOSE in RAxML-NG 2.0.3. LG, WAG and JTT substitution matrices with alternative frequency and rate-heterogeneity configurations were considered; WAG+FC+I+R3 had the lowest BIC among 15 evaluated models after heuristic screening of 60 initial candidates. Four adaptive ML searches optimized tree topology, branch lengths and free model parameters, retaining the highest-likelihood tree. The unrooted topology was identical to that recovered for a more strictly QC-filtered dataset. Branch support was assessed using 1,000 site-bootstrap replicate trees and separately estimated SH-aLRT (1,000 resamples) and EBG; FBP and transfer-distance-based TBE were independently calculated and cross-validated using Booster. Formal autoMRE convergence was not achieved at 1,000 replicates and branch support uncertainty was retained. Gene concordance factors were calculated in IQ-TREE 3.1.4 from 4,872 validated locus trees after correcting root representations without artificially resolving polytomies. Audited comparative gene-family analyses retained all 29 proteome labels to calculate orthogroup occupancy, core and accessory composition, shared groups, copy numbers and accumulation curves from 1,000 ordering permutations; recorded gene duplications were summarized separately, including the conservative support threshold of 0.98. The ML reference tree was treated as unrooted; the identical sequence's display-only label was not regarded as an independently inferred taxon.

This draft must be reviewed alongside the actual script-defined cutoffs, software citations, accession information and isolate metadata; exact journal methods should not claim synthetic, unsaved or externally dependent analyses were completed.

## 13. References and documentation

These sources support software/method descriptions. All study-specific numerical results above are from supplied analysis logs, not from the literature.

1. Emms, D. M. and Kelly, S. (2019). OrthoFinder: phylogenetic orthology inference for comparative genomics. Genome Biology 20, 238. https://doi.org/10.1186/s13059-019-1832-y
2. OrthoFinder v3 methods and documentation: https://doi.org/10.1038/s41592-026-03126-6 ; https://orthofinder.github.io/OrthoFinder/tutorials/advanced-usage/ . Confirm which version was used.
3. Deorowicz, S., Debudaj-Grabysz, A. and Gudyś, A. (2016). FAMSA: Fast and accurate multiple sequence alignment of huge protein families. Scientific Reports 6, 33964. https://doi.org/10.1038/srep33964
4. Capella-Gutiérrez, S., Silla-Martínez, J. M. and Gabaldón, T. (2009). trimAl: a tool for automated alignment trimming in large-scale phylogenetic analyses. Bioinformatics 25, 1972–1973. https://doi.org/10.1093/bioinformatics/btp348
5. Kozlov, A. M. et al. (2019). RAxML-NG: a fast, scalable and user-friendly tool for maximum likelihood phylogenetic inference. Bioinformatics 35, 4453–4455. https://doi.org/10.1093/bioinformatics/btz305
6. Kozlov, A. M. et al. (2026). RAxML-NG 2: Automatic model selection, novel tree search heuristics, and fast branch support metrics. bioRxiv preprint (not peer-reviewed in the retrieved version). https://doi.org/10.64898/2026.09.09.750097 ; software https://codeberg.org/amkozlov/raxml-ng . Use the citation indicated by the installed version if a newer peer-reviewed article is available.
7. Whelan, S. and Goldman, N. (2001). A general empirical model of protein evolution derived from multiple protein families using a maximum-likelihood approach. Molecular Biology and Evolution 18, 691–699. https://doi.org/10.1093/oxfordjournals.molbev.a003851

8. Minh, B. Q., Hahn, M. W. and Lanfear, R. (2020). New methods to calculate concordance factors for phylogenomic datasets. Molecular Biology and Evolution 37, 2727–2733. https://doi.org/10.1093/molbev/msaa106
9. Transfer-bootstrap implementation and metric definition: https://pmc.ncbi.nlm.nih.gov/articles/PMC7141843/ . Cite the installed Booster implementation and original transfer-bootstrap work as indicated by its documentation.
10. IQ-TREE concordance factor documentation and recommended references: https://iqtree.github.io/doc/Concordance-Factor .
