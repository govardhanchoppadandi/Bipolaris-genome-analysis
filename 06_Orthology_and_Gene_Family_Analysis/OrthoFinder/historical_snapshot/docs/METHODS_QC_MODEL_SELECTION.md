# Bipolaris29 comparative genomics and phylogenomics
## Analysis methods, quality control, model selection and reproducibility

**Evidence snapshot:** 17 December 2026, based on the researcher-supplied terminal logs, archived code inventory and interim analysis outputs. The underlying WSL project was not directly accessed. This document distinguishes observed results from suggested validation. It is a technical supplement to the Git repository, not a certificate of biological validity.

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
| Branch support | Conventional Felsenstein bootstrap, transfer bootstrap, SH-aLRT and EBG, with separate interpretation of each metric. | Interim 100 and 163 conventional trees did not pass autoMRE convergence; final 1,000-tree convergence has not been demonstrated by supplied logs. |
| Comparative genomics | Audit orthogroups, calculate presence/absence and copy-number matrices, pan-proteome categories, shared groups and accumulation curves; inspect duplication tables. | Preserve definitions, denominators, membership checks and full tables. Avoid equating orthogroups, proteins and duplication events. |
| Publication and reproducibility | Final figure scripts, reference tree, support results, tables, script archive, versions, SHA-256 manifest. | The preliminary 28-script archive passed SHA-256/ZIP verification; final master completion, final support outputs and plot generation need confirmation. |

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

Review the actual membership checks and identifiers in these saved scripts; original code bodies have not been inspected in this documentation task.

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

The automated trimming procedure attempts to remove unreliable alignment regions. The gap-threshold fallbacks are less restrictive alternatives used to retain otherwise unusable loci. They must be documented explicitly, and the retained loci checked again rather than assumed safe.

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

## 7. Branch support, bootstrap quality control and unresolved completion

The conventional bootstrap target is 1,000 replicate trees, organized as 20 sequential batches of 50, using the same nonredundant alignment and selected model with distinct recorded seeds. The exact historical command for batch 020 was:

```bash
raxml-ng --bootstrap --msa "$MSA" --model WAG+FC+I+R3 \
    --bs-trees 50 --bs-metric fbp --bs-write-msa off \
    --threads 4 --workers 1 --seed 820180 \
    --prefix "$OUT/08_phylogenomics/01_bootstrap_batches/Bootstrap_020"
```

The command requests conventional bootstrap, not ultrafast bootstrap or SH-aLRT. Logs for some batches reported replicate-MSA outputs despite the off setting; verify actual disk contents and avoid uploading large intermediate MSAs. Preserve the seeds and exact original commands. Do not rerun any active batch or replace the output prefix.

### What each metric means

| Metric | Interpretation and limitation |
|---|---|
| FBP | Frequency of the reference bipartition in nonparametric replicate trees (typically percentage). |
| TBE | Transfer bootstrap expectation, a branch support measure using near matches between splits and the reference. Here raw TBE was 0–1 while FBP was 0–100; convert TBE to percent only for a clearly labelled comparison. |
| SH-aLRT | Local approximate likelihood-based branch support with 1,000 SH-aLRT resamples in the separately completed run; not equivalent to 1,000 independently inferred conventional bootstrap trees. |
| EBG | Machine-learning-based prediction of bootstrap support; it is not a count of conventional bootstrap replicates. |
| gCF | Proportion of decisive gene trees supporting a reference split, if gene trees and concordance analysis are generated and validated. gCF is not another bootstrap percentage. |

### Interim and pending evidence

- The original 100-tree conventional bootstrap convergence log explicitly stated it had not converged.
- 163 trees were recovered from three validated 50-tree batches and 13 complete Newick trees in an interrupted batch. They were checked for expected taxa. The autoMRE convergence test still reported nonconvergence at a 0.03 cutoff.
- Interim 163-tree FBP: minimum 49%, maximum 100%, mean 90.32%.
- Interim TBE: minimum ~0.491, maximum 1.000, mean ~0.904.
- SH-aLRT: minimum 96%, maximum 100%, mean 99.76%; reported with 1,000 SH-aLRT replicates.
- EBG: minimum 11%, maximum 100%, mean 64.96%.
- 25 unrooted reference splits matched across the compared support files. These metrics can differ even on the same tree; the high SH-aLRT values do not erase uncertainty in the conventional support.
- The 17 December archive reported 950/1,000 conventional bootstrap trees from 19 completed batch markers. The final batch was in progress in the last supplied analysis log. **Final completion, final conventional bootstrap convergence, final FBP/TBE mapping, gCF and final master validation are not confirmed here.** Neither a marker nor a count guarantees convergence.

After completion, validate 20 × 50 trees, matched sets of 28 distinct taxa, independent batch seeds and file hashes, then map support values onto the exact Run04 reference tree and compare splits. Read the actual convergence verdict, not simply a shell exit status. If 1,000 trees do not pass convergence, disclose this and evaluate whether additional replicates or reporting of uncertainty is appropriate.

**Archived code:** `run_all_pending.sh`, `run_fast_phylogenomics.sh`, `compare_fast_support.py`, `validate_tree_file.py`. The master pipeline may write additional scripts at later stages; recollect after it finishes.

Do not claim a final rooted evolutionary direction from an unrooted ML tree. Outgroup choice and rooting procedure need independent justification before interpretation.

## 8. Comparative genomics and publication figures

The later membership-audited pan-proteome summary was:

| Category | Orthogroups | Assigned proteins |
|---|---:|---:|
| Core | 6,314 | 187,046 |
| Soft core | 1,712 | 48,559 |
| Shell | 3,046 | 62,451 |
| Cloud | 2,702 | 7,361 |
| Isolate-specific | 58 | 168 |
| Total | 13,832 | 305,585 |

The 2,947 unassigned proteins are a separate count; they must not silently be treated as orthogroups. The five reported categories sum to the assigned proteins and verified orthogroup counts. Retrieve the exact occupancy cutoffs from `comparative_genomics.py` and document them instead of assuming thresholds from a different pangenome package.

Presence/absence, pairwise shared orthogroups and copy-count matrices describe comparative gene-family content. Accumulation curves based on 1,000 permutations describe the variation in observed family discovery/conservation when genomes are added in different orders; the reported percentile bands represent the distribution across permutations, not an independently sampled population confidence interval. Record the exact random seed from the archived script.

The duplication table reported 4,853 OrthoFinder events, 2,316 with support >= 0.98; 2,316 also had support >= 1.0. This support value is the software's duplication support statistic, not ML branch bootstrap confidence. Do not call every cross-product of genes descended from a duplication an independent event. For a Circos-style plot, count and label gene-pair links distinctly from duplication events, and state if links are sampled or if plotted positions are gene indices rather than chromosome coordinates. Genome-coordinate synteny cannot be inferred from arbitrary gene order. The presence of a duplication event does not demonstrate gene-family expansion through a statistical model without a separate analysis.

Recommended compact figure set:
1. Reference phylogenomic tree with explicitly labelled support metric and duplicate-label handling.
2. Core/accessory pan-proteome categories and accumulation curves.
3. Shared orthogroup distribution across 29 genomes.
4. Gene duplication distribution/Circos visualization with explicit support thresholds, mapping and definitions.

`generate_publication_figures.py` is collected. Earlier plotting was deferred in an environment without matplotlib. Actual final images and reproducibility of plotting still need verification.

## 9. Repository evidence and source-code quality

The preliminary collector reported 28 original source scripts, no missing expected names and no skipped candidates. This verifies the collector's expected list, not that every command ever typed was saved. The inventory contained no original OrthoFinder launch script; the historical launch is recorded above. The completed MOOSE command was recovered from logs. Some original scripts contain absolute WSL paths and will require separate portable versions for other systems; preserve the exact original scripts and their hashes.

### What to submit

- README with study scope, input-data availability, versioned workflow and execution order.
- This methods/QC document and the actual saved scripts under original_scripts.
- Exact original command lines, software versions and environment package/build inventories from the Ubuntu installation; environment snapshots made under Windows do not establish WSL versions.
- Audited membership summaries, locus-exclusion summary, model-fit table/log/JSON, preliminary/adaptive likelihood and RF matrices, and final support/convergence reports when available.
- Input accession and isolate metadata with assembly/annotation provenance, input hashes and clear terms of data access.
- Source checksum manifest and a clear record of when the analysis snapshot was taken.

### Code checks (appropriate in Ubuntu, without launching analyses)

```bash
cd /path/to/reviewed/repository
sha256sum -c SHA256SUMS

# Parse shell scripts without executing them
find original_scripts -type f -name '*.sh' -print0 |
  while IFS= read -r -d '' f; do
    bash -n "$f" || exit 1
  done
```

A shell/Python syntax check does not establish runtime success. Keep original scripts as historical evidence, create portable copies separately (configurable paths, input checks, deterministic seeds, documented dependencies) and use a small smoke test before claiming reproducibility. Review all files for secrets, private identifiers and data restrictions before publishing. Add this new document and the evidence-check script to the final repository and regenerate the repository manifest so the newly added files are covered; do not overwrite the old snapshot or its manifest without preserving it.

### Suggested publication methodology (draft; amend after final evidence)

Protein orthology relationships among 29 labelled Bipolaris genome assemblies were inferred using OrthoFinder with DIAMOND, FAMSA and FastTree. Orthogroup membership was independently audited, and 4,997 orthogroups containing a single verified representative from every genome were retained for phylogenomic analysis. Existing quality-checked alignments were recovered and missing alignments generated using FAMSA, followed by trimAl trimming and validated concatenation. The concatenated alignment comprised 2,449,502 amino-acid sites. One redundant sequence matching ND90Pr and two fully undetermined columns were excluded from the model-testing dataset, resulting in 28 nonredundant taxa and 2,449,500 effective sites. Preliminary ML phylogenies were inferred in RAxML-NG 2.0.3 from six independent starting trees under LG+G4. The highest-likelihood preliminary topology was used for BIC-based model selection with the integrated MOOSE procedure, considering the LG, WAG and JTT matrices and alternative rate-heterogeneity configurations. WAG+FC+I+R3 was selected as the lowest-BIC model among 15 evaluated candidates. Four adaptive ML searches were subsequently conducted under this model with branch lengths and model parameters optimized, and the highest-likelihood tree was retained. The effect of alignment QC filtering was assessed by unrooted RF comparison. Conventional bootstrap support was targeted at 1,000 replicate trees [insert the final validated replicate count and convergence outcome], with additional support metrics calculated and reported separately. Comparative gene-family analyses retained all 29 proteome labels and were based on audited orthogroup membership.

Do not remove bracketed completion text or claim the final procedure completed until the actual logs confirm it.

## 10. References and documentation

These sources support software/method descriptions. All study-specific numerical results above are from supplied analysis logs, not from the literature.

1. Emms, D. M. and Kelly, S. (2019). OrthoFinder: phylogenetic orthology inference for comparative genomics. Genome Biology 20, 238. https://doi.org/10.1186/s13059-019-1832-y
2. OrthoFinder v3 methods and documentation: https://doi.org/10.1038/s41592-026-03126-6 ; https://orthofinder.github.io/OrthoFinder/tutorials/advanced-usage/ . Confirm which version was used.
3. Deorowicz, S., Debudaj-Grabysz, A. and Gudyś, A. (2016). FAMSA: Fast and accurate multiple sequence alignment of huge protein families. Scientific Reports 6, 33964. https://doi.org/10.1038/srep33964
4. Capella-Gutiérrez, S., Silla-Martínez, J. M. and Gabaldón, T. (2009). trimAl: a tool for automated alignment trimming in large-scale phylogenetic analyses. Bioinformatics 25, 1972–1973. https://doi.org/10.1093/bioinformatics/btp348
5. Kozlov, A. M. et al. (2019). RAxML-NG: a fast, scalable and user-friendly tool for maximum likelihood phylogenetic inference. Bioinformatics 35, 4453–4455. https://doi.org/10.1093/bioinformatics/btz305
6. Kozlov, A. M. et al. (2026). RAxML-NG 2: Automatic model selection, novel tree search heuristics, and fast branch support metrics. bioRxiv preprint (not peer-reviewed in the retrieved version). https://doi.org/10.64898/2026.09.09.750097 ; software https://codeberg.org/amkozlov/raxml-ng . Use the citation indicated by the installed version if a newer peer-reviewed article is available.
7. Whelan, S. and Goldman, N. (2001). A general empirical model of protein evolution derived from multiple protein families using a maximum-likelihood approach. Molecular Biology and Evolution 18, 691–699. https://doi.org/10.1093/oxfordjournals.molbev.a003851
