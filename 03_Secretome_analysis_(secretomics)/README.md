# Secretome analysis (secretomics) of 29 *Bipolaris sorokiniana* proteomes

This directory documents the local SignalP 6, DeepTMHMM v1.0 and NetGPI 1.1 workflow used for the Bipolaris genome analysis. It contains reproducible wrappers and local patch generators, **not** the licensed software or its weights. The existing repository file `01_Signalp` is not overwritten; `01_SignalP_workflow/` contains the expanded, corrected workflow.

## 1. Workflow and reported progress

1. Validate the original protein FASTA files (uppercase; replace unsupported characters by X without changing protein length).
2. Predict eukaryotic signal peptides using SignalP fast mode. Extract full-length proteins assigned SP (Sec/SPI), without trimming the signal peptide.
3. Predict the topology of these SP-positive proteins using the five DeepTMHMM models.
4. Retain the SP and SP+TM classes separately and together for NetGPI. This keeps possible GPI-anchored proteins with a hydrophobic C-terminal region.
5. Submit one isolate at a time to NetGPI 1.1 with SHORT output. Validate IDs and lengths, and save separate full-length GPI and non-GPI FASTA files.
6. Downstream prediction using TargetP 2.0 and DeepLoc 2.1. Further topology/location filtering is necessary before reporting a final soluble classical secretome.

```text
29 proteomes
   │
SignalP 6 (euk, fast, bsize 32, format none)
   │ 28,745 SP-positive protein entries
DeepTMHMM v1.0 (5-model ensemble; original / locally optimized)
   ├── SP: 24,559
   ├── SP+TM: 3,210
   └── TM / GLOB / BETA excluded: 976
   │
NetGPI input: 27,769 protein entries (29 FASTA files)
   ├── GPI candidate proteins
   └── NonGPI candidate proteins → TargetP / DeepLoc
```

### Observed results from the run

| Step | Reported result |
|---|---:|
| SignalP isolates | 29/29 |
| SignalP-positive proteins | 28,745 |
| DeepTMHMM isolates | 29/29; zero failures |
| Original DeepTMHMM predictor | 4 isolates |
| Optimized DeepTMHMM predictor | 25 isolates |
| DeepTMHMM SP | 24,559 |
| DeepTMHMM SP+TM | 3,210 |
| Excluded before NetGPI | 976 |
| NetGPI input | 27,769 |
| First validated NetGPI isolate (Bipsor_BRIP10943a) | 990 input; 102 GPI; 888 NonGPI |

NetGPI batch completion was **not yet confirmed** at the time this package was prepared. Counts above are from the terminal reports; original FASTA and raw result files were not copied into the repository. Counts are protein entries across isolates, not nonredundant protein families. `Bipsor_ND90Pr` and `Bipsor_ND90Pr.ref` were retained as separate inputs; their identical prediction counts warrant a duplicate/reference check before genome-level comparative interpretation.

## 2. Repository contents

```text
03_Secretome_analysis_(secretomics)/
├── README.md
├── .gitignore
├── environment.yml
├── 01_SignalP_workflow/
│   ├── install_signalp.sh
│   ├── test_signalp.sh
│   ├── bipolaris_signalp.sh
│   └── signalp_fastas.py
├── 02_DeepTMHMM/
│   ├── install_deeptmhmm.sh
│   ├── create_optimized_predictor.py
│   ├── benchmark_deeptmhmm.sh
│   ├── run_bipolaris_deeptmhmm_clean_resume.sh
│   └── prepare_bipolaris_netgpi.py
├── 03_NetGPI/
│   └── run_bipolaris_netgpi.py
└── tests/
    ├── test_parsers.py
    └── VALIDATION.md
```

These are cleaned repository versions of the scripts used in the analyses. They retain the recorded prediction settings and filtering strategy while adding explicit validations and safer resume behavior. Historical console commands and key modifications are documented below. This archive does not reproduce the vendor source, the complete older Fusarium predictor, or the literal historical batch files byte-for-byte.

## 3. Software and data access

Obtain the software independently, according to the applicable terms and licences.

- **SignalP 6.0i fast**: [official download request](https://services.healthtech.dtu.dk/cgi-bin/sw_request?software=signalp&version=6.0&packageversion=6.0i&platform=fast). Original archive: `signalp-6.0i.fast.tar.gz`.
- **DeepTMHMM v1.0 Academic License**: [academic download request form supplied for this analysis](https://forms.cloud.microsoft/Pages/ResponsePage.aspx?id=rURVGECW5U69G3ew50KVeHoV9Bi7sdNBnLmAyRfuhiJUM1lRRVY0MExIMEU1V0UxN1ZDVkFFUzlVQi4u). Original archive: `DeepTMHMM-Academic-License-v1.0.zip`. The academic licence accompanies the downloaded package; do not redistribute the software or models unless permitted.
- **NetGPI 1.1**: [prediction service](https://services.healthtech.dtu.dk/services/NetGPI-1.1/) and [submission instructions](https://services.healthtech.dtu.dk/services/NetGPI-1.1/2-Instructions.php). The published limits are 5,000 sequences per job and 10,000 residues per sequence. Outputs are available for a limited time (the instructions specify 24 hours). Use sequential submissions, respect service terms/queue restrictions and get permission for automated use if required. The browser sends protein sequences to an external service: only submit data you are authorized to share.

Do not commit archives, weights, generated vendor-derived predictor modules, FASTA datasets, result/job URLs, screenshots or private credentials. Cite the corresponding software papers and versions in publications; consult the official pages for their recommended citations.

### Environment used in the actual analysis

Windows + WSL Ubuntu 24.04.4 LTS; Miniconda; `secretome` environment. CPU-only (CUDA unavailable on Pathology2); 4 WSL logical CPUs and approximately 11 GiB RAM at the recorded check.

| Package | Recorded version |
|---|---|
| Python | 3.9.23 |
| PyTorch | 1.13.1+cu117 |
| NumPy | 1.26.4 |
| Biopython | 1.85 |
| fair-esm | 0.4.0 |
| PeptideBuilder | 1.1.0 |
| h5py | 3.7.0 |
| future | 0.18.2 |
| tqdm | 4.64.1 |
| Matplotlib | 3.9.4 |
| Playwright/Chromium | Installed, exact version not captured |

The environment YAML is a convenience specification, not a byte-identical lock file; the PyTorch pip version uses a generic 1.13.1 requirement rather than the observed CUDA build suffix. On the existing computer, do not recreate the working environment. For an exact local record:

```bash
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate secretome
conda list --explicit > "$HOME/secretome_conda_backup.txt"
conda env export --no-builds > "$HOME/secretome_environment.yml"
python -m pip freeze > "$HOME/secretome_requirements.txt"
python -m pip check
```

Inspect environment exports for machine-specific paths or credentials before publishing. Use the install scripts below in a new setup; `conda env create -f environment.yml` is an alternative starting point but does not install the licensed SignalP package or models.

## 4. Directory paths and execution

The recorded WSL layout is:

```text
/mnt/d/Bipolaris_genomes/
├── ALL BIPOLARIS.sorakaina_proteins/   # 29 original .faa files
├── SignalP analysis/                  # signal_positive.faa per isolate
├── DeepTMHMM analysis/                # topology outputs per isolate
└── NetGPI analysis/                   # all prepared inputs and NetGPI results
```

Keep the spelling and spaces of these original paths. To execute from the Git checkout, enter this directory first:

```bash
cd "/path/to/Bipolaris-genome-analysis/03_Secretome_analysis_(secretomics)"
REPO="$PWD"
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate secretome
```

The scripts use those WSL paths by default. For a fresh installation without `secretome`, start with the SignalP install script instead, which creates the environment if missing. Bash workflow paths can be overridden via their documented environment variables; Python tools accept `--help`.

## 5. SignalP 6.0 installation and prediction

Place the licensed archive at the historical location or set `SIGNALP_ARCHIVE`.

```bash
bash "$REPO/01_SignalP_workflow/install_signalp.sh"
bash "$REPO/01_SignalP_workflow/test_signalp.sh"
```

The archive extracts into `~/software/signalp6_fast/signalp-6-package/`, not `~/software/signalp-6.0i/`. The installation initially failed because pip was run in the wrong directory. The installed `signalp/model_weights/` contained only a README; the actual `distilled_model_signalp6.pt` was found elsewhere in the extracted archive and copied into that directory. The installer performs that search. The archive was labelled 6.0i while the Python distribution reported 6.0+h and the result header SignalP-6.0; record the actual local version string for reproducibility.

The test produced SP for the first sequence (probability 0.958766; cleavage site 18–19) and OTHER for the second. The runtime warning about the module already being imported was nonfatal.

Run the complete workflow (one isolate at a time):

```bash
bash "$REPO/01_SignalP_workflow/bipolaris_signalp.sh"
```

Parameters: `--organism euk --mode fast --format none --bsize 32`. The script validates FASTA, makes a temporary cleaned copy, predicts, extracts full-length SP records, backs up previous results and creates `signalp.done` only after success. Original input FASTA files remain unchanged. Failed results are preserved. The completion marker records input size and mtime, not a cryptographic proteome fingerprint.

### Important correction and recovery (no repeated prediction required)

The original Fusarium-style extraction used `line.split()`, which interpreted the second word of descriptive protein headers as a prediction. For the Bipolaris descriptive headers this produced false empty output FASTAs even though SignalP had predicted SP proteins correctly. The corrected extraction reads the tab-separated columns and takes only the first token of the ID:

```python
fields = line.split("\t")
if len(fields) >= 2 and fields[1].strip() == "SP":
    sp_ids.add(fields[0].split()[0])
```

The repository helper also checks duplicate IDs and all prediction IDs against the FASTA. For **old completed runs**, stop the SignalP batch first, then audit and repair missing/incorrect files:

```bash
python "$REPO/01_SignalP_workflow/signalp_fastas.py" audit
python "$REPO/01_SignalP_workflow/signalp_fastas.py" audit --repair
bash "$REPO/01_SignalP_workflow/bipolaris_signalp.sh"
# Once all 29 are finished:
python "$REPO/01_SignalP_workflow/signalp_fastas.py" audit --require-complete
```

The audit regenerates FASTA from the original proteome and complete raw predictions after verifying the original input metadata, exact ID coverage and the corrected sequence alphabet. Existing FASTAs are backed up before replacement; raw predictions are not modified. The original run verified 17 completed isolates, recovered 3 and subsequently processed 9 pending isolates:

| Recovered isolate | Original incorrect count | Recovered SP entries |
|---|---:|---:|
| Bipsor_ND90Pr | 0 | 1,106 |
| Bipsor_ND90Pr.ref | 0 | 1,106 |
| Bipsor__Sacc.__Shoemaker | 0 | 1,017 |
| **Total** | **0** | **3,229** |

Per-isolate outputs: `signalp/prediction_results.txt`, other raw SignalP output, `signal_positive.faa`, `signalp.log`, `signalp.done` (plus separate validation and extraction logs in the repository edition).

## 6. DeepTMHMM installation, optimization and resume

Place the licensed ZIP at the historical location or set `DEEPTMHMM_ARCHIVE`.

```bash
bash "$REPO/02_DeepTMHMM/install_deeptmhmm.sh"
```

The installation directory is `~/software/DeepTMHMM/DeepTMHMM-Academic-License-v1.0/`. The vendor requirements include Python 3.8, Torch 1.5 and older dependencies; installing them all would risk changing the already working SignalP environment. The installer adds the additional dependencies listed above, retaining the existing core package versions. The archive includes three ESM files (`esm_model_args.pt`, `esm_model_alphabet.pt`, `esm_model_state_dict.pt`) and five `deeptmhmm_cv_0.model` through `deeptmhmm_cv_4.model` files. Verify these in the licensed package, not from this repository.

### Sample test and plotting fix

The original predictor rejects an existing output folder. Do not create its output path in advance. Matplotlib 3.9.4 no longer accepts the old `seaborn-whitegrid` style; the local installer preserves `predict_original.py` and changes the style name to `seaborn-v0_8-whitegrid` only.

```bash
cd "$HOME/software/DeepTMHMM/DeepTMHMM-Academic-License-v1.0"
STAMP=$(date +%Y%m%d_%H%M%S)
TEST_OUT="$HOME/deeptmhmm_test_$STAMP"
python -u predict.py --fasta sample.fasta --output-dir "$TEST_OUT"
cat "$TEST_OUT/predicted_topologies.3line"
cat "$TEST_OUT/TMRs.gff3"
```

Observed test: the 471-residue supplied sample produced seven transmembrane helices; exit status 0; runtime 48.09 seconds.

### Generate the locally optimized predictor

To avoid redistributing vendor-derived files, the repository includes the exact **approach** used on the Bipolaris machine: a patch generator applied to the local licensed `predict.py` and `utils.py`. It is not a copy of the older Fusarium implementation. It does not alter the original files.

```bash
python "$REPO/02_DeepTMHMM/create_optimized_predictor.py"
cd "$HOME/software/DeepTMHMM/DeepTMHMM-Academic-License-v1.0"
python -m py_compile predict_optimized.py utils_optimized.py
python predict_optimized.py --help
```

The changes applied in the Bipolaris adaptation were:
- switch import to `utils_optimized.py`;
- increase topology prediction chunk size from 1 to 4;
- share the loaded ESM embedding tensors across all five models within one batch, padding to the maximum sequence length, and clear the cache between batches;
- reuse nonempty sequence-hash embedding files within the output directory;
- retain original CPU threading and FASTA handling; preserve the Matplotlib fix.

The ESM embeddings for new sequences are still generated individually. No weights or ensemble selection rules are intentionally altered. The generated source remains local under its original licensing terms; the generator requires the observed source anchors and stops rather than guessing if the version differs.

### Benchmark (stop any production batch first)

```bash
bash "$REPO/02_DeepTMHMM/benchmark_deeptmhmm.sh"
```

Twenty proteins from `Bipsor_BRIP10943a/signal_positive.faa` were tested. Both `predicted_topologies.3line` and `TMRs.gff3` were byte-identical across the original and optimized tests. Observed benchmark times:

| Stage | Original | Optimized |
|---|---:|---:|
| ESM embeddings | 3m 42s | 3m 42s |
| Topology prediction | 17m 14s | 6m 59s |
| Total | 21m 19.832s | 11m 1.152s |

Measured speedup ~1.94× overall and ~2.47× for topology prediction. The old production batch was also running during the historical benchmark, so these are not controlled absolute performance measurements. The 20-protein agreement supports consistency but does not establish universal numerical equivalence.

### Production run / resume

Use the original predictor only if needed; use the optimized predictor after benchmarking.

```bash
# Optional single-isolate original test
PREDICTOR=predict.py MAX_FILES=1 bash "$REPO/02_DeepTMHMM/run_bipolaris_deeptmhmm_clean_resume.sh"
# Single pending isolate with the optimized predictor
PREDICTOR=predict_optimized.py MAX_FILES=1 bash "$REPO/02_DeepTMHMM/run_bipolaris_deeptmhmm_clean_resume.sh"
# Full run or resume
PREDICTOR=predict_optimized.py MAX_FILES=0 bash "$REPO/02_DeepTMHMM/run_bipolaris_deeptmhmm_clean_resume.sh"
```

Do not run original and optimized batches simultaneously. The lock path matches the historical batch. The validator requires full protein ID and sequence agreement plus topology lengths and nonempty GFF output; GFF coordinates are not independently cross-validated. The workflow skips already validated results, backs up partial output into `_incomplete/`, checks at least 5 GiB free before each new isolate, and preserves failed results. After validation, known generated intermediate files (embeddings, probabilities, plot, markdown) are deleted; unknown files are preserved and flagged. The disk-space check is a minimum, not a guarantee that large temporary outputs will fit.

The actual run completed four isolates with the original predictor and 25 with the optimized one; the latter batch ran about 17h 5m, with 29/29 completed and no failures. After the switch, incomplete LK93 results were backed up and its prediction restarted. No completed isolates were unnecessarily rerun. Both output files are retained per isolate: `predicted_topologies.3line` and `TMRs.gff3`. Batch and isolate logs are in `_batch_logs/`.

## 7. Prepare NetGPI inputs

```bash
python "$REPO/02_DeepTMHMM/prepare_bipolaris_netgpi.py"
```

Selection is exactly the recorded policy: SP + SP+TM. All full-length sequences are retrieved from SignalP-positive FASTA rather than trimming the N- or C-terminal regions. The script checks exact ID coverage and sequences against DeepTMHMM. It refuses to silently overwrite changed prepared inputs.

Outputs in each `NetGPI analysis/<isolate>/` directory:
- `SP_proteins.faa`
- `SP_TM_proteins.faa`
- `NetGPI_input.faa`
- Combined preparation table: `NetGPI_input_summary.tsv` at the NetGPI root.

Expected counts are 24,559 SP and 3,210 SP+TM = 27,769 input entries, excluding 976 of the 28,745 SignalP positives.

## 8. NetGPI 1.1 browser automation

Activate the existing environment; install Playwright and Chromium if missing:

```bash
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate secretome
python -m pip install playwright
python -m playwright install chromium
```

If Chromium system libraries are missing, follow Playwright's installation diagnostics for WSL. Visible Chromium requires a working GUI (e.g. WSLg); the wrapper also supports `--headless`. Verify availability and the official server's instructions before submitting. Never run competing batch processes. NetGPI job URLs and protein files are private workflow data; leave them off public GitHub.

### First run and resume

```bash
MAX_FILES=1 python -u "$REPO/03_NetGPI/run_bipolaris_netgpi.py"
# After checking the first new job completely:
MAX_FILES=0 python -u "$REPO/03_NetGPI/run_bipolaris_netgpi.py"
```

The wrapper discovers 29 `NetGPI_input.faa` files and validates the recorded total of 27,769 proteins. It uploads one isolate, selects SHORT (not LONG), submits the job, polls every 10 seconds without a fixed prediction waiting limit by default, downloads the plain-text prediction summary, validates exact IDs and lengths, writes GPI and NonGPI FASTAs and updates a consolidated TSV. It checks the official server limits without attempting to split a dataset silently. Website selectors depend on the live interface.

### Download bug and first-isolate recovery

The original script waited for Playwright's download event. NetGPI's Prediction summary link actually returned plain text, so that event timed out. A diagnostic reopened the saved job URL, read the link's HREF, and fetched it directly via the same browser context:

```python
href = link.get_attribute("href")
download_url = urljoin(page.url, href)
response = page.context.request.get(download_url, timeout=120000)
if not response.ok or not response.body().startswith(b"# NetGPI"):
    raise RuntimeError("Download did not return a NetGPI summary")
summary_path.write_bytes(response.body())
```

The first job's recovered response was HTTP 200, 39,420 bytes, with a `# NetGPI 1.1` header. No resubmission was needed. The parser treats `Not GPI-Anchored` and `GPI-Anchored` as exact distinct classes, rather than searching for the substring GPI-Anchored first. First isolate: 990 input, 102 GPI, 888 NonGPI; exact IDs and output sequences validated.

The repository wrapper checks for an existing final or `NetGPI_download_pending.txt` summary first. For an offline recovery/audit without network submissions, use:

```bash
python "$REPO/03_NetGPI/run_bipolaris_netgpi.py" --local-only
```

The online wrapper can also revisit a saved `NetGPI_job_url.txt` if no summary exists. This is an added resume safeguard, not a tested historical feature. If a saved job has expired, open the saved URL manually to verify, then archive the affected URL, pending summary, invalid final summary, FASTA outputs and digest before explicitly retrying. Do not blindly delete all results or resubmit a pending job. For already completed results that have no old fingerprint, validation checks IDs and sequence lengths; it cannot establish that sequences with the same IDs and lengths were never changed. Keep the original input FASTAs unchanged. New results are associated with an input SHA-256.

### Final outputs and interpretation

```text
NetGPI analysis/
├── NetGPI_input_summary.tsv
├── NetGPI_final_summary.tsv
└── Bipsor_BRIP10943a/
    ├── NetGPI_input.faa
    ├── SP_proteins.faa
    ├── SP_TM_proteins.faa
    ├── Bipsor_BRIP10943a_NetGPI_prediction_summary.txt
    ├── Bipsor_BRIP10943a_GPI.faa
    ├── Bipsor_BRIP10943a_nonGPI.faa
    └── NetGPI_job_url.txt
```

Requested consolidated table columns: `Genome, Secretome, GPI, NonGPI`. The label Secretome in this table means the combined **candidate** NetGPI input, not the final secretome. Validate the identity `Secretome = GPI + NonGPI` for every completed isolate. Pending rows remain marked Pending and the summary totals include only completed rows until all 29 are validated.

```bash
column -t -s $'\t' "/mnt/d/Bipolaris_genomes/NetGPI analysis/NetGPI_final_summary.tsv"
find "/mnt/d/Bipolaris_genomes/NetGPI analysis" -mindepth 2 -maxdepth 2 -name '*_nonGPI.faa' -type f | wc -l
```

The `*_nonGPI.faa` files are inputs for TargetP and DeepLoc. Non-GPI status does not exclude transmembrane helices: some retained SP+TM proteins can still contain TM regions. Apply the documented downstream topology and localization criteria before defining a final soluble secretome. Do not report future analyses as completed.

## 9. Reproducibility and implementation notes

The repository scripts have been consolidated from the terminal workflow: shared helpers replace inline repeated code; strict ID validation, model checks, explicit expected dataset totals, guarded cleanup, local-only NetGPI recovery and digest checks were added. Prediction parameters and selection policies are unchanged. They have not been executed end-to-end against the 29 local genomes in the repository packaging environment. Use the recorded successful system outputs as the historical record, and run the syntax/tests plus single-isolate checks before adopting new wrappers. Keep the actual local historical scripts and logs separately for provenance.

```bash
# From this directory with the secretome environment active:
for f in 01_SignalP_workflow/*.sh 02_DeepTMHMM/*.sh; do bash -n "$f" || break; done
python -m unittest discover -s tests -v
```

## 10. Add these files to the existing GitHub repository

Extract the archive at the root of your cloned `Bipolaris-genome-analysis` repository, merging the existing `03_Secretome_analysis_(secretomics)` directory. Preserve the earlier `01_Signalp` file. Review the diff before committing:

```bash
git status --short
git add -- '03_Secretome_analysis_(secretomics)'
git diff --cached --stat
git diff --cached --name-only
git commit -m "Document SignalP, optimized DeepTMHMM and NetGPI secretomics workflow"
git push origin main
```

The scripts and documentation are ready to review; no GitHub push is performed by the scripts.


### NetGPI timeout optimization

- Unlimited prediction waiting by default.
- Submission timeout increased to 120 seconds.
- Automatic navigation waiting disabled.
- Prediction status checked every 10 seconds.
- Completed results are validated and skipped.
- Optional finite waiting limit using NETGPI_MAX_WAIT_SECONDS.
- Browser connection and download timeouts retained.

These changes prevent premature termination of slow
NetGPI prediction jobs while preserving resume functionality.



<!-- DOWNSTREAM_SECRETOMICS_WORKFLOW -->

## DeepLoc 2.1, TargetP 2.0 and EffectorP 3.0

The secretomics workflow has been extended to localization,
signal peptide confirmation and fungal effector prediction.

### NetGPI completion

| Analysis | Protein entries |
|---|---:|
| NetGPI input | 27,769 |
| GPI-anchored | 2,650 |
| Non-GPI | 25,119 |
| Completed isolates | 29 |

### DeepLoc and TargetP

See [installation, standardization and execution instructions](04_TargetP_DeepLoc/README.md).

DeepLoc uses the Fast ESM1b model on CPU.
TargetP uses non-plant mode.
The optimized DeepLoc wrapper provides four-thread execution,
progress monitoring and cross-isolate prediction caching.

| Bipsor_BRIP10943a test | Protein entries |
|---|---:|
| Non-GPI input | 888 |
| DeepLoc extracellular | 785 |
| TargetP SP | 884 |
| Extracellular AND SP | 783 |

Across all isolates, 25,119 protein entries corresponded
to 5,922 unique preprocessed model input sequences,
allowing potential reuse of 76.42 percent of predictions.

The reconstructed local ESM1b checkpoint was operational,
but its exact equivalence to the official checkpoint
has not been independently established.

### EffectorP 3.0 fungal mode

See [EffectorP installation and batch instructions](05_EffectorP/README.md).

The input is Extracellular_TargetP_SP_final.faa
from each isolate.

Predictions are separated into apoplastic-only,
cytoplasmic-only, dual-localized and non-effectors.

Both downstream workflows retain full-length protein sequences
and preserve existing validated results.

Final production counts will be reported after all 29
isolates have completed and passed validation.

No licensed software, model weights, prediction caches or
protein datasets are distributed in this repository.
