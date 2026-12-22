# Secretome and effector prediction workflow

## Overview

This repository provides a computational workflow for predicting
candidate classical secretomes and fungal effector proteins from
annotated fungal proteomes.

The pipeline integrates SignalP, DeepTMHMM, NetGPI, DeepLoc,
TargetP and EffectorP.

It includes software installation instructions, local prediction
scripts, optimization wrappers, output validation, resume
functionality and downstream FASTA extraction.

Although developed for Bipolaris genome analysis, the workflow
can be adapted to other fungal proteomes by configuring the input
paths, output directories and expected dataset checks.

## 1. Analysis workflow

```mermaid
flowchart TD
    A["Input protein FASTA files"]
    B["FASTA validation"]
    C["SignalP 6.0"]
    D["Signal peptide-positive proteins"]
    E["DeepTMHMM"]
    F["SP proteins"]
    G["SP+TM proteins"]
    X["Excluded topology classes"]
    H["Combined candidate proteins"]
    I["NetGPI 1.1"]
    J["GPI-anchored proteins"]
    K["Non-GPI proteins"]
    L["DeepLoc 2.1"]
    M["TargetP 2.0"]
    N["Merge predictions by protein ID"]
    O["Extracellular AND SP filter"]
    P["Other proteins retained separately"]
    Q["Filtered candidate secretome FASTA"]
    R["EffectorP 3.0 fungal mode"]
    S["Apoplastic-only effectors"]
    T["Cytoplasmic-only effectors"]
    U["Dual-localized effectors"]
    V["Non-effectors"]

    A --> B --> C --> D --> E

    E --> F
    E --> G
    E --> X

    F --> H
    G --> H

    H --> I

    I --> J
    I --> K

    K --> L
    K --> M

    L --> N
    M --> N

    N --> O
    N --> P

    O --> Q --> R

    R --> S
    R --> T
    R --> U
    R --> V

    classDef input fill:#e8efff,stroke:#4169a1,color:#152b48
    classDef prediction fill:#e5f4e9,stroke:#36824d,color:#193b23
    classDef output fill:#fff0d6,stroke:#b98628,color:#50380e
    classDef excluded fill:#eeeeee,stroke:#888888,color:#333333

    class A,B input
    class C,E,I,L,M,R prediction
    class J,Q,S,T,U,V output
    class X,P excluded
```

## 2. Software and prediction settings

| Software | Version | Configuration | Purpose |
|---|---|---|---|
| SignalP | 6.0 | Eukaryotic, Fast | Signal peptide prediction |
| DeepTMHMM | 1.0 | Five-model ensemble | Protein topology prediction |
| NetGPI | 1.1 | SHORT output | GPI-anchor prediction |
| DeepLoc | 2.1 | Fast ESM1b, CPU | Subcellular localization |
| TargetP | 2.0 | Non-plant mode | Targeting peptide prediction |
| EffectorP | 3.0-beta | Fungal mode | Effector classification |

Obtain the predictor packages and model files independently
from their official providers under the applicable licences.

## 3. Repository organization

```text
03_Secretome_analysis_(secretomics)/
├── README.md
├── environment.yml
├── .gitignore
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
├── 04_TargetP_DeepLoc/
│   ├── README.md
│   ├── install_deeploc_targetp.sh
│   ├── deeploc21_constraints.txt
│   ├── prepare_local_esm_checkpoint.py
│   ├── deeploc2_optimized.py
│   └── run_bipolaris_deeploc_targetp.py
├── 05_EffectorP/
│   ├── README.md
│   ├── setup_effectorp.sh
│   └── run_bipolaris_effectorp.py
└── tests/
```

## 4. Input data and project configuration

Provide one protein FASTA file per genome or isolate.

Requirements:

- Amino acid sequences in FASTA format.
- Unique protein identifiers within each input FASTA.
- Consistent isolate names across analysis stages.
- Original full-length protein sequences.
- Sufficient disk space for intermediate predictions.

The scripts use the original project's WSL paths as defaults.
For another dataset, review and configure the input paths,
output paths, software installation directories and expected
file and sequence-total validation settings before execution.

Where environment variable overrides are available, use them.
Otherwise, update the relevant configuration constants in
the scripts.

Expected dataset totals should be derived from the new
validated input files rather than simply disabling validation.

Example project organization:

```text
Project_directory/
├── Input_proteomes/
├── SignalP analysis/
├── DeepTMHMM analysis/
├── NetGPI analysis/
├── TargetP and DeepLoc analysis/
└── EffectorP analysis/
```

## 5. Software environment

The workflow was developed under Linux/WSL using Miniconda.

The main secretome environment is used for SignalP,
DeepTMHMM, NetGPI automation and EffectorP.

DeepLoc uses a separate environment to avoid dependency
conflicts with the existing secretome software.

Enter the repository workflow directory:

```bash
cd "/path/to/Bipolaris-genome-analysis/03_Secretome_analysis_(secretomics)"

REPO="$PWD"

source "$HOME/miniconda3/etc/profile.d/conda.sh"

conda activate secretome
```

Adjust the Conda installation path for your system.

For a new environment, use the installation scripts and
environment specification after reviewing their requirements.

Do not reinstall an already functioning production environment.

## 6. SignalP 6.0

### Installation and testing

Obtain the licensed SignalP Fast-model package.

```bash
bash "$REPO/01_SignalP_workflow/install_signalp.sh"

bash "$REPO/01_SignalP_workflow/test_signalp.sh"
```

### Prediction

```bash
bash "$REPO/01_SignalP_workflow/bipolaris_signalp.sh"
```

Prediction parameters:

- Organism: eukaryotic.
- Model: Fast.
- Output format: none.
- Batch size: 32.

Validate the prediction table and extract proteins classified as SP.

Use the tab-delimited prediction columns rather than splitting
descriptive identifiers on arbitrary whitespace.

Retain complete protein sequences without removing their
signal peptides.

Primary output:

```text
signal_positive.faa
```

Audit existing predictions and repair incorrect FASTA extraction
without repeating valid SignalP predictions where possible:

```bash
python "$REPO/01_SignalP_workflow/signalp_fastas.py" audit

python "$REPO/01_SignalP_workflow/signalp_fastas.py" audit --repair
```

## 7. DeepTMHMM topology prediction

### Installation

Obtain the academic DeepTMHMM package and its required models.

```bash
bash "$REPO/02_DeepTMHMM/install_deeptmhmm.sh"
```

### Local optimization

The repository includes a patch generator for the locally
installed DeepTMHMM predictor.

It shares ESM embeddings across the topology models and
uses a larger topology prediction batch without intentionally
altering the model weights or classification rules.

```bash
python "$REPO/02_DeepTMHMM/create_optimized_predictor.py"

bash "$REPO/02_DeepTMHMM/benchmark_deeptmhmm.sh"
```

Benchmark the original and optimized predictors before
using the optimized version for production.

### Single-isolate test

```bash
PREDICTOR=predict_optimized.py MAX_FILES=1 \
bash "$REPO/02_DeepTMHMM/run_bipolaris_deeptmhmm_clean_resume.sh"
```

### Full batch prediction

```bash
PREDICTOR=predict_optimized.py MAX_FILES=0 \
bash "$REPO/02_DeepTMHMM/run_bipolaris_deeptmhmm_clean_resume.sh"
```

MAX_FILES=0 removes the isolate test limit.

The primary outputs are:

- predicted_topologies.3line
- TMRs.gff3

### Topology selection

Retain the SP and SP+TM classes for the subsequent
GPI-anchor prediction stage.

The SP+TM class is retained because some proteins with
hydrophobic terminal regions may be GPI-anchored.

Other topology classes are excluded from this branch
of the workflow.

## 8. NetGPI GPI-anchor prediction

### Prepare input FASTAs

```bash
python "$REPO/02_DeepTMHMM/prepare_bipolaris_netgpi.py"
```

The preparation script validates protein identity,
recovers full-length sequences and generates:

- SP_proteins.faa
- SP_TM_proteins.faa
- NetGPI_input.faa

### Browser automation setup

NetGPI is an external prediction service.

Review the official service restrictions and obtain
permission for automated submissions where required.
Only submit protein sequences that you are authorized
to share with the service.

```bash
python -m pip install playwright

python -m playwright install chromium
```

### Standardization and production

```bash
MAX_FILES=1 \
python -u "$REPO/03_NetGPI/run_bipolaris_netgpi.py"

MAX_FILES=0 \
python -u "$REPO/03_NetGPI/run_bipolaris_netgpi.py"
```

Prediction settings:

- SHORT output.
- Sequential submissions.
- Direct retrieval of the prediction summary.
- Protein ID and sequence-length validation.
- Unlimited prediction waiting by default.
- Submission and network timeouts retained.
- Resume using existing validated results.

Each isolate is separated into GPI and non-GPI FASTAs.

Primary downstream FASTA:

```text
<isolate>_nonGPI.faa
```

Consolidated statistics:

```text
NetGPI_final_summary.tsv
```

Existing results can be audited without submitting new jobs:

```bash
python "$REPO/03_NetGPI/run_bipolaris_netgpi.py" --local-only
```

## 9. DeepLoc 2.1 and TargetP 2.0

Both programs receive full-length non-GPI protein FASTAs.

Detailed documentation:

[DeepLoc and TargetP installation and execution](04_TargetP_DeepLoc/README.md)

### Software setup

```bash
bash "$REPO/04_TargetP_DeepLoc/install_deeploc_targetp.sh"
```

The separate DeepLoc environment uses constrained dependencies
and a CPU-compatible PyTorch installation.

### DeepLoc optimization

The optimized wrapper provides:

- Four-thread CPU execution.
- Prediction progress monitoring.
- Sequence-based prediction caching.
- Reuse of compatible cached predictions across isolates.
- Model and software fingerprinting.
- Original DeepLoc prediction function calls.

Use the official ESM1b checkpoint whenever possible.

An optional script documents recovery of a local ESM
checkpoint from existing DeepTMHMM model files.

Such reuse must comply with the applicable licence.
Exact equivalence between the reconstructed checkpoint
and the official checkpoint has not been independently
established.

If using the documented recovered checkpoint, configure
TORCH_HOME to its local cache directory.

### Single-isolate standardization

```bash
conda activate deeploc21_recovered

export OMP_NUM_THREADS=4
export MKL_NUM_THREADS=4

DEEPLOC_EXE="$REPO/04_TargetP_DeepLoc/deeploc2_optimized.py" \
MAX_FILES=1 \
python -u "$REPO/04_TargetP_DeepLoc/run_bipolaris_deeploc_targetp.py"
```

Use the stock deeploc2 executable initially if the official
model files have not yet been downloaded into the cache.

### Complete prediction batch

```bash
DEEPLOC_EXE="$REPO/04_TargetP_DeepLoc/deeploc2_optimized.py" \
MAX_FILES=0 \
python -u "$REPO/04_TargetP_DeepLoc/run_bipolaris_deeploc_targetp.py"
```

### Prediction settings

DeepLoc:

```bash
deeploc2 -f INPUT.faa -o OUTPUT -m Fast -d cpu
```

TargetP:

```bash
targetp -fasta INPUT.faa -format short -org non-pl \
-prefix ISOLATE -verbose=false
```

### Final localization filtering

Merge DeepLoc and TargetP predictions by exact protein ID.

Retain proteins satisfying both criteria:

- DeepLoc localization includes Extracellular.
- TargetP prediction is SP.

Proteins are extracted from the original full-length
non-GPI FASTA.

### Outputs

| File | Description |
|---|---|
| DeepLoc_TargetP_combined.csv | Combined localization predictions |
| Extracellular_TargetP_SP_final.csv | Filtered prediction table |
| Extracellular_TargetP_SP_final.faa | Filtered candidate secretome |
| Extracellular_TargetP_SP_final_ids.txt | Selected protein IDs |
| NonExtracellular.faa | Proteins without extracellular prediction |
| NonExtracellular_TargetP_SP.faa | Non-extracellular SP subset |
| DeepLoc_TargetP_summary.tsv | Consolidated statistics |

The extracellular AND SP FASTA forms the main
input for EffectorP.

## 10. EffectorP 3.0 fungal-mode prediction

Detailed documentation:

[EffectorP installation and execution](05_EffectorP/README.md)

### Installation

Obtain EffectorP 3.0 and its bundled WEKA distribution.

Python and a compatible Java installation are required.

```bash
conda activate secretome

bash "$REPO/05_EffectorP/setup_effectorp.sh"
```

### Standardization

Verify the fungal-mode options and test the installation
using the supplied sample FASTA before running production.

Use the EffectorP help command to confirm the available flags.

```bash
python EffectorP.py -h

python EffectorP.py -i INPUT.faa -f -o RESULTS.tsv
```

The test command is executed from the locally installed
EffectorP software directory.

### Input selection

Use only the filtered candidate secretome FASTA:

```text
Extracellular_TargetP_SP_final.faa
```

### Complete batch

```bash
WAIT_FOR_INPUTS=1 \
python -u "$REPO/05_EffectorP/run_bipolaris_effectorp.py"
```

The batch can wait for validated upstream localization
outputs before beginning effector prediction.

### Classification

Predictions are divided into mutually exclusive categories:

- Apoplastic-only effectors.
- Cytoplasmic-only effectors.
- Dual apoplastic/cytoplasmic effectors.
- Non-effectors.

The combined effector FASTA includes all predicted
effector categories without counting dual predictions twice.

### Outputs

| File | Description |
|---|---|
| EffectorP_fungal_results.tsv | Complete classification table |
| EffectorP_all_effectors.faa | Combined effector candidates |
| EffectorP_apoplastic_effectors.faa | Apoplastic-only candidates |
| EffectorP_cytoplasmic_effectors.faa | Cytoplasmic-only candidates |
| EffectorP_dual_apoplastic_cytoplasmic_effectors.faa | Dual candidates |
| EffectorP_non_effectors.faa | Predicted non-effectors |
| EffectorP_summary.txt | Individual isolate summary |
| EffectorP_final_summary.tsv | Consolidated statistics |

## 11. Validation and resume functionality

The workflow includes validation procedures for:

- FASTA identifiers and sequence integrity.
- Prediction table completeness.
- Expected input and output file presence.
- Protein ID correspondence between analysis stages.
- Input fingerprints where implemented.
- Category-specific FASTA extraction.
- Consolidated result summaries.

Run one test isolate before starting a complete batch.

Existing validated outputs should be reused.
Incomplete outputs should be inspected or preserved before
restarting a failed analysis.

Monitor the analysis logs and avoid running competing
instances of the same prediction batch.

## 12. Runtime management

The local downstream prediction workflow does not impose
a fixed maximum prediction runtime.

NetGPI supports unlimited prediction waiting by default,
while retaining browser connection and download timeouts.

An optional finite NetGPI waiting limit can be configured
with NETGPI_MAX_WAIT_SECONDS.

## 13. Interpretation and limitations

This workflow produces computationally predicted
secretome and effector candidates.

GPI-negative classification does not by itself establish
the absence of transmembrane regions.

Because SP+TM proteins are retained during GPI screening,
additional topology and membrane-association filtering
may be required if the research objective is a strictly
soluble extracellular secretome.

DeepLoc extracellular localization and EffectorP
cytoplasmic effector classification address different
prediction questions and should be interpreted accordingly.

Effector prediction does not constitute experimental
confirmation of secretion, localization or virulence function.

## 14. Reproducibility and licensing

Record the software versions, model versions, execution
environment, parameter settings and filtering rules for
each new dataset.

Retain original FASTA files and raw prediction outputs
throughout the analysis.

No licensed software, model checkpoints, prediction caches,
private protein datasets or authentication credentials
should be committed to this repository.

Cite the original publications for all prediction software
used in the analysis.
