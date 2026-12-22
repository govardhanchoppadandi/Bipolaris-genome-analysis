# EffectorP 3.0 fungal-mode prediction

## Input

The input consists only of the full-length non-GPI proteins that
satisfy the DeepLoc Extracellular AND TargetP SP criteria.

    /mnt/d/Bipolaris_genomes/TargetP and DeepLoc analysis/<isolate>/Extracellular_TargetP_SP_final.faa

## Software

- EffectorP 3.0.0-beta
- Fungal mode
- Python 3.9.23
- WEKA 3.8.4
- Java OpenJDK 21.0.13.1 (recorded local installation)

Official source:

https://github.com/JanaSperschneider/EffectorP-3.0

Install the software independently. The repository does not contain
the supplied classifier models or WEKA distribution.

## Installation check

    bash setup_effectorp.sh

The local help command confirmed the availability of -f, -o, -E
and -N. Successful help output is not a full prediction test.

## Prediction command

    python EffectorP.py -i INPUT.faa -f -o RESULTS.tsv

The batch script parses the prediction table and reconstructs
category-specific FASTAs from the original full-length sequences.

## Complete batch

From this repository directory:

    source "$HOME/miniconda3/etc/profile.d/conda.sh"
    conda activate secretome

    WAIT_FOR_INPUTS=1 \
    python -u run_bipolaris_effectorp.py

The intended batch contains all 29 isolates.

The waiting option allows the script to wait for upstream inputs
to be completed before starting the full prediction batch.

Prediction subprocesses have no fixed runtime time limit in the
documented workflow.

The single-isolate standardization procedure uses Bipsor_BRIP10943a
with 783 extracellular AND SP-positive non-GPI protein entries.
Only report EffectorP results as completed after inspecting the
actual validated output.

## Categories

- Cytoplasmic-only effector
- Apoplastic-only effector
- Dual apoplastic/cytoplasmic effector
- Non-effector

Dual predictions are counted separately, preventing double counting
when calculating the total number of predicted effectors.

## Outputs

    /mnt/d/Bipolaris_genomes/EffectorP analysis/

Per-isolate files:

- EffectorP_fungal_results.tsv
- EffectorP_all_effectors.faa
- EffectorP_cytoplasmic_effectors.faa
- EffectorP_apoplastic_effectors.faa
- EffectorP_dual_apoplastic_cytoplasmic_effectors.faa
- EffectorP_non_effectors.faa
- EffectorP_summary.txt

Consolidated statistics:

    EffectorP_final_summary.tsv

All effectors = cytoplasmic-only + apoplastic-only + dual.

Input proteins = all effectors + non-effectors.

EffectorP classifications are computational predictions and do not
constitute experimental confirmation of effector function.
