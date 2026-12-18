# Recorded analysis commands (reconstructed command notes)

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
orthofinder -f "$PROJECT/InputProteomes" \
  -o "$PROJECT/OrthoFinder_Fresh_Run" \
  -t 4 -a 1 -M msa -S diamond -A famsa -T fasttree -I 1.2
```

If reproducing this analysis, use a new output directory rather than the
existing completed OrthoFinder result. Input proteomes are not included.

## MOOSE model testing (RAxML-NG 2.0.3)

```bash
raxml-ng --moose --msa "$MSA" --data-type AA --tree "$TREE" \
  --moose-options 'criterion=BIC/substitution-models=LG,WAG,JTT/rhas=E,I,G,I+G,R,I+R/freerate-categories=2-4' \
  --threads 4 --workers 1 --seed 12345 \
  --prefix "$RAX/07_Model_Comparison/04_MOOSE_2026/Bipolaris_MOOSE"
```

Reported selected model: WAG+FC+I+R3 (heuristic model selection, 15 evaluated
from an initial 60 candidates); BIC 20358324.054072.

## Selected-model search (first adaptive run)

```bash
raxml-ng --search --msa "$MSA" --model WAG+FC+I+R3 --tree "$TREE" \
  --opt-topology adaptive --opt-model on --opt-branches on --lh-epsilon 0.1 \
  --threads 4 --workers 1 --seed 12345 \
  --prefix "$RAX/09_Adaptive_ML_WAG/Bipolaris28_Adaptive_ML_Run01"
```

Use the archived scripts for the other searches, likelihood ranking and
validation. The reported best selected-model tree was Run04
(LogLikelihood -10178480.327950).

## Conventional bootstrap (example: actual batch 020)

```bash
raxml-ng --bootstrap --msa "$MSA" --model WAG+FC+I+R3 \
  --bs-trees 50 --bs-metric fbp --bs-write-msa off \
  --threads 4 --workers 1 --seed 820180 \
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
raxml-ng --bsconverge --bs-trees "$BS" --bs-cutoff 0.03 --seed 900001 \
  --threads 4 --prefix "$FAST/02_convergence/Recovered163"
raxml-ng --support --tree "$REF" --bs-trees "$BS" --bs-metric fbp \
  --threads 4 --prefix "$FAST/03_support/Bipolaris_FBP163"
raxml-ng --support --tree "$REF" --bs-trees "$BS" --bs-metric tbe \
  --threads 4 --prefix "$FAST/03_support/Bipolaris_TBE163"
```

The 163-tree convergence test did not converge. It is only an interim
analysis, not evidence for completed or converged 1000-replicate bootstrapping.
