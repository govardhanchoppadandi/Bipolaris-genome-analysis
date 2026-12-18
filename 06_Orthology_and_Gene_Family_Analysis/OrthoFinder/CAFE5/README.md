# CAFE5 Gene Family Evolution in Bipolaris

## Overview

This module documents the CAFE5 analysis conducted downstream
of the independent OrthoFinder comparative genomics workflow.

It contains original Bash, Python and R scripts, methodological
documentation, analytical settings and a summary of the recorded results.

## Dataset and analysis summary

| Parameter | Value |
|---|---:|
| Input genome assemblies/proteomes | 29 |
| Input proteins | 308,532 |
| Assigned proteins | 305,585 |
| Unassigned proteins | 2,947 |
| Audited orthogroups | 13,832 |
| Independently modeled taxa | 28 |
| Evaluated gene families | 9,081 |
| Excluded gene families | 4,751 |
| Internal tree nodes | 27 |
| Validated incoming branches | 54 |
| Estimated global lambda | 0.080491946784961 |
| Final negative log-likelihood | 61975.408547418 |
| Nominal significant families | 746 |
| BH-adjusted significant families | 522 |

## Computational workflow

1. Reconstruct gene-family counts from original OrthoFinder membership.
2. Validate protein assignments and orthogroup occupancy.
3. Compare reconstructed counts against the original GeneCount matrix.
4. Verify the selected maximum-likelihood reference tree.
5. Retain one representative of the identical ND90Pr alignment rows.
6. Perform midpoint rooting using phangorn.
7. Generate a relative ultrametric tree using ape chronos.
8. Validate topology, taxon identity and positive branch lengths.
9. Filter families according to root representation and copy number.
10. Fit the CAFE5 Base birth-death model.
11. Estimate the Poisson root-family distribution and global lambda.
12. Reconstruct ancestral gene-family counts and changes.
13. Calculate Benjamini-Hochberg adjusted family-level p-values.
14. Validate CAFE5 node identifiers against rooted descendant clades.
15. Generate publication figures using R.

## Reference phylogeny

The reference topology was obtained from the selected RAxML-NG
maximum-likelihood analysis of 4,997 single-copy orthogroups.

WAG+FC+I+R3 was selected using the minimum BIC among the 15 models
evaluated by MOOSE from an initial candidate space of 60 models.

The CAFE5 analysis preserved the 25 unrooted internal splits
of the selected 28-taxon reference tree.

## Treatment of ND90Pr and ND90Pr.ref

The original dataset contains 29 labelled proteomes.
ND90Pr and ND90Pr.ref possess identical concatenated alignment rows.

ND90Pr was retained as the representative modeled taxon.
Their full gene-family copy-number profiles were audited separately
and were not merged or assumed to be identical.

The revised figure displays all 29 names, while retaining only
28 independently fitted terminal taxa. No additional CAFE estimate
was assigned to ND90Pr.ref.

## Tree preparation and scientific rationale

Midpoint rooting was used as an exploratory rooting convention
because an independently justified biological root was unavailable.

The rooted tree was converted into an ultrametric chronogram
using ape chronos with a correlated-rate model, smoothing
parameter of 1 and relative root age of 1.

All branch lengths were checked for positivity, and the
original unrooted topology was preserved.

The resulting time scale is relative and is not an absolute
estimate of divergence time.

## Gene-family filtering

Families were retained when they were represented on both sides
of the selected root and contained no more than 99 copies in
any modeled taxon.

The root-spanning restriction reflects the assumed ancestral
presence of families. The maximum copy-number threshold was
used to avoid potential numerical instability.

A total of 9,081 families were retained and 4,751 were excluded.
All excluded families were recorded as absent on one or both
root sides.

## CAFE5 model selection and parameters

The Base model was used as a baseline single-rate birth-death
model for estimating gene-family expansion and contraction.

CAFE5 estimated lambda automatically rather than using a
manually fixed rate.

The executed command followed this configuration:

    cafe5 -i INPUT -t TREE -o OUTPUT -p -P 0.05 -c 4

The Poisson root distribution was estimated empirically.
The fitted global lambda was 0.080491946784961.

The final negative log-likelihood was 61975.408547418.

The Base model was not selected through a formal comparison
with Gamma or multiple-rate alternatives.

## Multiple testing

CAFE5 evaluated all 9,081 submitted families.

A total of 746 families were flagged as nominally significant.
Benjamini-Hochberg adjustment across evaluated families
identified 522 families at an adjusted threshold of 0.05.

These are family-level results and do not establish statistical
significance for individual branches.

## Ancestral reconstruction and visualization

CAFE5 ancestral-state reconstruction was used to estimate
gene-family changes along the tree.

CAFE5 node identifiers were mapped using rooted descendant
clades rather than assuming equivalence with R node numbers.

All 54 incoming branches passed mapping validation.
The root was not assigned an incoming-branch change.

The revised R visualization preserves the tree topology,
relative branch-time distances and reconstructed change counts.
All 29 genome names are displayed with the duplicate-reference
status explicitly documented.

## Quality control and limitations

- Original protein membership counts matched the GeneCount audit.
- Original reference topology was preserved.
- All submitted families were evaluated.
- The fitted likelihood was finite.
- All 54 CAFE5 incoming branches were validated.
- Formal bootstrap convergence was not reached in the parent
  phylogenomic analysis.
- Biological rooting and absolute divergence times remain unresolved.
- Alternative dating assumptions, error models and rate
  heterogeneity require separate evaluation.
- The initial post-analysis likelihood parser was corrected
  to accommodate the installed CAFE5 output format.
  CAFE5 itself was not rerun during recovery.

## Repository contents

- scripts/: original analysis, validation and plotting code.
- docs/: recorded methods, parameters and software documentation.
- SHA256SUMS: checksum manifest for the uploaded files.

This is a code and methodology release. Full analysis outputs,
gene-family matrices, generated figures and superseded figure
exports are maintained separately on the analysis machine.

## Software attribution

- CAFE5: https://github.com/hahnlab/CAFE5
- CAFE5 publication: https://doi.org/10.1093/bioinformatics/btaa1022
- OrthoFinder: https://github.com/davidemms/OrthoFinder
- ape: https://cran.r-project.org/package=ape
- phangorn: https://cran.r-project.org/package=phangorn

Original software remains attributable to its developers.
