# Bipolaris CAFE5 — gene-family size evolution
Mode: exploratory. Branch-time units: relative-root-height-1.

- 29 proteomes and 13,832 membership-audited orthogroups were checked against per-genome totals. Counts were reconstructed from actual gene membership. Original GeneCount discrepancies are retained separately.
- The verified 28-taxon WAG+FC+I+R3 RAxML-NG reference topology was used. ND90Pr.ref was omitted from the model because its concatenated sequence matches ND90Pr; copy-number differences remain documented. No merging, artificial terminal branch or independently inferred 29th CAFE taxon.
- Exploratory mode uses midpoint rooting and correlated-rate chronos smoothing (1), with root age fixed at 1. This is a sensitivity-dependent relative chronogram, NOT an absolute divergence-time estimate. In calibrated mode the supplied calibration and real-time units must be scientifically justified independently.
- Families absent on either side of the selected root were excluded under the ancestral-presence assumption. Families with more than 99 copies in any modeled genome were set aside to reduce numerical instability; all exclusions and original counts are retained. Constant families remain eligible. Unassigned proteins are not families.
- Base model: one shared birth/death rate, fitted lambda and Poisson root distribution; nominal family-level threshold 0.05. BH q-values are separate exploratory adjustments across reported families.
- Finite fitted score and positive lambda are necessary checks, not proof of optimizer convergence or biological adequacy. Examine CAFE log and test alternative roots, chronogram smoothing, count caps, annotation error model and rate heterogeneity before final biological claims. Earlier phylogeny had low support at some branches, very low gene concordance and formal bootstrap nonconvergence.
- Pies show inferred changes for modeled families, not counts of statistically significant branches. IDs are mapped to exact descendant clades using CAFE ASR labels. Tree x coordinates are linear in model time. Missing genome feature measurements must not be silently treated as zeros.
- No original biological input or Git repository was modified. This run is separate from earlier OrthoFinder analysis.
- References: https://github.com/hahnlab/CAFE5 and https://github.com/hahnlab/CAFE5/blob/master/docs/tutorial/tutorial.md
