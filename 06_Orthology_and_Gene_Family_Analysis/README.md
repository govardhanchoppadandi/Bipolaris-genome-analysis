# Orthology and Gene Family Analysis

## Overview

This module documents the computational workflows used
for orthology identification, comparative gene-family
analysis, and comparative genomics of Bipolaris species.

Two complementary orthology platforms are organized
within this module:

- OrthoVenn3
- OrthoFinder

## OrthoVenn3

The OrthoVenn3 component contains project-specific
computational modifications, workflow recovery scripts,
visualization improvements, and publication plotting
scripts developed for comparative analysis of 29
Bipolaris sorokiniana genome assemblies.

The computational workflow includes:

- Orthologous cluster identification
- Core, accessory, and genome-specific cluster analysis
- Exact species-membership analysis
- Scalable UpSet visualization
- Protein interaction network analysis
- Orthologous cluster relationship analysis
- MCScanX collinearity analysis
- Macrosynteny and microsynteny visualization
- Single-copy ortholog phylogenetic reconstruction
- Publication-quality R and Python visualization

### Dataset summary

| Parameter | Count |
|---|---:|
| Genome assemblies | 29 |
| Newly sequenced isolates | 9 |
| Input proteins | 308,532 |
| Orthologous clusters | 14,045 |
| Core clusters | 6,386 |
| Shared accessory clusters | 7,600 |
| Genome-specific clusters | 59 |
| Single-copy clusters | 5,376 |
| Observed exact intersections | 1,794 |
| Collinearity comparisons including self | 435 |

### Computational modifications

Project-specific modifications address genome and
scaffold display limits, sparse intersection processing,
exact species identification, workflow recovery,
collinearity processing, and visualization scalability.

Separate R and Python scripts support publication
figures, including orthologous cluster flower diagrams,
macrosynteny, and microsynteny plots.

The flower diagram provides a schematic representation
of orthologous cluster distribution rather than an
exact 29-set Venn diagram.

Detailed documentation: [OrthoVenn3](OrthoVenn3/README.md)

## OrthoFinder

The independent OrthoFinder workflow documents comparative genomics
and phylogenomic analysis of 29 Bipolaris proteomes.

The workflow includes:

- Orthogroup identification and membership validation
- Core and accessory pan-proteome analysis
- FAMSA alignment and trimAl filtering
- Concatenated phylogenomic reconstruction
- MOOSE substitution-model selection
- Adaptive maximum-likelihood tree inference
- 1,000 conventional bootstrap replicates
- FBP, TBE, SH-aLRT and EBG branch support
- Gene concordance analysis
- Gene duplication analysis
- Quality control and reproducibility documentation

Detailed documentation: [OrthoFinder](OrthoFinder/README.md)

## Gene-family evolution

CAFE5 gene-family evolutionary modeling is maintained within
the OrthoFinder module, independently of OrthoVenn3.

Detailed documentation: [CAFE5](OrthoFinder/CAFE5/README.md).

## Software attribution

OrthoVenn3, OrthoFinder, MCScanX, and other third-party
software remain attributable to their respective
developers and original publications.

Project-specific modifications and visualization
scripts are documented separately from the original
software implementations.

