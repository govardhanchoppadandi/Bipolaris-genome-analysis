# 06. Orthology and Gene Family Analysis

## Overview

This module organizes the computational workflows used for orthology inference, orthologous gene-family classification, comparative genomics, and genome organization analysis of *Bipolaris sorokiniana*.

Two complementary orthology analysis platforms are maintained in separate submodules: OrthoFinder and OrthoVenn3.

## Module structure

| Submodule | Description |
|---|---|
| 01_OrthoFinder | Orthogroup inference, gene-family classification, comparative analysis, and associated computational workflows |
| 02_OrthoVenn3 | Orthologous cluster analysis, computational modifications, collinearity, synteny, phylogenetic analysis, and publication visualization |

## OrthoVenn3

The OrthoVenn3 workflow was applied to 29 *Bipolaris sorokiniana* genome assemblies, including nine newly sequenced isolates.

The submodule contains project-specific computational modifications, parameter adjustments, workflow recovery scripts, visualization improvements, and publication plotting procedures.

The computational resources cover:

- Orthologous cluster identification and classification.
- Core, accessory, and genome-specific orthologous clusters.
- Exact species-membership and intersection processing.
- Scalable UpSet visualization.
- Protein interaction networks.
- Orthologous cluster relationships.
- MCScanX-based collinearity analysis.
- Whole-genome and representative-isolate macrosynteny.
- Microsynteny and conserved genomic neighborhoods.
- Single-copy ortholog phylogenetic reconstruction.
- R-based orthologous cluster visualization.

The modifications address dataset-specific computational and visualization requirements. They do not constitute a new orthology inference or synteny detection algorithm.

## OrthoFinder

The OrthoFinder submodule is reserved for the independently conducted orthogroup inference and comparative gene-family analysis workflows. Its computational scripts, configuration, supporting information, and results will be documented separately.

## Gene-family evolution

Gene-family expansion and contraction analysis is maintained separately under Module 07. Incomplete experimental CAFE5 workflows are excluded from this module.

## Reproducibility and software attribution

The submodules preserve computational scripts, project-specific parameters, documentation, and available validation information.

Original software developers retain credit for their respective methods and software. Third-party software and modified source files remain subject to their applicable licenses.

Project-specific paths, genome identifiers, reference assemblies, and plotting parameters should be adapted before applying these workflows to other datasets.
