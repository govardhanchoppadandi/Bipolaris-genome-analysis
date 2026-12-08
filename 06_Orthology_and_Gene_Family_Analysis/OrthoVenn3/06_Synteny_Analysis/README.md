# Macrosynteny and Microsynteny Analysis

## Overview

This module contains the original Python scripts developed
for comparative genome organization and publication-quality
synteny visualization of 29 Bipolaris sorokiniana genome
assemblies using OrthoVenn3 and MCScanX results.

## Dataset

| Parameter | Value |
|---|---|
| Organism | Bipolaris sorokiniana |
| Genome assemblies | 29 |
| Newly sequenced isolates | 9 |
| Reference | Bipsor_ND90Pr_ref |
| Annotated coordinate records | 308,532 |
| Collinearity comparisons including self | 435 |
| Reference-based comparisons | 28 |
| Microsynteny flanking genes | 10 on each side |

## Computational scripts

| Script | Function |
|---|---|
| match_synteny_assemblies.py | Assembly identifier matching |
| plot_synteny.py | Pairwise macrosynteny and gene-level microsynteny |
| plot_all29_linear.py | Linear macrosynteny of all 29 genomes |
| plot_representative_linear.py | Reference and nine study isolates |
| run_synteny_analysis.sh | Consolidated plotting workflow |

The original Python scripts are available in
[Publication_Plotting](Publication_Plotting/).

## Input requirements

The workflow uses existing OrthoVenn3 results:

    result/TASK_ID/format_gff/
    result/TASK_ID/mcscanx/
    work/TASK_ID/orthagogue/out.all.abc.I15

Formatted coordinate files contain five tab-separated columns:

1. Scaffold identifier
2. Gene or protein identifier
3. Start coordinate
4. End coordinate
5. Strand

MCScanX collinear block files provide the anchor pairs
and block orientation used for plotting.

## Reference-based macrosynteny parameters

| Parameter | Value |
|---|---|
| Forward collinearity | #3288BD |
| Reverse collinearity | #D6604D |
| Scaffold track | #34495E |
| Ribbon transparency | 0.30 |
| Artificial display gap | 30,000 bp |
| Scaffold label threshold | 1,000,000 bp |
| Pairwise figure size | 16 x 4.5 inches |
| Combined panel layout | 7 x 4 |
| Combined figure size | 20 x 19 inches |

Scaffold extents in the reference-based script are
calculated from maximum annotated gene coordinates.

These extents should not be interpreted as complete
assembly lengths. Display gaps are graphical only.

## All-genome linear macrosynteny

The all-genome visualization includes 29 genome tracks,
with the reference genome positioned at the top.

Scaffold organization uses reference-associated
collinear anchor information.

Adjacent genome ribbons are derived from the corresponding
MCScanX comparisons.

Genome display order does not represent phylogenetic order.

## Representative isolate macrosynteny

The selected genome order is:

1. Bipsor_ND90Pr_ref
2. Black
3. DDK_1025
4. HD_3091
5. HI_1538
6. KO_5803
7. MP_1261
8. RAJ_3705
9. RAJ_3972
10. SEED_28

## Microsynteny

The microsynteny workflow displays local gene organization
around a selected reference gene.

Default settings:

- Ten upstream genes.
- Ten downstream genes.
- Gene midpoint as coordinate origin.
- Target-gene strand normalization.
- Directional gene arrows.
- Focal gene color: #E69F00.
- Unresolved anchor color: #D5D9DE.
- Reference neighbourhood palette: Matplotlib tab20.

When no target gene is specified, a single-copy core
reference gene is selected using collinear anchor support.

Genomes with missing or ambiguous focal anchors are
reported separately.

## Software requirements

Python 3, Matplotlib and NumPy.

    python3 -m pip install -r requirements.txt

These are baseline dependencies, not a version-locked
software environment.

## Execution

The original scripts retain study-specific paths,
task identifiers and genome names.

Review these settings before using another dataset
or computing environment.

### Complete workflow

    bash run_synteny_analysis.sh all

### Reference-based macrosynteny

    bash run_synteny_analysis.sh macro

### Gene-level microsynteny

    bash run_synteny_analysis.sh micro

### All 29 genomes linear macrosynteny

    bash run_synteny_analysis.sh all29

### Representative isolate macrosynteny

    bash run_synteny_analysis.sh representative

### Custom focal gene

    python3 Publication_Plotting/plot_synteny.py \
        --mode micro \
        --gene REFERENCE_GENE_ID \
        --flank 10

### Background execution

    nohup nice -n 19 \
        bash run_synteny_analysis.sh all \
        > synteny_workflow.log 2>&1 \
        < /dev/null &

## Publication outputs

- PDF vector figures.
- SVG vector figures.
- PNG raster figures.
- TIFF raster figures.
- Collinear block tables.
- Gene neighbourhood tables.
- Unresolved anchor reports.

The reference-based plotting script generates PNG
at 300 dpi and TIFF at 600 dpi.

## Reproducibility and limitations

The original Python plotting scripts are preserved.

The consolidated shell workflow was assembled after
the original analysis and has not been execution-tested.

Running it may overwrite existing figures, tables and logs.

The workflow requires existing OrthoVenn3 and MCScanX
results and does not repeat orthology inference.

The original assembly matching script is retained
as a separate preparation utility.

CAFE5 and OrthoFinder integration are not included.

## Software attribution

OrthoVenn3, MCScanX, Python and Matplotlib remain
attributable to their respective developers and
original publications.

