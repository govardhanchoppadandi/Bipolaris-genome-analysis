# 04 — antiSMASH biosynthetic gene cluster analysis

Reproducible genome-mining workflow for the 29 *Bipolaris sorokiniana* genome assemblies in the Bipolaris-genome-analysis project.

## Scope and analysis status (23 December 2026)

- 29 genomic nucleotide FASTA files and 29 full nine-column GFF3 annotations were matched. All 29 pairs passed structural validation (contig identifiers, CDS presence and coordinate checks).
- Two pilot runs completed successfully, using the same biological analysis options as the previous Fusarium workflow: Bipsor_BS112 (AUGUSTUS; 44 min 38 s, four threads) and Bipsor_ND90Pr (NCBI; 49 min 49 s, two threads).
- The remaining batch was launched. Completion of the remaining 27 genomes has not been established.
- The packaged scripts are standardized versions of the commands used during the analysis, not verbatim copies of terminal history. Results-extraction scripts are new and require verification against real 8.0.4 outputs before publication.

## Inputs

Use genomic DNA FASTA, not protein FASTA. Full annotations are from NCBI or AUGUSTUS; the latter includes predictions from AUGUSTUS 3.5.0 using the bipolaris_nd90pr_v2 model (confirmed for BS112). Preserve the original annotation files. The five-column synteny files named .gff3 are **not** antiSMASH-compatible.

The exact filename pairs are in [config/genome_mapping.tsv](config/genome_mapping.tsv). Paths in the mapping are relative to the separate FASTA and GFF directories defined in [config/project.env](config/project.env). This handles spaces, parentheses and the ND90Pr.ref / ND90Pr_ref naming difference.

## Software and installation

Tested on Linux under WSL2, Intel i5-13420H, 4 logical processors visible to WSL, 12 GB configured RAM and 24 GB configured swap. Micromamba 2.10.0 and antiSMASH 8.0.4 were installed via conda-forge and Bioconda.

See [docs/installation.md](docs/installation.md) for the complete installation, database manifest and download recovery. Do not reinstall if the existing environment works.

## Run

From this module directory in Bash:

```bash
export MAMBA_ROOT_PREFIX="$HOME/micromamba"
eval "$("$HOME/bin/micromamba" shell hook -s bash)"
micromamba activate antismash

bash scripts/01_check_fasta_gff_pairs.sh
bash scripts/06_record_environment.sh

# Pilot runs (already completed on the study machine; skipped if verified):
bash scripts/02_run_antismash_all.sh Bipsor_BS112 Bipsor_ND90Pr

# All genomes, sequentially; verified existing results are skipped.
set -o pipefail
bash scripts/02_run_antismash_all.sh

bash scripts/03_check_antismash_results.sh
```

Do not start a second batch while an existing batch is running. Preserve the original logs; the skip criteria use successful exits and output files. If interrupted, rerun the same batch command after confirming no earlier antiSMASH process is active.

## Biological parameters

```bash
antismash --taxon fungi --genefinding-gff3 "$GFF" \
  --cb-knownclusters --cb-general --cb-subclusters --cc-mibig \
  --cpus "$CPUS" --verbose --output-dir "$OUT" "$FASTA"
```

The options above are arguments to antiSMASH, not independent shell commands. Installed 8.0.4 defaults: relaxed detection, fungal cutoff multiplier 1.0, fungal neighbourhood multiplier 1.5, no rule restriction, 10 displayed ClusterBlast matches and minimum homology scale 0.0. No custom genus-specific database was used. Whole-genome HMMER, CASSIS, and other optional analyses were explored but omitted from the final workflow.

## Results and summary

Results are saved under the configured BASE/results/<genome> with individual logs. After the batch stops, generate a status table and extract results:

```bash
python -m pip install -r requirements-summary.txt
bash scripts/03_check_antismash_results.sh
python scripts/04_collect_antismash_results.py /mnt/d/Bipolaris_genomes/antismash
python scripts/05_make_summary_tables.py /mnt/d/Bipolaris_genomes/antismash
```

The workbook contains Summary, All_Regions, Known_Structures, High_Confidence, Medium_Low, Extraction_Status and individual genome sheets. Headers are plain, frozen and filterable. Hybrid categories overlap. A missing or failed genome has missing statistics, not zero regions. The collector preserves raw KnownClusterBlast ranking data in a separate TSV; numerical similarities are copied only if an explicitly named percentage field is found. Cross-check the raw rankings, HTML overview and individual region reports; do not substitute confidence for numerical percentages or ClusterCompare scores. No targeted effector analysis is represented as an antiSMASH result.

## Interpretation and reproducibility

antiSMASH predicts regions and searches reference databases across taxa. The input organism is determined by the FASTA and annotation; fungal mode does not restrict reference matches to Bipolaris. A low-confidence known-cluster match is not proof of a particular compound. Assembly fragmentation and NCBI/AUGUSTUS annotation differences can affect region counts and comparisons.

Preserve the complete HTML/JSON/GenBank results, logs, actual software environment and input provenance in an archival location. Only small verified summary tables and documentation should be committed to GitHub. Record assembly accessions and annotation versions from original sources, not guessed filenames.

See [docs/troubleshooting.md](docs/troubleshooting.md), [docs/installation.md](docs/installation.md) and [docs/workflow.md](docs/workflow.md).

## References

- antiSMASH documentation: https://docs.antismash.secondarymetabolites.org/
- Installation: https://docs.antismash.secondarymetabolites.org/install/
- ClusterBlast: https://docs.antismash.secondarymetabolites.org/modules/clusterblast/
- Output overview: https://docs.antismash.secondarymetabolites.org/understanding_output/overview/
- antiSMASH source and releases: https://github.com/antismash/antismash
- MIBiG: https://mibig.secondarymetabolites.org/

Cite the antiSMASH 8 publication and the database releases in the final manuscript. Software and third-party datasets retain their respective licenses. This module does not redistribute them or impose a new license on the parent repository.
