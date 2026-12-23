# Installation and database provenance

## Actual setup

The source archive antismash-8.0.4.tar.gz was downloaded separately but was not used for the final installation. The large Miniconda installer was abandoned in favor of Micromamba 2.10.0 (about 7 MB download). The Bioconda antiSMASH 8.0.4 package was installed using:

```bash
mkdir -p ~/bin
curl -L https://micro.mamba.pm/api/micromamba/linux-64/latest -o ~/micromamba.tar.bz2
tar -xjf ~/micromamba.tar.bz2 -C "$HOME" bin/micromamba
export MAMBA_ROOT_PREFIX="$HOME/micromamba"
eval "$("$HOME/bin/micromamba" shell hook -s bash)"
micromamba --version
micromamba create -n antismash -c conda-forge -c bioconda --strict-channel-priority antismash=8.0.4 -y
micromamba activate antismash
antismash --version
download-antismash-databases
antismash --prepare-data
antismash --taxon fungi --cb-knownclusters --cb-general --cb-subclusters --cc-mibig --check-prereqs
```

The versioned installer script is a reusable alternative for new environments. Keep data inside Linux where possible and check physical host storage as well as WSL disk usage. Do not redownload an already prepared database.

## Database download manifest from installed download_databases.py

| Resource | Release | Official download |
|---|---|---|
| Pfam | 35.0 | https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam35.0/Pfam-A.hmm.gz |
| ClusterBlast | 4.0 | https://dl.secondarymetabolites.org/releases/clusterblast/clusterblast_4.0.tar.xz |
| KnownClusterBlast | 4.0 | https://dl.secondarymetabolites.org/releases/knownclusterblast/kcb_4.0.tar.xz |
| MIBiG ClusterCompare | 4.0 | https://dl.secondarymetabolites.org/releases/clustercompare/cc_mibig_4.0.tar.xz |
| CompaRiPPson ASDB | 4.0 | https://dl.secondarymetabolites.org/releases/comparippson/asdb_4.0.tar.xz |
| CompaRiPPson MIBiG | 4.0 | https://dl.secondarymetabolites.org/releases/comparippson/mibig_4.0.tar.xz |
| MITE | 1.3 | https://dl.secondarymetabolites.org/releases/mite/mite_1.3.tar.xz |
| ResFams | version not independently recorded | https://dl.secondarymetabolites.org/releases/resfams/Resfams.hmm.gz |
| TIGRFAM | version not independently recorded | https://dl.secondarymetabolites.org/releases/tigrfam/TIGRFam.hmm.gz |
| Stachelhaus signatures | 1.1 | https://dl.secondarymetabolites.org/releases/stachelhaus/1.1/signatures.tsv.xz |
| NRPS SVM | 2.0 | https://dl.secondarymetabolites.org/releases/nrps_svm/2.0/models.tar.xz |
| transATor | 2023.02.23 | https://dl.secondarymetabolites.org/releases/transATor/transATor_2023.02.23.tar.xz |

The downloader also retrieves antismash.js and builds required indexes. Successful pre-building and fungal prerequisite checks were observed. The extracted Pfam files occupied 3.2 GB including indexes.

## Observed pilot executables

antiSMASH 8.0.4; DIAMOND 2.2.8; HMMER 3.4; hmmpfam2 2.3.2; Prodigal 2.6.3; BLAST+ 2.17.0+; MEME/FIMO 4.11.2 (installed during optional CASSIS testing); FastTree (version not logged); Python 3.11 (installation). The full environment export must be captured from the actual study machine using scripts/06_record_environment.sh. environment.yml is an installation recipe, not a lockfile.

MEME 5.5.9 was initially installed but was incompatible with CASSIS, which required 4.11.2. The final pilots did not enable CASSIS. Do not install MEME solely for the final four-comparison workflow.
