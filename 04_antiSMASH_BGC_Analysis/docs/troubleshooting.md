# Troubleshooting record

| Observed issue | Resolution |
|---|---|
| conda/antismash command not found | Installed Micromamba and activated the antiSMASH environment. |
| --taxon or --cc-custom-dbs command not found | Arguments must follow the antiSMASH command; no custom database used. |
| MITE database missing after package installation | Run download-antismash-databases before preparation; package does not bundle all databases. |
| Pfam SHA256 mismatch after interrupted downloads | Resume the download with wget -c and verify the official archive checksum; never bypass validation. |
| Pfam archive missing after successful preparation | Extracted HMM and .h3 indexes present; prerequisite test passed. |
| 0 FASTA files | Initial folder contained .faa proteins. Correct input folder is ALL BIPOLARIS GENOMES. |
| 0 CDS features in cleaned GFF3 | Those were five-column synteny coordinate tables. Recovered full annotations from Orthoven3/gff3. Do not fabricate CDS from gene spans. |
| AUGUSTUS reports zero mRNA features | Its transcript features use the label transcript. BS112 parsed successfully without changing annotation. |
| MEME 5.5.9 incompatible with CASSIS | MEME/FIMO 4.11.2 confirmed in pilot logs. CASSIS ultimately left disabled. |
| Slow full-HMMER/CASSIS run | Interrupted exploratory run; preserved incomplete files; restarted with previous Fusarium methodology. |
| Eight requested CPUs but four visible | WSL processor allocation was four; use nproc, not a larger requested number. |
| Low-confidence reference matches from other fungal taxa | Reference databases span taxa. Report as predicted similarity, not confirmed compound production. |

## Pfam download recovery, only if prerequisite check fails

In the activated environment:

```bash
DB="$(python -c 'import antismash; print(antismash.__path__[0])')/databases/pfam/35.0"
mkdir -p "$DB"
cd "$DB"
wget -c --tries=0 --retry-connrefused --waitretry=10 --timeout=60 \
  https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam35.0/Pfam-A.hmm.gz
printf '%s  %s\n' 48ec2d1123c84046b00279eae1fb3d5be1b578e6221453f329d16954c89d0d35 Pfam-A.hmm.gz | sha256sum -c && download-antismash-databases
```

If checksum fails again, investigate the connection or file integrity; do not proceed. If the database has already been extracted and indexed, the compressed archive need not be present. Never delete correctly prepared database files.
