#!/usr/bin/env python3

import os
import csv
from pathlib import Path
from collections import Counter
from datetime import datetime

RES = Path(os.environ["RES"])
WORK = Path(os.environ["WORK"])

SCO = RES / "Single_Copy_Orthologue_Sequences"
MSA = RES / "MultipleSequenceAlignments"
WD = RES / "WorkingDirectory"

STATS = WORK / "08_statistics"
CHECK = WORK / "10_checkpoints"

REPORT = STATS / "SingleCopy_MSA_Audit.tsv"
SUMMARY = STATS / "SingleCopy_MSA_Audit_Summary.txt"
DONE = CHECK / "CHUNK11C_COMPLETE.txt"

DONE.unlink(missing_ok=True)

def read_fasta(path):

    records = []

    if not path.is_file():
        return records

    header = None
    seq = []

    with path.open() as handle:

        for line in handle:

            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                if header is not None:
                    records.append(
                        (header, "".join(seq).upper())
                    )

                header = line[1:].split()[0]
                seq = []

            else:

                if header is None:
                    raise ValueError(f"Invalid FASTA: {path}")

                seq.append(line)

    if header is not None:
        records.append(
            (header, "".join(seq).upper())
        )

    return records


print("=" * 65)
print("BIPOLARIS 29 — SINGLE-COPY ALIGNMENT AUDIT")
print("=" * 65)
print("Started:", datetime.now())

# Load authoritative taxon names.

taxa = []

for line in (WD / "SpeciesIDs.txt").read_text().splitlines():

    if line.strip():

        idx, filename = line.split(":", 1)

        taxa.append(Path(filename.strip()).stem)

assert len(taxa) == 29
assert len(set(taxa)) == 29

# Account for periods converted to underscores
# in exported alignment headers.

aliases = {}

for taxon in taxa:

    for alias in {taxon, taxon.replace(".", "_")}:

        if alias in aliases and aliases[alias] != taxon:
            raise ValueError(f"Ambiguous taxon alias: {alias}")

        aliases[alias] = taxon

prefixes = sorted(aliases, key=len, reverse=True)

def identify_taxon(header):

    for prefix in prefixes:

        if header.startswith(prefix + "_"):

            return aliases[prefix]

    return None


# Load original single-copy orthogroup list.

listed = [
    line.strip()
    for line in (
        RES / "Orthogroups/Orthogroups_SingleCopyOrthologues.txt"
    ).read_text().splitlines()
    if line.strip()
]

orthogroups = sorted(set(listed))

print("Taxa:", len(taxa))
print("Listed records:", len(listed))
print("Unique orthogroups:", len(orthogroups))

assert len(orthogroups) == 5000

# Load gene count table.

gene_counts = {}

with (
    RES / "Orthogroups/Orthogroups.GeneCount.tsv"
).open() as handle:

    reader = csv.DictReader(handle, delimiter="\t")

    for row in reader:

        gene_counts[row["Orthogroup"]] = [
            int(row[taxon])
            for taxon in taxa
        ]

strict_single = {
    og for og, counts in gene_counts.items()
    if all(n == 1 for n in counts)
}

core = {
    og for og, counts in gene_counts.items()
    if all(n >= 1 for n in counts)
}

print("Total table orthogroups:", len(gene_counts))
print("Core orthogroups:", len(core))
print("Strict single-copy orthogroups:", len(strict_single))

# Start alignment audit.

status_counts = Counter()
msa_counts = Counter()
internal_counts = Counter()
original_counts = Counter()

candidates = []
flagged = []

temp = REPORT.with_suffix(".tsv.tmp")

with temp.open("w", newline="") as handle:

    writer = csv.writer(handle, delimiter="\t")

    writer.writerow([
        "Orthogroup",
        "Original_Sequences",
        "Exported_MSA_Sequences",
        "Internal_MSA_Sequences",
        "Table_SingleCopy",
        "Unique_Taxa",
        "Missing_Taxa",
        "Duplicate_Taxa",
        "Unknown_Headers",
        "Equal_Length",
        "Alignment_Length",
        "Gap_Percent",
        "Ungapped_Sequence_Match",
        "Status"
    ])

    for i, og in enumerate(orthogroups, 1):

        original = read_fasta(SCO / f"{og}.fa")

        aligned = read_fasta(MSA / f"{og}.fa")

        internal = read_fasta(
            WD / "Alignments_ids" / f"{og}.fa"
        )

        original_counts[len(original)] += 1
        msa_counts[len(aligned)] += 1
        internal_counts[len(internal)] += 1

        observed = Counter()
        unknown = []

        for header, seq in aligned:

            taxon = identify_taxon(header)

            if taxon is None:
                unknown.append(header)
            else:
                observed[taxon] += 1

        missing = sorted(set(taxa) - set(observed))

        duplicates = sorted(
            f"{taxon}:{count}"
            for taxon, count in observed.items()
            if count > 1
        )

        lengths = {len(seq) for _, seq in aligned}

        equal_length = (
            len(lengths) == 1
            and min(lengths, default=0) > 0
        )

        aln_length = (
            next(iter(lengths))
            if equal_length else 0
        )

        total_chars = sum(
            len(seq) for _, seq in aligned
        )

        total_gaps = sum(
            seq.count("-") for _, seq in aligned
        )

        gap_percent = (
            100 * total_gaps / total_chars
            if total_chars else 0
        )

        original_seqs = Counter(
            seq.replace("-", "")
            for _, seq in original
        )

        aligned_seqs = Counter(
            seq.replace("-", "")
            for _, seq in aligned
        )

        sequence_match = (
            bool(original)
            and original_seqs == aligned_seqs
        )

        reasons = []

        if len(original) != 29:
            reasons.append("ORIGINAL_COUNT")

        if len(aligned) != 29:
            reasons.append("MSA_COUNT")

        if og not in strict_single:
            reasons.append("TABLE_NOT_SINGLE_COPY")

        if not equal_length:
            reasons.append("UNEQUAL_LENGTH")

        if missing:
            reasons.append("MISSING_TAXA")

        if duplicates:
            reasons.append("DUPLICATE_TAXA")

        if unknown:
            reasons.append("UNKNOWN_HEADERS")

        if not sequence_match:
            reasons.append("SEQUENCE_DIFFERENCE")

        if any(
            not seq.replace("-", "")
            for _, seq in original + aligned
        ):
            reasons.append("EMPTY_SEQUENCE")

        if reasons:

            status = ";".join(reasons)

            flagged.append(og)

            status_counts.update(reasons)

        else:

            status = "CANDIDATE"

            candidates.append(og)

        writer.writerow([
            og,
            len(original),
            len(aligned),
            len(internal),
            og in strict_single,
            len(observed),
            ";".join(missing),
            ";".join(duplicates),
            ";".join(unknown),
            equal_length,
            aln_length,
            f"{gap_percent:.3f}",
            sequence_match,
            status
        ])

        if i % 100 == 0 or i == len(orthogroups):

            handle.flush()

            print(
                f"[{i}/{len(orthogroups)}] "
                f"Candidates={len(candidates)} "
                f"Flagged={len(flagged)}",
                flush=True
            )

temp.replace(REPORT)

# Save diagnostic lists.

def save_list(filename, values):

    (STATS / filename).write_text(
        "".join(f"{og}\n" for og in sorted(values))
    )

save_list("Candidate_Existing_MSAs.txt", candidates)
save_list("Flagged_Existing_MSAs.txt", flagged)
save_list("GeneCount_Strict_SingleCopy_OGs.txt", strict_single)

save_list(
    "Listed_But_Not_SingleCopy.txt",
    set(orthogroups) - strict_single
)

save_list(
    "SingleCopy_But_Not_Listed.txt",
    strict_single - set(orthogroups)
)

# Final summary.

lines = [
    "=" * 65,
    "BIPOLARIS 29 — FINAL MSA AUDIT SUMMARY",
    "=" * 65,
    f"Taxa: {len(taxa)}",
    f"Original list records: {len(listed)}",
    f"Unique listed orthogroups: {len(orthogroups)}",
    f"Total table orthogroups: {len(gene_counts)}",
    f"Core orthogroups: {len(core)}",
    f"Table strict single-copy OGs: {len(strict_single)}",
    f"Listed and table single-copy: {len(set(orthogroups) & strict_single)}",
    f"Listed but not table single-copy: {len(set(orthogroups) - strict_single)}",
    f"Table single-copy but not listed: {len(strict_single - set(orthogroups))}",
    f"Candidate existing MSAs: {len(candidates)}",
    f"Flagged existing MSAs: {len(flagged)}",
    "",
    "ORIGINAL FASTA SEQUENCE COUNTS"
]

for n, count in sorted(original_counts.items()):
    lines.append(f"{n} sequences: {count} orthogroups")

lines.append("")
lines.append("EXPORTED MSA SEQUENCE COUNTS")

for n, count in sorted(msa_counts.items()):
    lines.append(f"{n} sequences: {count} orthogroups")

lines.append("")
lines.append("INTERNAL MSA SEQUENCE COUNTS")

for n, count in sorted(internal_counts.items()):
    lines.append(f"{n} sequences: {count} orthogroups")

lines.append("")
lines.append("FAILURE CATEGORIES")

for reason, count in sorted(status_counts.items()):
    lines.append(f"{reason}: {count}")

lines.extend([
    "",
    f"Report: {REPORT}",
    f"Completed: {datetime.now()}",
    "Candidates still require gene-to-taxon validation.",
    "Original OrthoFinder files unchanged.",
    "=" * 65
])

summary = "\n".join(lines) + "\n"

SUMMARY.write_text(summary)

DONE.write_text(summary)

print()
print(summary)

