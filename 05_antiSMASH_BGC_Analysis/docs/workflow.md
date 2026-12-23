# Workflow and quality controls

1. Install antiSMASH and reference databases; capture software versions.
2. Explicitly map the 29 FASTAs to original nine-column annotations.
3. Validate sequence IDs, feature coordinates, CDS presence and nucleotide content.
4. Verify tool prerequisites.
5. Pilot both annotation sources using the four comparison modules.
6. Batch remaining genomes sequentially, skipping verified successes.
7. Collect statuses and review any failed annotations individually without modifying originals.
8. Export overview regions and KnownClusterBlast ranking payloads; cross-check counts against JSON. Compare identity, similarity confidence and ClusterCompare scores separately.
9. Build plain Excel summary and archive inputs, logs, and outputs with provenance.

Structural validation is not proof of annotation correctness. Repeated CDS IDs can represent multi-exon features and are not automatically erroneous. No blanket transcript selection or annotation normalization was applied in these pilots.

Pilot evidence (terminal logs reported by the operator): BS112 SUCCESS, 44:37.65, exit 0, peak RSS 6460932 KiB; ND90Pr SUCCESS, 49:48.58, exit 0, peak RSS 6614292 KiB. The BS112 overview supplied contained known-cluster confidence labels. Remaining batch completion not verified. No final workbook or original logs are included.
