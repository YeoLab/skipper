# Changelog

## 2026-12-14
- `HANDOFF.md`: compared NCBI RS_2026_11 vs JHU LiftOn v5.31 annotations (UTRs, biotypes, naming); corrected pseudogene exon note (4,852/17,029 NCBI pseudogenes have exons, not all).
- `annotations/refseq_accession_type_ranking.txt`: new accession ranking for RefSeq T2T-CHM13v2.0 (GCF_009914755.1-RS_2026_11), issue #71. 35 types (15 SMALL, 12 MRNA, 2 LNCRNA, 6 PSEUDO), order mirrors `accession_type_ranking.txt`. Assumes the planned GFF converter sets `transcript_type` = `gene_biotype` when the gene biotype ends in `pseudogene`, or when `transcript_biotype` is `transcript` and the gene is not `protein_coding`; otherwise `transcript_biotype`. Untranscribed `pseudogene` genes (GFF only) get `pseudogene`. Checked against the release GTF+GFF: no missing or unused types.
