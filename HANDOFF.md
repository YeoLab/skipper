# Handoff

## Current state
Branch `issue71-t2t-annotations` (off `main`), working on #71: T2T-CHM13v2.0 support using NCBI release GCF_009914755.1-RS_2026_11 (fna, gtf, gff).

## This session
- Added `annotations/refseq_accession_type_ranking.txt`. It is keyed on the `gene_type`/`transcript_type` values the planned converter will emit (see CHANGELOG for the rule).

## Next steps
1. Write a converter from RefSeq GTF/GFF to the GENCODE-style GFF3 that `tools/parse_gff.R` reads. It must:
   - set `gene_type`, `transcript_type` (disambiguation rule in CHANGELOG), `gene_name`, `gene_id`, `transcript_id`;
   - give the `transcript` feature type to mRNA/lncRNA/etc. rows;
   - derive `five_prime_UTR`/`three_prime_UTR` (exon minus CDS; RefSeq has none) and keep `start_codon`/`stop_codon` (in GTF only);
   - include the 15,560 untranscribed `pseudogene` genes, whose exons exist only in the GFF (Parent=gene).
2. Decide on chromosome naming (`NC_0609xx.1` vs `chrN`) before building the fasta, chrom sizes, STAR index, and repeats.
3. Run `parse_gff.R` with the new ranking to get the partition and feature annotations.

## Gotchas
- RefSeq `miRNA` = mature (~22 nt); `precursor_RNA` = hairpin. `parse_gff.R` builds pri-miRNA windows from `miRNA` (+500 bp), which still covers the hairpin.
- RefSeq annotates `tRNA` (GENCODE doesn't), so the T2T partition will have tRNA SMALL exons that hg38 lacks.
- `main` and `dev/brian/2025revision` have diverged (87 vs 70 commits). This CHANGELOG/HANDOFF will conflict with dev's copies on merge.
