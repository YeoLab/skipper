# Handoff

## Current state
Branch `issue71-t2t-annotations` (off `main`), working on #71: T2T-CHM13v2.0 support using NCBI release GCF_009914755.1-RS_2026_11 (fna, gtf, gff).

## This session
- Added `annotations/refseq_accession_type_ranking.txt`. It is keyed on the `gene_type`/`transcript_type` values the planned converter will emit (see CHANGELOG for the rule).

## Region BEDs (done)
`/tscc/projects/ps-yeolab3/bay001/annotations/T2T/`: renamed genome `CHM13v2.0_RS2026_11.fa` (chr1..chrY, no chrM), chrom.sizes, and `region_beds/` (gene- and transcript-level). The canonical script lives there, with copies in `tools/t2t/`; edit there, then re-copy. See its README for definitions and checks.

## Next steps
1. Write a converter from RefSeq GTF/GFF to the GENCODE-style GFF3 that `tools/parse_gff.R` reads. It must:
   - set `gene_type`, `transcript_type` (disambiguation rule in CHANGELOG), `gene_name`, `gene_id`, `transcript_id`;
   - give the `transcript` feature type to mRNA/lncRNA/etc. rows;
   - derive `five_prime_UTR`/`three_prime_UTR` (exon minus CDS; RefSeq has none) and keep `start_codon`/`stop_codon` (in GTF only);
   - include untranscribed `pseudogene` genes: GTF drops them; in the NCBI GFF only 4,852/17,029 pseudogene features have exons (Parent=gene), so use the gene span as one exon for the rest (as GENCODE does).
2. Chromosome naming decided: chr1..chrY (`T2T/CHM13v2.0_RS2026_11.refseq_to_ucsc.tsv`). Still to do: STAR index and repeats on the renamed fasta.
3. Run `parse_gff.R` with the new ranking to get the partition and feature annotations.

## Gotchas
- NCBI vs JHU LiftOn v5.31 comparison (2026-12-14): neither has UTR features (derive both); derived UTRs agree for 99.5% (5') / 99.2% (3') of 62,872 shared coding transcripts. NCBI has ~7.2k more NM transcripts (newer RefSeq than LiftOn's r110). JHU uses `chr` names but `lnc_RNA`/`primary_transcript` spellings and 17 genes without a biotype; NCBI uses `NC_` names. Neither has chrM. Sticking with NCBI unless decided otherwise.
- NCBI GFF has 4 `enhancer` features parented to `other` genes; converter must keep only RNA features (the GTF already excludes them).
- RefSeq `miRNA` = mature (~22 nt); `precursor_RNA` = hairpin. `parse_gff.R` builds pri-miRNA windows from `miRNA` (+500 bp), which still covers the hairpin.
- RefSeq annotates `tRNA` (GENCODE doesn't), so the T2T partition will have tRNA SMALL exons that hg38 lacks.
- `main` and `dev/brian/2025revision` have diverged (87 vs 70 commits). This CHANGELOG/HANDOFF will conflict with dev's copies on merge.
