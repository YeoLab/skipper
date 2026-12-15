# Handoff

## Current state
Branch `issue71-t2t-annotations` (off `main`), working on #71: T2T-CHM13v2.0 support using NCBI release GCF_009914755.1-RS_2026_11 (fna, gtf, gff).

## This session
- Added `annotations/refseq_accession_type_ranking.txt`. It is keyed on the `gene_type`/`transcript_type` values the planned converter will emit (see CHANGELOG for the rule).

## Region BEDs (done)
`/tscc/projects/ps-yeolab3/bay001/annotations/T2T/`: renamed genome `CHM13v2.0_RS2026_11.fa` (chr1..chrY, no chrM), chrom.sizes, and `region_beds/` (gene- and transcript-level). The canonical script lives there, with copies in `tools/t2t/`; edit there, then re-copy. See its README for definitions and checks.

## Converter + partition (done)
- `gff_utils/gff_transcript_quality_filter.R refseq` produces `T2T/CHM13v2.0_RS2026_11.filtered.gff3.gz`.
- `tools/parse_gff.R` produces `T2T/skipper/` (partition and feature annotations). It runs in `~/miniconda3/envs/skipper_R`, built from `rules/envs/skipper_R.yaml`.
- Short-gap handling: transcripts with an NCBI frameshift note or discrepancy exception are dropped. There's no exon merging. The 57 remaining short non-tRNA introns are documented in #71.

## STAR + test runs (done 2026-12-14)
- Index: `T2T/star_2.7.11b_RS2026_11_sjdb/` (`tools/t2t/build_star.sh`).
- Test runs: `/tscc/lustre/ddn/scratch/bay001/skipper_t2t_test/{RBFOX2_K562_ENCSR756CKJ,CELF1_K562_5041}`, configs copied to `tools/t2t/test_configs/`.
- Control = hg38 + skipper 2.0.0 `gencode.v40.filtered.annotation` (tag-based best transcript, like T2T): `/tscc/lustre/ddn/scratch/bay001/skipper_hg38_filtered_control/`, configs `tools/t2t/test_configs/hg38_filtered/`. The earlier gt1 (expression-filtered) control and the all-NM/NR test were deleted 2026-12-15 as wrong comparisons.
- Decisions (2026-12-15): ENCODE3 PE uses `OVERDISPERSION_MODE: clip`. Blacklist the same sequence on both genomes: hg38 = ENCODE3 + collapsed rDNA (chr21 45S, chr1 5S); T2T = lifted ENCODE3 (≥60% of window) + T2T rDNA arrays + lifted hg38 rDNA. The blacklists must not remove real snoRNA/scaRNA binding (DKC1 check). See `docs/t2t/README.md`.
- Goal: `docs/t2t/similarity.py` > 0.90 for identically sourced datasets. Now (hg38_rDNAbl vs T2T_bl): RBFOX2 0.861, CELF1 0.856. DKC1 blacklist reruns pending (jobs 14909049 hg38, 14909077 T2T).
- Workdirs: `/tscc/lustre/ddn/scratch/bay001/{skipper_hg38_filtered_control,skipper_hg38_filtered_rdnabl,skipper_t2t_test,skipper_t2t_bl}/`.
- `run_homer` fails in all runs: #72.

## Next steps
1. Add chrM (rCRS NC_012920.1 + its RefSeq annotation) to the T2T reference: FASTA, map, converter GFF, partition, STAR index, blacklist. Then rerun the T2T datasets from alignment. On hg38, chrM is 15–26% of tested input in GC bins 0.36–0.45, where the backgrounds still differ. On T2T those reads land on MTRNR2L NUMTs.
2. Rerun the RBFOX2/CELF1 T2T_bl runs with the current blacklist (60%-of-window rule).
3. Fix #72. T2T repeats (REPEAT_TABLE/BED). PR to `main`.

## Gotchas
- NCBI vs JHU LiftOn v5.31 comparison (2026-12-14): neither has UTR features (derive both); derived UTRs agree for 99.5% (5') / 99.2% (3') of 62,872 shared coding transcripts. NCBI has ~7.2k more NM transcripts (newer RefSeq than LiftOn's r110). JHU uses `chr` names but `lnc_RNA`/`primary_transcript` spellings and 17 genes without a biotype; NCBI uses `NC_` names. Neither has chrM. Sticking with NCBI unless decided otherwise.
- NCBI GFF has 4 `enhancer` features parented to `other` genes; converter must keep only RNA features (the GTF already excludes them).
- RefSeq `miRNA` = mature (~22 nt); `precursor_RNA` = hairpin. `parse_gff.R` builds pri-miRNA windows from `miRNA` (+500 bp), which still covers the hairpin.
- RefSeq annotates `tRNA` (GENCODE doesn't), so the T2T partition will have tRNA SMALL exons that hg38 lacks.
- `main` and `dev/brian/2025revision` have diverged (87 vs 70 commits). This CHANGELOG/HANDOFF will conflict with dev's copies on merge.
