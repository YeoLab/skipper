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
- Windows (hg38_filtered vs T2T): CELF1 26,975 vs 26,419 (match); RBFOX2 17,789 vs 9,757 (−45%, uniform across feature types, already in tested windows). Motifs and mapping agree. Write-up: `docs/t2t/README.md`.
- hg38 input has 34–48% of reads on chr21 rDNA (chr21 < 9 Mb); 0% on T2T (multimappers). CELF1 has it too and matches, so the RBFOX2 gap is unexplained (suspects: ENCODE3 PE / `clip` overdispersion mode).
- `run_homer` fails in all runs: #72.

## Next steps
1. Diagnose the RBFOX2 gap: e.g. hg38 RBFOX2 with chr21 rDNA blacklisted, and/or both genomes with OVERDISPERSION_MODE input; compare the clip model coefficients.
2. Fix #72 (unload globus or pin perl in the HOMER env).
3. T2T repeats (REPEAT_TABLE/BED) and blacklist (an rDNA blacklist matters on hg38, not T2T).
4. PR `issue71-t2t-annotations` to `main`.

## Gotchas
- NCBI vs JHU LiftOn v5.31 comparison (2026-12-14): neither has UTR features (derive both); derived UTRs agree for 99.5% (5') / 99.2% (3') of 62,872 shared coding transcripts. NCBI has ~7.2k more NM transcripts (newer RefSeq than LiftOn's r110). JHU uses `chr` names but `lnc_RNA`/`primary_transcript` spellings and 17 genes without a biotype; NCBI uses `NC_` names. Neither has chrM. Sticking with NCBI unless decided otherwise.
- NCBI GFF has 4 `enhancer` features parented to `other` genes; converter must keep only RNA features (the GTF already excludes them).
- RefSeq `miRNA` = mature (~22 nt); `precursor_RNA` = hairpin. `parse_gff.R` builds pri-miRNA windows from `miRNA` (+500 bp), which still covers the hairpin.
- RefSeq annotates `tRNA` (GENCODE doesn't), so the T2T partition will have tRNA SMALL exons that hg38 lacks.
- `main` and `dev/brian/2025revision` have diverged (87 vs 70 commits). This CHANGELOG/HANDOFF will conflict with dev's copies on merge.
