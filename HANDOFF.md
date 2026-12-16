# Handoff

## Current state
Branch `issue71-t2t-annotations` (off `main`), #71: T2T-CHM13v2.0 support. Annotation files in `/tscc/projects/ps-yeolab3/bay001/annotations/T2T/` (canonical scripts there, copies in `tools/t2t/`; edit there, re-copy). Details: `tools/t2t/README.md`, `docs/t2t/README.md`.

## Genome (settled)
T2T + chrM (rCRS) with chrY PARs masked: `CHM13v2.0_RS2026_11_chrM_maskedYPAR.fa`, `star_2.7.11b_RS2026_11_chrM_maskedYPAR_sjdb/`. Mirrors GRCh38 no-alt analysis set. Blacklist = lifted ENCODE3 (containment) + rDNA.

## Annotation (user to decide)
Similarity vs hg38 runs (RBFOX2 / CELF1 / DKC1; target > 0.90):
- GENCODE hg38 vs RefSeq T2T: 0.877 / 0.862 / 0.827
- RefSeq hg38 vs RefSeq T2T: 0.904 / 0.869 / 0.848 (NCBI annotates each assembly separately, e.g. CYKILR partial on T2T)
- GENCODE hg38 vs GENCODE-Liftoff T2T: 0.919 / 0.894 / 0.892
Annotations: RefSeq T2T `skipper_chrM/`; GENCODE T2T `gencode_liftoff/`; RefSeq hg38 `hg38_refseq/`.
Remaining GENCODE-pair gap is mostly the same window called on one genome only (threshold noise, assembly sequence, STAR junction DB: T2T BAMs used RefSeq junctions).

## Workdirs (`/tscc/lustre/ddn/scratch/bay001/`)
`skipper_hg38_filtered_rdnabl` (hg38 reference), `skipper_hg38_refseq`, `skipper_t2t_maskY` (RefSeq), `skipper_t2t_gencode`. Older: `skipper_hg38_filtered_control`, `skipper_t2t_{test,bl,chrM}`.

## Next steps
1. User picks the T2T annotation. If GENCODE: possibly a STAR index with lifted GENCODE junctions (would match hg38's sjdb) and rerun to see if CELF1/DKC1 pass 0.90.
2. #72 was the submitting shell's `globus` module (Perl 5.44); run scripts now unload it and HOMER completes in all comparison runs. T2T repeats (REPEAT_TABLE). PR to `main`.
3. Open question: revert the `all_nmnr` converter option?

## Gotchas
- BLACKLIST is matched exactly on partition windows; rebuild per partition. BLACKLIST/annotation changes don't trigger reruns: `-R call_enriched_windows` or `-R partition_bam_reads`.
- Runs sharing a partition race on its `.nuc`: start one first.
- `fit_clip_betabinom.R` doesn't apply the blacklist.
- UCSC hs1 chrM is CHM13's own mito: never lift chrM. hs1ToHg38 chain maps some windows to fix contigs; `similarity.py` drops those chains.
- ENCODE3 PE uses `OVERDISPERSION_MODE: clip`.
- `main` and `dev/brian/2025revision` have diverged.
