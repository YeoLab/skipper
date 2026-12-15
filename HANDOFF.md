# Handoff

## Current state
Branch `issue71-t2t-annotations` (off `main`), #71: T2T-CHM13v2.0 support from NCBI RefSeq RS_2026_11. Annotation files in `/tscc/projects/ps-yeolab3/bay001/annotations/T2T/` (canonical scripts there, copies in `tools/t2t/`; edit there, re-copy). Details: `tools/t2t/README.md`, `docs/t2t/README.md`.

## Use for skipper
T2T + chrM build: `CHM13v2.0_RS2026_11_chrM.fa`, `CHM13v2.0_RS2026_11_chrM.filtered.gff3.gz`, `skipper_chrM/` (partition, features, blacklist), `star_2.7.11b_RS2026_11_chrM_sjdb/`. Example configs: `tools/t2t/test_configs/t2t_chrM/`.

## This session
- Added chrM (rCRS) to the T2T reference (`build_chrM.sh`).
- T2T blacklist ENCODE3 rule → containment (matches hg38 exact matching; keeps DKC1 snoRNAs: 419 vs 424 windows on hg38).
- `similarity.py`: primary-chromosome chain, chrM not lifted.
- Similarity T2T_chrM vs hg38_rDNAbl: RBFOX2 0.876, CELF1 0.861, DKC1 0.833. Goal > 0.90 not met.

## Why not 0.90
GC-bin background, mapping and count thresholds now match. About two-thirds of discordant windows come from the annotations: loci with no window in the other partition (catalog differences), different window boundaries, and blacklist entries hitting differently tiled windows. The rest (3–7% of windows) is the same-window noise floor. Same gene models on both genomes would give about 0.93–0.96. Decision pending with the user: (a) accept ~0.87 for RefSeq-on-T2T vs GENCODE-on-hg38; (b) lift `gencode.v40.filtered` to T2T (Liftoff) for a GENCODE-on-T2T annotation; (c) build hg38 RefSeq with the same converter and compare RefSeq-vs-RefSeq.

## Workdirs (`/tscc/lustre/ddn/scratch/bay001/`)
`skipper_hg38_filtered_control`, `skipper_hg38_filtered_rdnabl` (hg38 reference for comparisons), `skipper_t2t_test` (no blacklist), `skipper_t2t_bl` (older blacklist rules, superseded), `skipper_t2t_chrM` (current).

## Next steps
1. User decision above.
2. Fix #72 (`run_homer` fails everywhere: Perl shadowing). T2T repeats (REPEAT_TABLE). PR to `main`.
3. Open question: revert the `all_nmnr` converter option in `gff_transcript_quality_filter.R`?

## Gotchas
- BLACKLIST is matched exactly on partition windows; rebuild whenever the partition changes. A BLACKLIST change doesn't trigger reruns: `sbatch run_skipper.sh all -R call_enriched_windows`.
- `fit_clip_betabinom.R` (clip mode) doesn't apply the blacklist.
- UCSC hs1 chrM is CHM13's own mito (576-nt offset from rCRS): never lift chrM with the chain.
- NCBI assembly report has CRLF; `build.sh` strips it.
- ENCODE3 PE uses `OVERDISPERSION_MODE: clip` (single input).
- `main` and `dev/brian/2025revision` have diverged; CHANGELOG/HANDOFF will conflict on merge.
