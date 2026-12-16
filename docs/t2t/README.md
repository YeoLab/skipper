# T2T-CHM13v2.0 test runs (skipper#71)

Skipper on T2T-CHM13v2.0 (NCBI RefSeq RS_2026_11), compared with hg38 using skipper's standard filtered annotation (`gencode.v40.filtered.annotation`, skipper 2.0.0). Both annotations keep the best transcript per gene by curation tags. Datasets: RBFOX2 K562 (ENCODE3 PE), CELF1 K562 (ENCORE2), and DKC1 HepG2 (ENCODE3 PE; H/ACA snoRNP, the check that rRNA/rDNA handling keeps real snoRNA binding). Updated 2026-12-16 (annotation pairings).

**Goal:** more than 90% similarity between the hg38 and T2T runs of the same dataset (see Similarity).

## Decisions
- **hg38 control annotation:** skipper 2.0.0 `gencode.v40.filtered.annotation`, the tag-based best transcript per gene, the same strategy as the T2T converter. The K562 expression-filtered `*.k562_totalrna.gt1` keeps every expressed isoform, so it isn't comparable. Those runs were deleted.
- **ENCODE3 PE (RBFOX2, DKC1) uses `OVERDISPERSION_MODE: clip`.** There's a single size-matched input, so overdispersion is fit between the two CLIP replicates. Don't switch it to input mode. The configs carry this as a comment.
- **Blacklist the same sequence in both genomes.**
  - hg38: ENCODE3 eCLIP blacklist + the collapsed rDNA arrays (chr21 45S units, chr1 RNA5S1–17), from `tools/t2t/make_hg38_rdna_blacklist.sh`.
  - T2T: the ENCODE3 blacklist and the hg38 rDNA regions lifted to T2T (UCSC hg38ToHs1 chain), plus the T2T 45S and 5S arrays, from `tools/t2t/make_t2t_blacklist.sh`.
  - Skipper matches blacklist entries exactly against partition windows, so both lists are built from their partitions. A T2T window is blacklisted only when it lies entirely inside lifted ENCODE3 sequence (containment), which mirrors hg38's exact matching. Looser rules removed whole single-window RefSeq snoRNAs that hg38 keeps (e.g. SNORD91B). In the 68 DKC1-bound snoRNA/scaRNA genes affected, hg38 blacklists 44/84 windows; ≥60%-of-window blacklisted 82/100 T2T windows, containment 43/100.
- **The blacklists must not remove real small-RNA binding.**
  - The rDNA parts remove none of the 4,739 original hg38 DKC1 windows, snoRNA/scaRNA or otherwise.
  - The ENCODE3 part removes windows in some DKC1-bound genes (SCARNA2 4/5, SCARNA10 2/4, SNORA74A 1/2, a few box C/D snoRNAs) on both genomes. That's existing ENCODE3 behavior, not a T2T effect.
  - DKC1 reproducible snoRNA/scaRNA windows: hg38_rDNAbl 424 (250 genes), T2T_chrM 419 (263 genes); the ≥60% rule gave 384.
- **T2T reference includes chrM** (rCRS, NC_012920.1, identical to hg38 chrM; `tools/t2t/build_chrM.sh`), as UCSC hs1 does. NCBI's T2T assembly has none.

## rDNA in hg38 vs T2T
The 45S rDNA arrays sit on the short arms of the acrocentric chromosomes (13, 14, 15, 21, 22). The two assemblies represent them very differently:

| | GRCh38 (hg38) | T2T-CHM13v2.0 |
|---|---|---|
| Acrocentric p-arms | mostly gaps | fully assembled |
| 45S rDNA units in the primary chromosomes | about 4, all on chr21:8.19–8.46 Mb (5.8S genes RNA5-8SN1/2/3, 5_8S_rRNA); plus unplaced `chrUn_GL000220v1`, which has no partition windows | about 210 (RefSeq 18S copies: chr13 76 at 5.78–9.35 Mb, chr21 51 at 3.25–5.57 Mb, chr15 50 at 2.56–4.71 Mb, chr22 18 at 4.84–5.72 Mb, chr14 16 at 2.15–2.82 Mb) |
| Annotation | GENCODE calls the chr21 units two lncRNA genes (ENSG00000278996, ENSG00000280441), so their windows are `INTRON`/`EXON_LNCRNA` | RefSeq rRNA (18S/5.8S/28S) |
| rRNA reads | multimap to the few copies (≤100 loci). Skipper's STAR keeps one random alignment per read (`--outSAMmultNmax 1 --outMultimapperOrder Random`, no MAPQ filter downstream), so they're counted and pile up on chr21: 35% of RBFOX2 and 46–48% of CELF1 size-matched input reads counted in windows. RBFOX2 input: 61% of reads multimapped | seeds hit ~210 copies, over `--winAnchorMultimapNmax 100`, so STAR can't align them and they end up "unmapped: other" (50% of RBFOX2 input reads; multimapped only 5%). About 14k RBFOX2 input reads land in the chr21/22 arrays |

| 5S rDNA array (chr1q42) | 17 copies (RNA5S1–17, chr1:228.61–228.65 Mb); 632k RBFOX2 input reads counted (7.5% of window reads) | 90 copies (chr1:227.75–227.99 Mb); 2.7k reads counted |

- The coordinates don't correspond (hg38 chr21:8.2 Mb ≠ T2T chr21:3.2–5.6 Mb), so a liftover can't carry over a blacklist.
- The hg38 pileup is an artifact of an incomplete reference: real rRNA reads are forced onto a few copies. On T2T most fall out at alignment; the T2T blacklist covers the arrays anyway, for the reads that do align.
- The effect on skipper is mostly in the **background**, not in called windows. The original hg38 runs called almost no rDNA windows (RBFOX2 5 of 11,728; DKC1 0 of 4,739). In clip mode, though, the inflated input counts change each window's baseline and the number of windows tested.
- Neither genome can measure rRNA binding with unique-read windows: hg38 because of the artifact, T2T because the reads don't align. Note that `REPEAT_TABLE` counts from the same BAMs, so on T2T rRNA reads are missing there too. Skipper's repeat-family analysis (`REPEAT_TABLE`) is where rRNA binding belongs. DKC1 (H/ACA snoRNP, rRNA pseudouridylation) is the check that the rDNA handling doesn't remove real snoRNA/rRNA-related binding.

## Similarity
`similarity.py` lifts T2T reproducible windows to hg38 (hs1ToHg38 chain, primary chromosomes only; chrM as is) and counts strand-aware overlaps of ≥1 nt.
- `t2t_recall` = lifted T2T windows found on hg38.
- `hg38_recall` = hg38 windows found on T2T.
- similarity = the smaller of the two.

| Step | RBFOX2 | CELF1 | DKC1 |
|---|---|---|---|
| hg38 ENCODE3 blacklist vs T2T unblacklisted | 0.495 | 0.829 | 0.716 |
| + hg38 rDNA blacklist (45S + 5S) | 0.791 | 0.858 | |
| + T2T blacklist (lifted ENCODE3 + rDNA) | 0.861 | 0.856 | 0.802 |
| + chrM on T2T, containment rule (T2T_chrM) | **0.876** | **0.861** | **0.833** |

T2T_chrM recalls (t2t / hg38): RBFOX2 0.876 / 0.903, CELF1 0.869 / 0.861, DKC1 0.833 / 0.850.

**Background now matches.** Per-GC-bin input/CLIP scale factors agree to within ~0.02 in every bin (RBFOX2 bin 0.36–0.39: 0.780 vs 0.759, was 0.608 vs 0.565 before chrM), unique mapping agrees to within 0.5%, and the count thresholds are the same (RBFOX2 20/16, CELF1 9/9, DKC1 17/17 vs 16/17).

**What's left is the annotation.** Discordant windows, by what the other genome has at the lifted locus:

| | discordant | blacklisted there | no partition window | window with different boundaries | same window (≥90% reciprocal) |
|---|---|---|---|---|---|
| RBFOX2 hg38-only | 732 | 80 | 204 | 176 | 272 |
| RBFOX2 T2T-only | 1,097 | 104 | 472 | 197 | 324 |
| CELF1 hg38-only | 3,005 | 21 | 1,337 | 712 | 935 |
| CELF1 T2T-only | 3,430 | 155 | 1,649 | 706 | 920 |
| DKC1 hg38-only | 157 | 20 | 17 | 41 | 79 |
| DKC1 T2T-only | 205 | 42 | 53 | 59 | 51 |

(Counts from a lift with the unfiltered chain; ~0.5% of T2T windows went to hg38 fix contigs and show up as "no window".)

- The first three columns come from GENCODE and RefSeq gene models differing: genes in one catalog only (GENCODE ENSG lncRNAs, TEC genes; RefSeq LOC genes and pseudogene exons, e.g. CELF1 EXON_PSEUDO 21 vs 204), different best-transcript choices (RefSeq Select TSS upstream of MANE in HIC2, PPFIA1, UNKL), and windows tiled differently, so a blacklist entry covers a window in one partition but not the other.
- "Same window" is the floor: identical sequence and background, with counts that differ slightly, near the threshold. That is 3–4% of windows (RBFOX2, CELF1) and 4–7% (DKC1).
- With the same gene models on both genomes, similarity would be about 0.96 (RBFOX2/CELF1) and 0.93 (DKC1). With RefSeq on T2T and GENCODE on hg38, it stays at 0.83–0.88.

## Annotation pairings (2026-12-16)
To separate the annotation from the genome, every pairing below uses T2T+chrM with the chrY PARs hard-masked (`tools/t2t/build_maskY.sh`). That matches the GRCh38 no-alt analysis set the hg38 runs use: unmasked, PAR reads split between chrX and chrY, and DKC1 lost 21 of 28 PAR windows. hg38 RefSeq and T2T GENCODE runs reuse existing BAMs (hard-linked) and recompute from `partition_bam_reads`.

| hg38 annotation | T2T annotation | RBFOX2 | CELF1 | DKC1 |
|---|---|---|---|---|
| GENCODE (skipper 2.0.0 `gencode.v40.filtered`) | RefSeq RS_2026_11 (current) | 0.877 | 0.862 | 0.827 |
| RefSeq RS_2026_11, same converter (`build_hg38_refseq.sh`) | RefSeq RS_2026_11 | 0.904 | 0.869 | 0.848 |
| GENCODE | GENCODE lifted with Liftoff (`build_gencode_liftoff.sh`) | **0.919** | **0.894** | **0.892** |

DKC1 reproducible snoRNA/scaRNA windows: 424 / 420 (GENCODE / RefSeq T2T), 418 / 420 (RefSeq / RefSeq), 424 / 423 (GENCODE / GENCODE).

- **RefSeq vs RefSeq** still differs in gene models: NCBI annotates each assembly separately. Example: CYKILR is a 52-kb, 6-transcript lncRNA on GRCh38 but a partial 2.8-kb, single-transcript gene on T2T; that alone accounts for 363 CELF1 hg38-only windows.
- **GENCODE vs GENCODE** (Liftoff; 353 of ~58k genes unmapped; 15.88M windows vs 15.92M on hg38) removes most partition differences. CELF1 windows with no counterpart: 1,337 → 324 (hg38-only), 1,649 → 190 (T2T-only). What's left is mostly the same window called on one genome and not the other (CELF1 1,282 hg38-only, 917 T2T-only; RBFOX2 402 / 231; DKC1 53 / 66). That includes threshold noise, mapping differences from the assemblies themselves, and the STAR junction database (T2T BAMs use RefSeq junctions; hg38 uses GENCODE v40).

## Runs
| label | genome / annotation / blacklist | workdir |
|---|---|---|
| hg38_filtered | GRCh38, `gencode.v40.filtered`, ENCODE3 blacklist | `/tscc/lustre/ddn/scratch/bay001/skipper_hg38_filtered_control/` |
| hg38_rDNAbl | as above + hg38 rDNA (45S chr21, 5S chr1); rerun from `call_enriched_windows` | `/tscc/lustre/ddn/scratch/bay001/skipper_hg38_filtered_rdnabl/` |
| T2T | CHM13v2.0, RefSeq best transcript, no blacklist | `/tscc/lustre/ddn/scratch/bay001/skipper_t2t_test/` |
| T2T_bl | as above + T2T blacklist; rerun from `call_enriched_windows` | `/tscc/lustre/ddn/scratch/bay001/skipper_t2t_bl/` |
| T2T_chrM | CHM13v2.0 + chrM (rCRS), RefSeq best transcript, T2T blacklist (containment) | `/tscc/lustre/ddn/scratch/bay001/skipper_t2t_chrM/` |
| T2T_maskY | as T2T_chrM, chrY PARs masked | `/tscc/lustre/ddn/scratch/bay001/skipper_t2t_maskY/` |
| T2T_gencode | T2T_maskY BAMs, GENCODE v40 filtered lifted (Liftoff) + its T2T blacklist | `/tscc/lustre/ddn/scratch/bay001/skipper_t2t_gencode/` |
| hg38_refseq | hg38_rDNAbl BAMs, RefSeq RS_2026_11 (same converter) + ENCODE3-containment/rDNA blacklist | `/tscc/lustre/ddn/scratch/bay001/skipper_hg38_refseq/` |

All use `main` + #71 code. Configs are in `tools/t2t/test_configs/{.,hg38_filtered,hg38_filtered_rDNAbl,t2t_bl,t2t_chrM,t2t_maskY,t2t_gencode,hg38_refseq}/`. The T2T_bl runs used earlier versions of the ENCODE3 rule (RBFOX2/CELF1 ≥50% of the lifted entry, DKC1 ≥60% of the window); T2T_chrM uses containment. `run_homer` failed in the first submissions because the submitting shell had `globus/3.44.0` loaded (Perl 5.44 ahead of the env's 5.32 on PATH; #72); the run scripts now also unload `globus`, and HOMER completes in all 12 comparison runs. Top motif agrees across genomes: RBFOX2 TGCATG, CELF1 TGTGTGT, DKC1 GTGTGTGTG (t2t_maskY DKC1: ATATGAGTG).

## Reproducible windows
Blacklisted runs. Tables for the unblacklisted runs (hg38_filtered, T2T) are in this file's git history (commit c3944de).
### RBFOX2_K562_ENCSR756CKJ

| feature_type_top | hg38_rDNAbl | T2T_bl | T2T_chrM |
|---|---|---|---|
| INTRON | 3,935 | 4,028 | 4,138 |
| SS5_PROX | 804 | 839 | 880 |
| SS3_PROX | 647 | 649 | 695 |
| SSB_PROX | 532 | 498 | 528 |
| SS5_ADJ | 497 | 497 | 516 |
| UTR3 | 449 | 434 | 453 |
| CDS | 443 | 442 | 466 |
| SS3_ADJ | 442 | 429 | 451 |
| EXON_LNCRNA | 168 | 101 | 155 |
| SSB_ADJ | 93 | 91 | 90 |
| UTR5 | 81 | 94 | 95 |
| EXON_MRNA | 37 | 1 | 1 |
| EXON_PSEUDO | 34 | 86 | 85 |
| EXON_SMALL | 24 | 17 | 31 |
| PRIMIRNA | 21 | 11 | 13 |
| CDS_START | 21 | 23 | 24 |
| CDS_STOP | 20 | 20 | 21 |
| **total** | 8,248 | 8,260 | 8,642 |

| | hg38_rDNAbl | T2T_bl | T2T_chrM |
|---|---|---|---|
| bound genes | 1,891 | 1,913 | 1,950 |
| genes shared with hg38_rDNAbl | 1,891 | 1,575 | 1,591 |
| top de novo motifs | 1-TGCATGYWN 1-TGCATGY 1-TGCATG | 1-TGCATGY 1-TGCATG 1-TGCATGTT | 1-TGCATGYKT 1-TGCATGY 1-TGCATG |
| unique mapping | 23.74%, 53.73%, 50.32% | 23.52%, 53.27%, 50.04% | 23.73%, 53.54%, 50.24% |

### CELF1_K562_5041

| feature_type_top | hg38_rDNAbl | T2T_bl | T2T_chrM |
|---|---|---|---|
| INTRON | 16,677 | 16,510 | 16,733 |
| UTR3 | 5,195 | 5,317 | 5,365 |
| SS5_PROX | 1,019 | 1,065 | 1,081 |
| SS3_PROX | 933 | 966 | 970 |
| SS5_ADJ | 380 | 394 | 396 |
| EXON_LNCRNA | 349 | 341 | 414 |
| SS3_ADJ | 271 | 277 | 281 |
| SSB_PROX | 258 | 276 | 282 |
| CDS | 162 | 185 | 186 |
| UTR5 | 70 | 94 | 95 |
| CDS_STOP | 50 | 53 | 50 |
| EXON_MRNA | 45 | 19 | 16 |
| PRIMIRNA | 42 | 39 | 40 |
| EXON_PSEUDO | 21 | 201 | 204 |
| EXON_SMALL | 14 | 46 | 48 |
| SSB_ADJ | 8 | 12 | 12 |
| CDS_START | 4 | 6 | 7 |
| **total** | 25,498 | 25,801 | 26,180 |

| | hg38_rDNAbl | T2T_bl | T2T_chrM |
|---|---|---|---|
| bound genes | 5,697 | 5,905 | 5,930 |
| genes shared with hg38_rDNAbl | 5,697 | 4,766 | 4,769 |
| top de novo motifs | 1-TGTGTGT 1-TKTGTGTGT 2-TGTGTGTGT | 1-GTGTGTGT 1-TGTGTGTGT 2-TRTRTGTNN | 1-TGTSTGTGT 2-TVTRTGTGT 1-TGTGTGT |
| unique mapping | 17.71%, 18.68%, 41.90%, 44.68% | 19.64%, 20.66%, 41.84%, 44.64% | 19.78%, 20.81%, 41.92%, 44.71% |

### DKC1_HepG2_ENCSR301TFY

| feature_type_top | hg38_rDNAbl | T2T_bl | T2T_chrM |
|---|---|---|---|
| INTRON | 529 | 530 | 585 |
| EXON_SMALL | 459 | 464 | 508 |
| SS5_PROX | 39 | 38 | 40 |
| SS3_PROX | 37 | 32 | 35 |
| SSB_PROX | 35 | 26 | 28 |
| SS5_ADJ | 32 | 30 | 32 |
| CDS | 17 | 7 | 14 |
| EXON_LNCRNA | 16 | 6 | 7 |
| SS3_ADJ | 7 | 8 | 8 |
| UTR3 | 3 | 4 | 5 |
| PRIMIRNA | 3 | 2 | 2 |
| UTR5 | 2 | 1 | 1 |
| SSB_ADJ | 1 | 0 | 0 |
| EXON_MRNA | 1 | 1 | 1 |
| EXON_PSEUDO | 0 | 30 | 28 |
| **total** | 1,181 | 1,179 | 1,294 |

| | hg38_rDNAbl | T2T_bl | T2T_chrM |
|---|---|---|---|
| bound genes | 542 | 549 | 595 |
| genes shared with hg38_rDNAbl | 542 | 354 | 375 |
| top de novo motifs | 1-GTGTGTGTG 1-GTGTGTG 1-TGTGTGTG | 1-GTGTGTGTG 1-TGTGTGTG 1-GTGTGTG | 1-GTGTGTGTG 1-TGTGTGTG 1-GTGTGYR |
| unique mapping | 25.98%, 15.31%, 22.57% | 24.07%, 15.02%, 22.19% | 25.54%, 15.14%, 22.35% |

## Reproduce
```
python3 docs/t2t/compare_runs.py SAMPLE label=<workdir> ...
PATH=~/miniconda3/envs/liftover/bin:$PATH python3 docs/t2t/similarity.py <hg38 workdir> <T2T workdir> SAMPLE
```
