# T2T-CHM13v2.0 test runs (skipper#71)

Skipper on T2T-CHM13v2.0 (NCBI RefSeq RS_2026_11), compared with hg38 using skipper's standard filtered annotation (`gencode.v40.filtered.annotation`, skipper 2.0.0). Both annotations keep the best transcript per gene by curation tags. Datasets: RBFOX2 K562 (ENCODE3 PE), CELF1 K562 (ENCORE2), and DKC1 HepG2 (ENCODE3 PE; H/ACA snoRNP, the check that rRNA/rDNA handling keeps real snoRNA binding). Updated 2026-12-15.

**Goal:** more than 90% similarity between the hg38 and T2T runs of the same dataset (see Similarity).

## Decisions
- **hg38 control annotation:** skipper 2.0.0 `gencode.v40.filtered.annotation`, the tag-based best transcript per gene, the same strategy as the T2T converter. The K562 expression-filtered `*.k562_totalrna.gt1` keeps every expressed isoform, so it isn't comparable. Those runs were deleted.
- **ENCODE3 PE (RBFOX2, DKC1) uses `OVERDISPERSION_MODE: clip`.** There's a single size-matched input, so overdispersion is fit between the two CLIP replicates. Don't switch it to input mode. The configs carry this as a comment.
- **Blacklist the same sequence in both genomes.**
  - hg38: ENCODE3 eCLIP blacklist + the collapsed rDNA arrays (chr21 45S units, chr1 RNA5S1–17), from `tools/t2t/make_hg38_rdna_blacklist.sh`.
  - T2T: the ENCODE3 blacklist and the hg38 rDNA regions lifted to T2T (UCSC hg38ToHs1 chain), plus the T2T 45S and 5S arrays, from `tools/t2t/make_t2t_blacklist.sh`.
  - Skipper matches blacklist entries exactly against partition windows, so both lists are built from their partitions. A T2T window is blacklisted when at least 60% of it is lifted ENCODE3 sequence. That rule keeps RefSeq's single-window SNORD91B, which hg38 blacklists only 1 of 3 windows of.
- **The blacklists must not remove real small-RNA binding.**
  - The rDNA parts remove none of the 4,739 original hg38 DKC1 windows, snoRNA/scaRNA or otherwise.
  - The ENCODE3 part removes windows in some DKC1-bound genes (SCARNA2 4/5, SCARNA10 2/4, SNORA74A 1/2, a few box C/D snoRNAs), identically on both genomes. That's existing ENCODE3 behavior, not a T2T effect.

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
- The hg38 pileup is an artifact of an incomplete reference: real rRNA reads are forced onto a few copies. On T2T they fall out at alignment, so T2T needs no rDNA blacklist.
- The effect on skipper is mostly in the **background**, not in called windows. The original hg38 runs called almost no rDNA windows (RBFOX2 5 of 11,728; DKC1 0 of 4,739). In clip mode, though, the inflated input counts change each window's baseline and the number of windows tested.
- Neither genome can measure rRNA binding with unique-read windows: hg38 because of the artifact, T2T because the reads don't align. Note that `REPEAT_TABLE` counts from the same BAMs, so on T2T rRNA reads are missing there too. Skipper's repeat-family analysis (`REPEAT_TABLE`) is where rRNA binding belongs. DKC1 (H/ACA snoRNP, rRNA pseudouridylation) is the check that the rDNA handling doesn't remove real snoRNA/rRNA-related binding.

## Similarity
`similarity.py` lifts T2T reproducible windows to hg38 and counts strand-aware overlaps of ≥1 nt.
- `t2t_recall` = lifted T2T windows found on hg38.
- `hg38_recall` = hg38 windows found on T2T.
- similarity = the smaller of the two.

| Step | RBFOX2 | CELF1 |
|---|---|---|
| hg38 ENCODE3 blacklist vs T2T unblacklisted | 0.495 | 0.829 |
| + hg38 rDNA blacklist (45S + 5S) | 0.791 | 0.858 |
| + T2T blacklist (lifted ENCODE3 + rDNA) | 0.861 | 0.856 |

With both blacklists the window counts agree: RBFOX2 8,248 vs 8,260 and CELF1 25,498 vs 25,801. The remaining mismatches are mostly borderline windows (89% of RBFOX2's hg38-only windows have q_max ≥ 0.05). Allowing a 200-nt offset for different partition boundaries gives RBFOX2 0.902 and CELF1 0.877.

**Remaining genome difference: chrM.** NCBI's T2T assembly has no mitochondrial genome. On hg38, chrM holds 15–26% of tested input in the GC bins 0.36–0.45, exactly where the per-GC-bin input/CLIP ratios still differ (RBFOX2 0.608 vs 0.565; CELF1 0.448 vs 0.410). On T2T, 69% of those reads align to nuclear NUMTs instead: MTRNR2L genes, nuclear copies of MT-RNR2 on chr3, chr5 and chr11. DKC1 on T2T calls 107 CDS windows against 8 on hg38. Next step: add chrM (rCRS, NC_012920.1) to the T2T reference, as UCSC hs1 does.

## Runs
| label | genome / annotation / blacklist | workdir |
|---|---|---|
| hg38_filtered | GRCh38, `gencode.v40.filtered`, ENCODE3 blacklist | `/tscc/lustre/ddn/scratch/bay001/skipper_hg38_filtered_control/` |
| hg38_rDNAbl | as above + hg38 rDNA (45S chr21, 5S chr1); rerun from `call_enriched_windows` | `/tscc/lustre/ddn/scratch/bay001/skipper_hg38_filtered_rdnabl/` |
| T2T | CHM13v2.0, RefSeq best transcript, no blacklist | `/tscc/lustre/ddn/scratch/bay001/skipper_t2t_test/` |
| T2T_bl | as above + T2T blacklist; rerun from `call_enriched_windows` | `/tscc/lustre/ddn/scratch/bay001/skipper_t2t_bl/` |

All use `main` + #71 code. Configs are in `tools/t2t/test_configs/{.,hg38_filtered,hg38_filtered_rDNAbl,t2t_bl}/`. The RBFOX2/CELF1 T2T_bl runs used the first T2T blacklist (≥50% of the lifted entry, about 100 windows different). `run_homer` fails in every run on this cluster (#72).

## Reproducible windows

### RBFOX2_K562_ENCSR756CKJ

| feature_type_top | hg38_filtered | hg38_rDNAbl | T2T | T2T_bl |
|---|---|---|---|---|
| INTRON | 7,397 | 3,935 | 4,451 | 4,028 |
| CDS | 1,779 | 443 | 662 | 442 |
| SS5_PROX | 1,723 | 804 | 978 | 839 |
| SS3_PROX | 1,349 | 647 | 761 | 649 |
| SS5_ADJ | 1,211 | 497 | 618 | 497 |
| SSB_PROX | 1,066 | 532 | 584 | 498 |
| SS3_ADJ | 1,020 | 442 | 524 | 429 |
| UTR3 | 962 | 449 | 533 | 434 |
| UTR5 | 336 | 81 | 119 | 94 |
| EXON_LNCRNA | 286 | 168 | 174 | 101 |
| SSB_ADJ | 213 | 93 | 111 | 91 |
| EXON_PSEUDO | 130 | 34 | 103 | 86 |
| CDS_START | 108 | 21 | 26 | 23 |
| CDS_STOP | 67 | 20 | 42 | 20 |
| EXON_SMALL | 52 | 24 | 56 | 17 |
| EXON_MRNA | 46 | 37 | 1 | 1 |
| PRIMIRNA | 44 | 21 | 14 | 11 |
| **total** | 17,789 | 8,248 | 9,757 | 8,260 |

| | hg38_filtered | hg38_rDNAbl | T2T | T2T_bl |
|---|---|---|---|---|
| bound genes | 3,061 | 1,891 | 2,086 | 1,913 |
| genes shared with hg38_filtered | 3,061 | 1,891 | 1,751 | 1,639 |
| top de novo motifs | 1-TGCATGYDT 1-TGCATGY 1-TGCATGYK | 1-TGCATGYWN 1-TGCATGY 1-TGCATG | 1-TGCATGY 1-TGCATGYDH 1-TGCATG | 1-TGCATGY 1-TGCATG 1-TGCATGTT |
| unique mapping | 23.74%, 53.73%, 50.32% | 23.74%, 53.73%, 50.32% | 23.52%, 53.27%, 50.04% | 23.52%, 53.27%, 50.04% |

### CELF1_K562_5041

| feature_type_top | hg38_filtered | hg38_rDNAbl | T2T | T2T_bl |
|---|---|---|---|---|
| INTRON | 17,396 | 16,677 | 16,730 | 16,510 |
| UTR3 | 5,479 | 5,195 | 5,516 | 5,317 |
| SS5_PROX | 1,112 | 1,019 | 1,089 | 1,065 |
| SS3_PROX | 983 | 933 | 982 | 966 |
| SS5_ADJ | 425 | 380 | 406 | 394 |
| EXON_LNCRNA | 394 | 349 | 419 | 341 |
| SS3_ADJ | 294 | 271 | 281 | 277 |
| SSB_PROX | 283 | 258 | 283 | 276 |
| CDS | 230 | 162 | 204 | 185 |
| UTR5 | 131 | 70 | 109 | 94 |
| CDS_STOP | 65 | 50 | 61 | 53 |
| PRIMIRNA | 60 | 42 | 40 | 39 |
| EXON_MRNA | 54 | 45 | 20 | 19 |
| EXON_SMALL | 24 | 14 | 55 | 46 |
| EXON_PSEUDO | 23 | 21 | 203 | 201 |
| CDS_START | 12 | 4 | 8 | 6 |
| SSB_ADJ | 10 | 8 | 13 | 12 |
| **total** | 26,975 | 25,498 | 26,419 | 25,801 |

| | hg38_filtered | hg38_rDNAbl | T2T | T2T_bl |
|---|---|---|---|---|
| bound genes | 5,816 | 5,697 | 5,942 | 5,905 |
| genes shared with hg38_filtered | 5,816 | 5,697 | 4,790 | 4,780 |
| top de novo motifs | 1-TGTGTGTGT 2-TGTGTGTGT 1-TGTGTGT | 1-TGTGTGT 1-TKTGTGTGT 2-TGTGTGTGT | 1-TGTGTGTGT 1-TRTRTGT 2-YGYGYGTGT | 1-GTGTGTGT 1-TGTGTGTGT 2-TRTRTGTNN |
| unique mapping | 17.71%, 18.68%, 41.90%, 44.68% | 17.71%, 18.68%, 41.90%, 44.68% | 19.64%, 20.66%, 41.84%, 44.64% | 19.64%, 20.66%, 41.84%, 44.64% |

### DKC1_HepG2_ENCSR301TFY

| feature_type_top | hg38_filtered | T2T |
|---|---|---|
| INTRON | 493 | 542 |
| EXON_SMALL | 448 | 593 |
| SS5_PROX | 34 | 36 |
| SS3_PROX | 33 | 34 |
| SSB_PROX | 31 | 32 |
| SS5_ADJ | 30 | 33 |
| EXON_LNCRNA | 15 | 8 |
| CDS | 8 | 107 |
| SS3_ADJ | 6 | 9 |
| UTR3 | 3 | 7 |
| EXON_MRNA | 2 | 1 |
| PRIMIRNA | 2 | 2 |
| SSB_ADJ | 1 | 0 |
| UTR5 | 1 | 2 |
| CDS_START | 0 | 1 |
| CDS_STOP | 0 | 1 |
| EXON_PSEUDO | 0 | 32 |
| **total** | 1,107 | 1,440 |

| | hg38_filtered | T2T |
|---|---|---|
| bound genes | 509 | 662 |
| genes shared with hg38_filtered | 509 | 354 |
| top de novo motifs | 1-GTGTGTGTG 1-GTGTGTGT 1-GTGTGYG | 1-GTGTGTGTG 1-GTGTGTGT 2-GTGTGTGTG |
| unique mapping | 25.98%, 15.31%, 22.57% | 24.07%, 15.02%, 22.19% |

DKC1 blacklisted runs (hg38_rDNAbl, T2T_bl) are pending.

## Reproduce
```
python3 docs/t2t/compare_runs.py SAMPLE label=<workdir> ...
PATH=~/miniconda3/envs/liftover/bin:$PATH python3 docs/t2t/similarity.py <hg38 workdir> <T2T workdir> SAMPLE
```
