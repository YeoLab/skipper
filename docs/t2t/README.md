# T2T-CHM13v2.0 test runs (skipper#71)

Skipper on T2T-CHM13v2.0 (NCBI RefSeq RS_2026_11), compared with hg38 using skipper's standard filtered annotation (`gencode.v40.filtered.annotation`, skipper 2.0.0). Both annotations keep the best transcript per gene by curation tags (GENCODE: MANE/canonical/...; RefSeq: Select/Plus Clinical/NM-NR). Generated 2026-12-15 by `compare_runs.py`.

## Decisions
- **hg38 control annotation:** skipper 2.0.0 `gencode.v40.filtered.annotation`, the tag-based best transcript per gene, the same strategy as the T2T converter. The K562 expression-filtered `*.k562_totalrna.gt1` annotation keeps every expressed isoform, so it isn't comparable. Those runs were deleted.
- **RBFOX2 (ENCODE3 paired-end) uses `OVERDISPERSION_MODE: clip`.** ENCODE3 PE has a single size-matched input, so overdispersion is fit between the two CLIP replicates. Don't switch it to input mode. The configs carry this as a comment.
- **hg38 rDNA blacklist:** GRCh38's chr21 rDNA copies (chr21:8.19–8.46 Mb) collect uniquely mapped rRNA reads, which T2T drops as multimappers because it has the full arrays. For the comparison, hg38 uses the ENCODE3 blacklist plus every chr21 rDNA partition window (`tools/t2t/make_hg38_rdna_blacklist.sh`, 1,142 windows). Skipper matches blacklist windows exactly against partition coordinates, so the list is tied to `gencode.v40.filtered`.

## Summary
- **The rDNA blacklist explains most of the RBFOX2 gap.** hg38 goes from 17,789 to 11,532 reproducible windows, and T2T has 9,757 (−15%, down from −45%). The feature-type profiles now track each other. The top motif (UGCAUG) is the same on both.
- **CELF1 is unchanged by it:** 25,717 (hg38 + rDNA blacklist) vs 26,419 (T2T).
- Why RBFOX2 is so sensitive: on hg38 the rDNA windows held 35% of the input reads and 14–18% of IP reads. Removing them before baselines are computed drops the RBFOX2 tested windows from 127k to 98k (IP1) and from 82k to 52k (IP2). T2T has 75k and 49k. CELF1 (input mode, two inputs) barely moves.
- **Remaining RBFOX2 difference (~15%):**
  - `fit_clip_betabinom.R` doesn't apply the blacklist, so the hg38 clip overdispersion fit still sees the rDNA windows.
  - T2T has no ENCODE3 blacklist.
  - The genomes and annotations themselves differ (T2T has more pseudogene and small-RNA exons).
- `run_homer` fails in every run on this cluster (#72, an environment issue). The de novo motif files are still written.

## Runs
| label | genome / annotation / blacklist | workdir |
|---|---|---|
| hg38_filtered | GRCh38, `gencode.v40.filtered`, ENCODE3 blacklist | `/tscc/lustre/ddn/scratch/bay001/skipper_hg38_filtered_control/` |
| hg38_filtered_rDNAbl | as above + chr21 rDNA windows blacklisted (rerun from `call_enriched_windows`) | `/tscc/lustre/ddn/scratch/bay001/skipper_hg38_filtered_rdnabl/` |
| T2T | CHM13v2.0, RefSeq best transcript (`gff_transcript_quality_filter.R refseq`), no blacklist | `/tscc/lustre/ddn/scratch/bay001/skipper_t2t_test/` |

All use `main` + #71 code. Configs are in `tools/t2t/test_configs/`. The blacklist file is `/tscc/projects/ps-yeolab3/bay001/annotations/T2T/hg38_control/encode3_eclip_blacklist.rDNA.gencode.v40.filtered.bed`. Unique mapping is listed per library (IN, IP...).

Partition windows by `feature_type_top` (hg38_filtered / T2T): INTRON 12.95M / 13.55M; CDS 367k / 399k; UTR3 333k / 357k; UTR5 53k / 59k; EXON_LNCRNA 256k / 427k; EXON_PSEUDO 122k / 243k; EXON_SMALL 14k / 22k; EXON_MRNA 17.6k / 1.9k; total 15.92M / 17.07M.

## Reproducible windows

### RBFOX2_K562_ENCSR756CKJ

| feature_type_top | hg38_filtered | hg38_filtered_rDNAbl | T2T |
|---|---|---|---|
| INTRON | 7,397 | 5,111 | 4,451 |
| CDS | 1,779 | 786 | 662 |
| SS5_PROX | 1,723 | 1,145 | 978 |
| SS3_PROX | 1,349 | 911 | 761 |
| SS5_ADJ | 1,211 | 796 | 618 |
| SSB_PROX | 1,066 | 747 | 584 |
| SS3_ADJ | 1,020 | 673 | 524 |
| UTR3 | 962 | 619 | 533 |
| UTR5 | 336 | 162 | 119 |
| EXON_LNCRNA | 286 | 206 | 174 |
| SSB_ADJ | 213 | 151 | 111 |
| EXON_PSEUDO | 130 | 51 | 103 |
| CDS_START | 108 | 39 | 26 |
| CDS_STOP | 67 | 31 | 42 |
| EXON_SMALL | 52 | 32 | 56 |
| EXON_MRNA | 46 | 40 | 1 |
| PRIMIRNA | 44 | 32 | 14 |
| **total** | 17,789 | 11,532 | 9,757 |

| | hg38_filtered | hg38_filtered_rDNAbl | T2T |
|---|---|---|---|
| bound genes | 3,061 | 2,340 | 2,086 |
| genes shared with hg38_filtered | 3,061 | 2,322 | 1,751 |
| top de novo motifs | 1-TGCATGYDT 1-TGCATGY 1-TGCATGYK | 1-TGCATGTT 1-TGCATGY 1-TGCATGYKK | 1-TGCATGY 1-TGCATGYDH 1-TGCATG |
| unique mapping | 23.74%, 53.73%, 50.32% | 23.74%, 53.73%, 50.32% | 23.52%, 53.27%, 50.04% |

### CELF1_K562_5041

| feature_type_top | hg38_filtered | hg38_filtered_rDNAbl | T2T |
|---|---|---|---|
| INTRON | 17,396 | 16,770 | 16,730 |
| UTR3 | 5,479 | 5,246 | 5,516 |
| SS5_PROX | 1,112 | 1,039 | 1,089 |
| SS3_PROX | 983 | 941 | 982 |
| SS5_ADJ | 425 | 387 | 406 |
| EXON_LNCRNA | 394 | 358 | 419 |
| SS3_ADJ | 294 | 275 | 281 |
| SSB_PROX | 283 | 261 | 283 |
| CDS | 230 | 165 | 204 |
| UTR5 | 131 | 81 | 109 |
| CDS_STOP | 65 | 53 | 61 |
| PRIMIRNA | 60 | 44 | 40 |
| EXON_MRNA | 54 | 46 | 20 |
| EXON_SMALL | 24 | 15 | 55 |
| EXON_PSEUDO | 23 | 21 | 203 |
| CDS_START | 12 | 6 | 8 |
| SSB_ADJ | 10 | 9 | 13 |
| **total** | 26,975 | 25,717 | 26,419 |

| | hg38_filtered | hg38_filtered_rDNAbl | T2T |
|---|---|---|---|
| bound genes | 5,816 | 5,714 | 5,942 |
| genes shared with hg38_filtered | 5,816 | 5,714 | 4,790 |
| top de novo motifs | 1-TGTGTGTGT 2-TGTGTGTGT 1-TGTGTGT | 1-TGTGTGTGT 2-TGTGCGTGT 1-TGTGTGT | 1-TGTGTGTGT 1-TRTRTGT 2-YGYGYGTGT |
| unique mapping | 17.71%, 18.68%, 41.90%, 44.68% | 17.71%, 18.68%, 41.90%, 44.68% | 19.64%, 20.66%, 41.84%, 44.64% |

## Reproduce
```
python3 docs/t2t/compare_runs.py RBFOX2_K562_ENCSR756CKJ hg38_filtered=<workdir> hg38_filtered_rDNAbl=<workdir> T2T=<workdir>
```
