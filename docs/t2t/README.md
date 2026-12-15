# T2T-CHM13v2.0 test runs (skipper#71)

Skipper on T2T-CHM13v2.0 (NCBI RefSeq RS_2026_11), compared with hg38 using skipper's standard filtered annotation (`gencode.v40.filtered.annotation`, skipper 2.0.0). Both annotations keep the best transcript per gene by curation tags (GENCODE: MANE/canonical/...; RefSeq: Select/Plus Clinical/NM-NR), so this is a like-for-like comparison. Generated 2026-12-15 by `compare_runs.py`.

## Summary
- **CELF1 (ENCORE2, input overdispersion mode): T2T matches hg38.** 26,419 vs 26,975 reproducible windows, the same feature-type profile, the same top motif (UGUGUGU), and 4,790 of 5,816 bound genes shared.
- **RBFOX2 (ENCODE3, clip overdispersion mode): T2T finds 45% fewer windows.** 9,757 vs 17,789. The drop is spread evenly across every feature type, introns included, so it isn't an annotation-category effect. The top motif (UGCAUG) and the unique-mapping rates are the same.
- The RBFOX2 drop already appears in the tested windows (IP1 75k vs 127k, IP2 49k vs 82k), before enrichment is called.
- **rDNA reads:** in hg38, 34% of the RBFOX2 input reads and 12–15% of IP reads land on the chr21 rDNA copies (chr21 < 9 Mb). On T2T the rDNA arrays are multi-copy, so those reads are multimappers and get dropped (0%). That is why the T2T input has 40% fewer counted reads.
- **The rDNA difference alone doesn't explain RBFOX2.** CELF1's hg38 input has even more rDNA (46–48%), and CELF1 matches. What's left is the RBFOX2-specific setup (ENCODE3 paired-end, single input, `clip` overdispersion mode). Untested.
- T2T calls more pseudogene and small-RNA exon windows (CELF1 EXON_PSEUDO 203 vs 23). RefSeq annotates more pseudogenes with exons, plus tRNAs.
- `run_homer` fails in every run on this cluster (#72, an environment issue). The de novo motif files are still written.

## Runs
| label | genome / annotation | workdir |
|---|---|---|
| hg38_filtered | GRCh38, skipper 2.0.0 `gencode.v40.filtered.annotation` (tag-based best transcript), encode3 blacklist | `/tscc/lustre/ddn/scratch/bay001/skipper_hg38_filtered_control/` |
| T2T | CHM13v2.0, RefSeq best transcript per gene (`gff_transcript_quality_filter.R refseq`), no blacklist | `/tscc/lustre/ddn/scratch/bay001/skipper_t2t_test/` |

Both use `main` + #71 code. Configs are in `tools/t2t/test_configs/{hg38_filtered,RBFOX2_K562_ENCSR756CKJ,CELF1_K562_5041}/`. Unique mapping is listed per library (IN, IP...).

Partition windows by `feature_type_top` (hg38_filtered / T2T): INTRON 12.95M / 13.55M; CDS 367k / 399k; UTR3 333k / 357k; UTR5 53k / 59k; EXON_LNCRNA 256k / 427k; EXON_PSEUDO 122k / 243k; EXON_SMALL 14k / 22k; EXON_MRNA 17.6k / 1.9k; total 15.92M / 17.07M.

## Reproducible windows

### RBFOX2_K562_ENCSR756CKJ

| feature_type_top | hg38_filtered | T2T |
|---|---|---|
| INTRON | 7,397 | 4,451 |
| CDS | 1,779 | 662 |
| SS5_PROX | 1,723 | 978 |
| SS3_PROX | 1,349 | 761 |
| SS5_ADJ | 1,211 | 618 |
| SSB_PROX | 1,066 | 584 |
| SS3_ADJ | 1,020 | 524 |
| UTR3 | 962 | 533 |
| UTR5 | 336 | 119 |
| EXON_LNCRNA | 286 | 174 |
| SSB_ADJ | 213 | 111 |
| EXON_PSEUDO | 130 | 103 |
| CDS_START | 108 | 26 |
| CDS_STOP | 67 | 42 |
| EXON_SMALL | 52 | 56 |
| EXON_MRNA | 46 | 1 |
| PRIMIRNA | 44 | 14 |
| **total** | 17,789 | 9,757 |

| | hg38_filtered | T2T |
|---|---|---|
| bound genes | 3,061 | 2,086 |
| genes shared with hg38_filtered | 3,061 | 1,751 |
| top de novo motifs | 1-TGCATGYDT 1-TGCATGY 1-TGCATGYK | 1-TGCATGY 1-TGCATGYDH 1-TGCATG |
| unique mapping | 23.74%, 53.73%, 50.32% | 23.52%, 53.27%, 50.04% |

### CELF1_K562_5041

| feature_type_top | hg38_filtered | T2T |
|---|---|---|
| INTRON | 17,396 | 16,730 |
| UTR3 | 5,479 | 5,516 |
| SS5_PROX | 1,112 | 1,089 |
| SS3_PROX | 983 | 982 |
| SS5_ADJ | 425 | 406 |
| EXON_LNCRNA | 394 | 419 |
| SS3_ADJ | 294 | 281 |
| SSB_PROX | 283 | 283 |
| CDS | 230 | 204 |
| UTR5 | 131 | 109 |
| CDS_STOP | 65 | 61 |
| PRIMIRNA | 60 | 40 |
| EXON_MRNA | 54 | 20 |
| EXON_SMALL | 24 | 55 |
| EXON_PSEUDO | 23 | 203 |
| CDS_START | 12 | 8 |
| SSB_ADJ | 10 | 13 |
| **total** | 26,975 | 26,419 |

| | hg38_filtered | T2T |
|---|---|---|
| bound genes | 5,816 | 5,942 |
| genes shared with hg38_filtered | 5,816 | 4,790 |
| top de novo motifs | 1-TGTGTGTGT 2-TGTGTGTGT 1-TGTGTGT | 1-TGTGTGTGT 1-TRTRTGT 2-YGYGYGTGT |
| unique mapping | 17.71%, 18.68%, 41.90%, 44.68% | 19.64%, 20.66%, 41.84%, 44.64% |

## Reproduce
```
python3 docs/t2t/compare_runs.py RBFOX2_K562_ENCSR756CKJ hg38_filtered=<workdir> T2T=<workdir>
```
