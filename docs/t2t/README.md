# T2T-CHM13v2.0 test runs (skipper#71)

Results from comparing skipper on T2T-CHM13v2.0 (NCBI RefSeq RS_2026_11) against hg38 (GENCODE v40, K562-expressed transcripts). Generated 2026-12-14 by `compare_runs.py` (tables below).

## Summary
- T2T works end to end. It gives the same top motifs as hg38 (RBFOX2 UGCAUG, CELF1 UGU-repeats), similar unique-mapping rates, and mostly the same bound genes.
- T2T finds fewer reproducible windows than hg38 for RBFOX2: 9.8k vs 12.7k (−23%). For CELF1 the numbers are about the same (26.4k vs 27.2k).
- The RBFOX2 gap is in exon-type windows: CDS, UTRs, lncRNA exons, and especially hg38 `EXON_MRNA`. Intron and splice-site windows are similar or higher on T2T.
- **Keeping every NM/NR isoform didn't close the gap:** windows went from 9,757 to 9,806, with small gains in UTR5, UTR3 and CDS_START. That variant has 134k transcripts against 75k in the best-transcript build, and its partition has 17.8M windows against 17.1M.
- **Why:** 1,721 of the 1,724 hg38 `EXON_MRNA` windows come from GENCODE `retained_intron` (and NMD/processed_transcript) isoforms over introns of coding genes. RefSeq has no retained-intron transcripts, so those windows count as intronic or splice-site windows on T2T. More RefSeq isoforms can't add them back.
- The remaining CDS/UTR/lncRNA deficit is untested. The likely cause is the different partition: GENCODE was K562-expression-filtered, RefSeq wasn't. That changes the composition of each feature-type bin that skipper models against.
- The large CELF1 drop from the original 2025revision run (48.9k) to 27.2k comes from code differences between `dev` and `main`, not from T2T.
- `run_homer` fails in all runs on this cluster (#72, an environment issue). De novo motif files are still written.

## Recommendation
Keep the best-transcript RefSeq build (the default). The all-NM/NR variant adds 59k transcripts for 0.5% more windows. Recovering retained-intron signal would need GENCODE-style isoforms, which this RefSeq release doesn't have.

## Runs
| label | genome / annotation | code | workdir |
|---|---|---|---|
| hg38_main | GRCh38, GENCODE v40 K562 gt1 | `main` | `/tscc/lustre/ddn/scratch/bay001/skipper_hg38_main_control/` |
| T2T_best | CHM13v2.0, RefSeq best transcript per gene | `main` + #71 | `/tscc/lustre/ddn/scratch/bay001/skipper_t2t_test/` |
| T2T_allNMNR | CHM13v2.0, RefSeq all NM/NR isoforms (`gff_transcript_quality_filter.R ... all_nmnr`) | `main` + #71 | `/tscc/lustre/ddn/scratch/bay001/skipper_t2t_allnmnr/` |

Configs: `tools/t2t/test_configs/`. T2T has no blacklist, repeats or gene sets; hg38_main uses the encode3 blacklist. Unique mapping is listed per library (IN, IP1, IP2...).

Partition windows by `feature_type_top` (T2T best / all NM/NR): EXON_MRNA 1,861 / 13,802; UTR5 59k / 90k; UTR3 357k / 391k; CDS_START 20k / 29k; INTRON 13.55M / 14.14M; total 17.07M / 17.84M.

## Reproducible windows

### RBFOX2_K562_ENCSR756CKJ

| feature_type_top | hg38_main | T2T_best | T2T_allNMNR |
|---|---|---|---|
| INTRON | 4,891 | 4,451 | 4,190 |
| EXON_MRNA | 1,724 | 1 | 55 |
| CDS | 997 | 662 | 677 |
| UTR3 | 963 | 533 | 603 |
| SS5_PROX | 921 | 978 | 986 |
| SS3_PROX | 619 | 761 | 731 |
| SS5_ADJ | 581 | 618 | 649 |
| EXON_LNCRNA | 476 | 174 | 172 |
| SSB_PROX | 427 | 584 | 623 |
| UTR5 | 416 | 119 | 209 |
| SS3_ADJ | 383 | 524 | 528 |
| CDS_STOP | 102 | 42 | 56 |
| SSB_ADJ | 85 | 111 | 101 |
| CDS_START | 73 | 26 | 42 |
| EXON_SMALL | 16 | 56 | 62 |
| EXON_PSEUDO | 14 | 103 | 109 |
| PRIMIRNA | 3 | 14 | 13 |
| **total** | 12,691 | 9,757 | 9,806 |

| | hg38_main | T2T_best | T2T_allNMNR |
|---|---|---|---|
| bound genes | 2,347 | 2,086 | 2,109 |
| genes shared with hg38_main | 2,347 | 1,625 | 1,646 |
| top de novo motifs | 1-TGCATGY 1-TGCATGCG 1-TGCATG | 1-TGCATGY 1-TGCATGYDH 1-TGCATG | 1-TGCATGYWY 1-TGCATGY 1-TGCATG |
| unique mapping | 23.74%, 53.73%, 50.32% | 23.52%, 53.27%, 50.04% | 23.52%, 53.27%, 50.04% |

### CELF1_K562_5041

| feature_type_top | hg38_main | T2T_best |
|---|---|---|
| INTRON | 16,476 | 16,730 |
| UTR3 | 5,688 | 5,516 |
| SS5_PROX | 1,091 | 1,089 |
| SS3_PROX | 899 | 982 |
| EXON_MRNA | 865 | 20 |
| EXON_LNCRNA | 581 | 419 |
| SS5_ADJ | 441 | 406 |
| SS3_ADJ | 284 | 281 |
| SSB_PROX | 256 | 283 |
| UTR5 | 244 | 109 |
| CDS | 241 | 204 |
| CDS_STOP | 106 | 61 |
| PRIMIRNA | 28 | 40 |
| CDS_START | 16 | 8 |
| EXON_SMALL | 9 | 55 |
| SSB_ADJ | 8 | 13 |
| EXON_PSEUDO | 5 | 203 |
| **total** | 27,238 | 26,419 |

| | hg38_main | T2T_best |
|---|---|---|
| bound genes | 5,482 | 5,942 |
| genes shared with hg38_main | 5,482 | 4,594 |
| top de novo motifs | 1-TGTGTGT 1-TGTGCGTGT 2-TVTGTGTGT | 1-TGTGTGTGT 1-TRTRTGT 2-YGYGYGTGT |
| unique mapping | 17.71%, 18.68%, 41.90%, 44.68% | 19.64%, 20.66%, 41.84%, 44.64% |

## Reproduce
```
python3 docs/t2t/compare_runs.py RBFOX2_K562_ENCSR756CKJ hg38_main=<workdir> T2T_best=<workdir> T2T_allNMNR=<workdir>
```
