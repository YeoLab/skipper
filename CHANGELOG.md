# Changelog

## 2026-12-16 (HOMER)
- `tools/t2t/test_configs/*/*/run_skipper.sh`: also `module unload globus`. Its Perl 5.44 came first on PATH in jobs submitted from a shell with globus loaded, and HOMER 5.1's `HomerSVGLogo.pm` doesn't compile under it (#72). No HOMER genome references are needed (skipper passes the FASTA). HOMER reran OK for hg38_filtered_rdnabl, hg38_refseq, t2t_maskY, t2t_gencode; top motifs match across genomes.
- `docs/t2t/README.md`: HOMER note.

## 2026-12-16 (annotation pairings: RefSeq on hg38, GENCODE on T2T, chrY PAR mask)
- `tools/t2t/build_maskY.sh`: T2T+chrM with chrY PARs hard-masked (T2T consortium PAR bed), like the GRCh38 no-alt analysis set; STAR index. Unmasked, DKC1 lost 21 of 28 PAR windows.
- `tools/t2t/build_hg38_refseq.sh`: GRCh38 RefSeq RS_2026_11 (assembled molecules) through the same converter/partition as T2T; ENCODE3-containment + rDNA blacklist.
- `tools/t2t/build_gencode_liftoff.sh`: skipper 2.0.0 `gencode.v40.filtered` lifted to T2T+chrM with Liftoff 1.6.3; partition + T2T blacklist. Strips `Parent` before `parse_gff.R` (readGFF returns a DataFrame otherwise).
- `tools/t2t/test_configs/{t2t_maskY,hg38_refseq,t2t_gencode}/`: runs for RBFOX2, CELF1, DKC1 (hg38_refseq and t2t_gencode reuse BAMs, recompute from `partition_bam_reads`). Similarity RBFOX2/CELF1/DKC1: GENCODE vs RefSeq-T2T 0.877/0.862/0.827; RefSeq vs RefSeq 0.904/0.869/0.848; GENCODE vs GENCODE-T2T 0.919/0.894/0.892. DKC1 snoRNA/scaRNA windows 418–424 in all.
- `docs/t2t/README.md`, `tools/t2t/README.md`: pairings section, new runs and builds.

## 2026-12-15 (T2T + chrM, containment blacklist rule)
- `tools/t2t/build_chrM.sh` (canonical in `T2T/`): T2T reference + chrM (rCRS NC_012920.1, identical to hg38 chrM) with its RefSeq annotation from the GRCh38 RS_2026_11 release. Builds genome, region BEDs, STAR index (`star_2.7.11b_RS2026_11_chrM_sjdb`), filtered GFF and `skipper_chrM/` partition. Without chrM, 69% of hg38 chrM input reads aligned to NUMTs on T2T.
- `tools/t2t/make_t2t_blacklist.sh`: ENCODE3 component is now containment (`-f 1.0`), mirroring hg38's exact matching; chrM entries are used as is (not lifted; the UCSC chain's chrM is CHM13's own mito). The ≥60% rule removed 82/100 windows in 68 DKC1-bound snoRNA/scaRNA genes vs 44/84 on hg38; containment removes 43/100. Blacklists: 27,084 (T2T), 27,121 (T2T+chrM).
- `tools/t2t/test_configs/t2t_chrM/`: RBFOX2, CELF1, DKC1 on T2T+chrM. Similarity vs hg38_rDNAbl: RBFOX2 0.876, CELF1 0.861, DKC1 0.833 (from 0.861 / 0.856 / 0.802). DKC1 snoRNA/scaRNA windows 419 vs 424 on hg38 (≥60% rule: 384). GC-bin backgrounds, unique mapping and count thresholds now match.
- `docs/t2t/similarity.py`: lift only to hg38 primary chromosomes (the hs1ToHg38 chain also maps ~0.5% of windows to fix contigs); chrM copied without lifting.
- `docs/t2t/README.md`: chrM step, breakdown of the remaining discordance (mostly GENCODE vs RefSeq gene models; same-window noise floor 3–7%), new tables. `tools/t2t/README.md`: blacklist rule and chrM build.

## 2026-12-15 (DKC1, blacklists on both genomes, similarity metric)
- `docs/t2t/similarity.py`: coordinate-level similarity (T2T windows lifted to hg38, strand-aware overlap; similarity = min of the two recalls). Target for #71: > 0.90.
- `tools/t2t/make_hg38_rdna_blacklist.sh`: added the chr1 5S rDNA cluster (RNA5S1-17; 632k RBFOX2 input reads on hg38, 2.7k on T2T with 90 copies). Corrected the mechanism in the comments: hg38 rRNA reads are multimappers (≤100 loci) that STAR places randomly and skipper counts; on T2T they exceed `--winAnchorMultimapNmax 100` and stay unmapped. Rebuilt in place, so earlier rDNAbl results used the 45S-only version (RBFOX2 11,532 → 8,248 windows with 5S).
- `tools/t2t/make_t2t_blacklist.sh`: T2T blacklist = ENCODE3 lifted (≥60% of a T2T window) + T2T 45S/5S arrays + hg38 rDNA lifted; 29,142 windows (`T2T/skipper/CHM13v2.0_RS2026_11.filtered.blacklist.bed`). The 60%-of-window rule keeps the DKC1-bound SNORD91B.
- Similarity (hg38_rDNAbl vs T2T_bl): RBFOX2 0.861, CELF1 0.856 (from 0.495 / 0.829). The remaining background difference is chrM: hg38 counts mito reads, while T2T (no chrM) puts them on MTRNR2L NUMTs.
- DKC1_HepG2_ENCSR301TFY (`tools/t2t/test_configs/{.,hg38_filtered,hg38_filtered_rDNAbl,t2t_bl}/`): 1,107 hg38 vs 1,440 T2T windows unblacklisted (similarity 0.716). The rDNA blacklists remove none of the original hg38 DKC1 windows. ENCODE3 removes the same snoRNA/scaRNA windows on both genomes.
- `tools/t2t/build.sh`, `T2T/README.md`: strip CR from the NCBI assembly report (chromosome names in the map/FASTA headers/STAR GTF had a trailing `\r`; no results affected). Files cleaned in place with mtimes kept.
- `docs/t2t/README.md`: rewritten (decisions, rDNA hg38 vs T2T incl. 5S, similarity steps, chrM).

## 2026-12-15 (rDNA blacklist)
- `tools/t2t/make_hg38_rdna_blacklist.sh`: ENCODE3 blacklist + `gencode.v40.filtered` partition windows in the chr21 rDNA copies (chr21:8.19–8.46 Mb, 1,142 windows) → `T2T/hg38_control/encode3_eclip_blacklist.rDNA.gencode.v40.filtered.bed`. Comments record the rationale (uniquely mapped rRNA reads on hg38, multimappers on T2T) and the exact-match blacklist behavior.
- `tools/t2t/test_configs/hg38_filtered_rDNAbl/`: hg38 reruns from `call_enriched_windows` with that blacklist. RBFOX2 17,789 → 11,532 windows (T2T 9,757, gap 45% → 15%). CELF1 26,975 → 25,717 (T2T 26,419).
- RBFOX2 configs (T2T, hg38_filtered, hg38_filtered_rDNAbl): comment recording that ENCODE3 PE (single input) must use `OVERDISPERSION_MODE: clip`.
- `docs/t2t/README.md`: Decisions section + three-way comparison. `tools/t2t/README.md`: hg38 control blacklist section.

## 2026-12-15
- Deleted the hg38 control runs that used the K562 expression-filtered `gencode.v40.annotation.k562_totalrna.gt1` (wrong control; `skipper_hg38_main_control/`), the all-NM/NR RBFOX2 run (`skipper_t2t_allnmnr/`), and the all-NM/NR T2T annotation (`T2T/skipper_allNMNR/`, `*.allNMNR.filtered.gff3.gz`). Removed their configs (`tools/t2t/test_configs/{hg38_control,allNMNR}/`), `tools/t2t/build_allnmnr.sh`, and the variant section of `tools/t2t/README.md`. The `all_nmnr` converter option is still in `gff_transcript_quality_filter.R`. The earlier entries comparing against gt1 are superseded.
- `tools/t2t/test_configs/hg38_filtered/`, `docs/t2t/README.md`: like-for-like control with the skipper 2.0.0 `gencode.v40.filtered.annotation` (tag-based best transcript). Reproducible windows, hg38_filtered vs T2T: CELF1 26,975 vs 26,419 (match); RBFOX2 17,789 vs 9,757 (−45%, uniform across feature types, already present in the tested windows). The hg38 input has 34–48% of reads on the chr21 rDNA copies (0% on T2T), but CELF1 has that too and matches, so the RBFOX2 gap is unexplained.

## 2026-12-14 (all NM/NR isoform test)
- `gff_utils/gff_transcript_quality_filter.R`: optional 5th argument for `refseq` mode: `best` (default, unchanged) or `all_nmnr`, which keeps every NM/NR isoform (134,252 transcripts vs 75,139).
- `tools/t2t/build_allnmnr.sh`, `tools/t2t/test_configs/allNMNR/RBFOX2_K562_ENCSR756CKJ/`, `tools/t2t/README.md`: builds the variant GFF and partition (17,843,280 windows) and the RBFOX2 rerun config.
- `docs/t2t/{README.md,compare_runs.py}`: three-way comparison (hg38 main / T2T best / T2T all NM/NR). RBFOX2 windows: 12,691 / 9,757 / 9,806. More isoforms don't recover the gap. 1,721 of 1,724 hg38 EXON_MRNA windows come from GENCODE retained_intron/NMD isoforms, which RefSeq lacks. Recommendation: keep the default.

## 2026-12-14 (hg38 control)
- `tools/t2t/test_configs/hg38_control/{RBFOX2_K562_ENCSR756CKJ,CELF1_K562_5041}/`: hg38 control runs on `main` code with the original 2025revision inputs (GENCODE v40 K562 gt1 partition, encode3 blacklist, gencode40 STAR index). Everything except `run_homer` (#72) completed. Reproducible windows (original dev hg38 / main hg38 / main T2T): RBFOX2 11,728 / 12,691 / 9,757; CELF1 48,917 / 27,238 / 26,419. The CELF1 drop comes from the code, not T2T. RBFOX2 T2T is 23% below the control, mostly in exonic windows: hg38 EXON_MRNA 1,724 vs T2T 1 (the T2T partition keeps fewer isoforms), CDS 997 vs 662, UTR3 963 vs 533, UTR5 416 vs 119. Intronic and splice-site windows are similar or higher on T2T. Genes shared with the control: RBFOX2 1,625 (2,347 ctl / 2,086 T2T), CELF1 4,594 (5,482 / 5,942). Top de novo motifs are the same (TGCATGY; TGTGTGT). Unique mapping: RBFOX2 23.7% vs 23.5%, CELF1 17.7% vs 19.6%.
- `CHANGELOG.md`: corrected the HOMER failure cause (Perl 5.44 shadowing, #72).

## 2026-12-14
- `tools/t2t/build_star.sh`: STAR 2.7.11b index for CHM13v2.0 (chr names). Junctions come from the full NCBI GTF minus 122 frameshift/discrepancy transcript IDs, giving 346,761 junctions (`T2T/star_2.7.11b_RS2026_11_sjdb/`).
- `tools/t2t/test_configs/{RBFOX2_K562_ENCSR756CKJ,CELF1_K562_5041}/`: T2T test runs (ENCODE3 PE / ENCORE2 SE; parameters match the hg38 2025revision runs; no repeats, blacklist or gene sets). Basic + QC completed. Reproducible windows: RBFOX2 9,757 (hg38 11,728), CELF1 26,419 (hg38 48,917). Top HOMER de novo motifs: UGCAUG and UGUGUGU, as on hg38. `run_homer` failed in both because the globus module's Perl 5.44 shadows the conda env's perl (#72; an environment issue, not T2T). The de novo motif files were still written.
- `gff_utils/gff_transcript_quality_filter.R`: new `refseq` mode (4th arg = NCBI assembly report), which converts the NCBI RefSeq GFF3 to the GENCODE-style attributes `parse_gff.R` needs. It renames chromosomes to chr*, sets gene/transcript types (pseudogene disambiguation), drops transcripts NCBI notes as frameshifted or with transcription discrepancies (123), makes untranscribed pseudogenes into transcripts, derives UTRs (exon − CDS span), adds start/stop codons, and keeps the best transcripts per gene (RefSeq Select > Plus Clinical > NM/NR > XM/XR, ties kept). On T2T RS_2026_11 the result is 58,611 genes and 75,139 transcripts.
- `tools/parse_gff.R`: `precursor_RNA` (RefSeq miRNA hairpin) added to `miRNA_types` so it gets PRIMIRNA windows.
- `tools/t2t/make_region_beds.py`: same frameshift/discrepancy filter. Transcript-level introns under 10 nt drop from 212 to 5. Region BEDs regenerated.
- `tools/t2t/{build.sh,README.md}`: the build now also writes the converted GFF3 and the skipper partition and feature annotations (17,068,020 windows; parse_gff ranking check passed).
- `tools/t2t/{build.sh,make_region_beds.py,README.md}`: copies of the canonical scripts in `/tscc/projects/ps-yeolab3/bay001/annotations/T2T/`. They download NCBI RS_2026_11 (md5-checked), rename NC_ to chr1..chrY, and write region BED6 (cds, 5'/3' UTRs, introns, prox/distintron500, genes, transcripts) at gene and transcript level, following `hg38/gencode_v40`. Outputs are in `T2T/region_beds/`.
- `HANDOFF.md`: compared NCBI RS_2026_11 vs JHU LiftOn v5.31 annotations (UTRs, biotypes, naming); corrected pseudogene exon note (4,852/17,029 NCBI pseudogenes have exons, not all).
- `annotations/refseq_accession_type_ranking.txt`: new accession ranking for RefSeq T2T-CHM13v2.0 (GCF_009914755.1-RS_2026_11), issue #71. 35 types (15 SMALL, 12 MRNA, 2 LNCRNA, 6 PSEUDO), order mirrors `accession_type_ranking.txt`. Assumes the planned GFF converter sets `transcript_type` = `gene_biotype` when the gene biotype ends in `pseudogene`, or when `transcript_biotype` is `transcript` and the gene is not `protein_coding`; otherwise `transcript_biotype`. Untranscribed `pseudogene` genes (GFF only) get `pseudogene`. Checked against the release GTF+GFF: no missing or unused types.
