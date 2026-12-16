# T2T-CHM13v2.0 (NCBI RefSeq annotation release RS_2026_11)

For skipper issue YeoLab/skipper#71. Built 2026-12-14 by `build.sh`. Script copies are tracked in skipper `tools/t2t/`.

## How to run
`bash -l build.sh` from this directory (~3 min). It downloads, checks md5s, renames chromosomes, and runs `make_region_beds.py`.
Environment: `module load python3essential` (python 3.14 stdlib only, samtools).

## Files
| Path | What |
|---|---|
| `ncbi/` | Unmodified downloads from https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/GCF_009914755.1-RS_2026_11/: `*_genomic.fna.gz`, `*_genomic.gtf.gz`, `*_genomic.gff.gz`, `*_assembly_report.txt`, `md5checksums.txt`, release README. Chromosome names are `NC_0609xx.1`. |
| `CHM13v2.0_RS2026_11.fa` (+`.fai`) | Genome with UCSC-style names chr1..chr22, chrX, chrY |
| `CHM13v2.0_RS2026_11.chrom.sizes` | From the `.fai` |
| `CHM13v2.0_RS2026_11.refseq_to_ucsc.tsv` | `NC_` accession to `chr` name, from the assembly report |
| `region_beds/` | Region BED6 files (below) |
| `star_2.7.11b_RS2026_11_sjdb/` | STAR 2.7.11b index (`--sjdbOverhang 99`), from `build_star.sh` (Slurm). Use it as skipper `STAR_DIR`. |
| `CHM13v2.0_RS2026_11.star.gtf`, `star_2.7.11b_RS2026_11_sjdb.excluded_transcripts.txt` | GTF used for the index (chr names, minus 122 flagged transcript IDs) and the excluded IDs |
| `skipper/` | Skipper `PARTITION` (`*.tiled_partition.bed.gz`), `FEATURE_ANNOTATIONS` (`*.feature_annotations.tsv.gz`), `ACCESSION_RANKINGS` copy, and the `parse_gff.log` |
| `CHM13v2.0_RS2026_11.filtered.gff3.gz` | GENCODE-style GFF3 for skipper `tools/parse_gff.R`, from skipper `gff_utils/gff_transcript_quality_filter.R refseq` (see below) |

There's no chrM: the RefSeq assembly has no mitochondrial sequence (its RefSeq accession is `na`). `build_chrM.sh` makes a variant with chrM (below); use that one for skipper.

## Region BEDs (`region_beds/CHM13v2.0_RS2026_11_*.bed`)
These follow `hg38/gencode_v40/GRCh38_v40_*.bed`: BED6, score 0, sorted.
- `*_transcript.bed`: one record per transcript, name = RefSeq transcript ID (e.g. `NM_002046.7`).
- No suffix: per gene, union over the gene's transcripts, name = gene ID (symbol, e.g. `GAPDH`). UTRs have the gene's CDS removed, and introns have the gene's exons removed.

Regions: `cds`, `five_prime_utrs`, `three_prime_utrs`, `introns`, `proxintron500` (intronic bases within 500 nt of a splice site; introns of 1 kb or less are entirely proximal), `distintron500` (more than 500 nt from both splice sites), `genes` (gene/pseudogene spans, all 58,646), and `transcripts` (transcript spans).

Definitions, from the GFF:
- Transcripts are features parented by a gene. Mature miRNAs (parented by `precursor_RNA`) are skipped.
- Transcripts that NCBI notes as frameshifted against this genome (`Note=... N frameshift(s) ...`) or flags with `exception=unclassified transcription discrepancy` are skipped (123 transcripts). Their exons are split by artifactual 1–2 nt gaps. Transcripts with only non-frameshifting indels (~23.5k) are kept.
- Exons parented directly by a pseudogene count as one transcript named after the gene. Pseudogenes without exons appear only in `genes`.
- UTR = exon minus [first CDS base, last CDS base]. RefSeq has no UTR features, and its CDS includes the stop codon.
- Intron = gap between consecutive (merged) exons of a transcript.

## Checks (2026-12-14, after the frameshift filter)
- Proximal + distal = intron bp for all 177,495 transcripts with introns.
- Exon bp = CDS + UTR bp for all but 75 of 131,320 coding transcripts (multi-locus IDs and annotation exceptions).
- CDS start matches the GTF `start_codon` for 130,681 of 130,709 transcripts.

## Caveats
- 93 transcript IDs map to more than one locus (for example chrX/chrY PAR copies), so a name can repeat at different places in `*_transcript.bed`.
- After the frameshift filter, 153 transcript-level introns are still shorter than 30 nt (5 of them under 10 nt). About 30 are real tRNA introns. The rest are mostly in transcripts with non-frameshifting indels, and they are kept as annotated (see skipper#71).
- Gene-level introns can be short (about 2,100 under 30 nt) where alternative exon ends differ by a few nt. Those are real.

## Skipper GFF (`CHM13v2.0_RS2026_11.filtered.gff3.gz`)
Built with `gff_utils/gff_transcript_quality_filter.R refseq <gff> <out> <assembly_report>` from the skipper repo (env: `~/miniconda3/envs/gff_utils_env`, rtracklayer 1.62). It:
- renames chromosomes to `chr` names;
- sets `gene_id` (GFF ID without `gene-`), `gene_name`, and `gene_type` (= `gene_biotype`);
- sets `transcript_type` to the RefSeq feature type, or to the gene biotype when the gene is a pseudogene or the type is `transcript` under a non-protein-coding gene;
- drops transcripts with frameshifts or discrepancies (same rule as above);
- turns untranscribed pseudogenes into one transcript (direct exons, or else the gene span);
- derives UTRs from exon − CDS span and adds start/stop codons from the CDS ends;
- keeps the best transcripts per gene: RefSeq Select > RefSeq Plus Clinical > NM/NR > XM/XR, with ties kept.

Result: 58,611 genes and 75,139 transcripts. It matches skipper `annotations/refseq_accession_type_ranking.txt`.

## Skipper partition (`skipper/`)
`tools/parse_gff.R` run on the filtered GFF3 with `refseq_accession_type_ranking.txt`, in env `~/miniconda3/envs/skipper_R` (built from skipper `rules/envs/skipper_R.yaml`). Took 36 min and 12 GB. The ranking check passed. Output: 17,068,020 100-nt windows, and every window has a `gene_type_top`. Top feature types: INTRON 13.55M, SS3/SS5_PROX 1.32M, EXON_LNCRNA 427k, CDS 399k, UTR3 357k, EXON_PSEUDO 243k, UTR5 59k, EXON_SMALL 22k, PRIMIRNA 12.7k.

## STAR index (`star_2.7.11b_RS2026_11_sjdb/`)
`sbatch build_star.sh` (16 cores, 96 GB; took 29 min on 2026-12-14). It uses STAR 2.7.11b from skipper's `rules/envs/star.yaml` conda env. Splice junctions come from the full NCBI GTF (all transcripts, like the hg38 GENCODE indices) with chr names, minus transcripts NCBI notes as frameshifted or with transcription discrepancies (122 IDs, 123 transcripts). Result: 346,761 junctions. Because it is pre-built, skipper's `run_star_genome_generate` rule doesn't run.

## hg38 control blacklist (`hg38_control/`)
`encode3_eclip_blacklist.rDNA.gencode.v40.filtered.bed` combines the ENCODE3 eCLIP blacklist with every `gencode.v40.filtered` partition window in the GRCh38 collapsed rDNA arrays: the chr21 45S units (chr21:8.19–8.46 Mb, 1,142 windows) and the chr1 5S cluster RNA5S1–17 (chr1:228.60–228.65 Mb, 36 windows). It comes from skipper `tools/t2t/make_hg38_rdna_blacklist.sh`. GRCh38 collects rRNA multimappers there (STAR keeps one random alignment per read). T2T leaves those reads unmapped: with ~210 rDNA copies they exceed STAR's 100-loci limit. It's used only for the hg38 side of the comparison. See skipper `docs/t2t/README.md`.

## T2T blacklist (`skipper/CHM13v2.0_RS2026_11.filtered.blacklist.bed`, `skipper_chrM/CHM13v2.0_RS2026_11_chrM.filtered.blacklist.bed`)
This is the T2T counterpart of the hg38 control blacklist: the same sequence is blacklisted in both genomes. It comes from skipper `tools/t2t/make_t2t_blacklist.sh` (env `~/miniconda3/envs/liftover`: UCSC liftOver + bedtools). It contains:
- the ENCODE3 eCLIP blacklist lifted with `chain/hg38ToHs1.over.chain.gz`, as same-strand T2T windows lying entirely inside lifted sequence (5,872 windows; chrM entries are used as is on the chrM build, 5,909). Containment mirrors hg38, where an ENCODE3 entry removes only the partition window it matches exactly. Looser rules (≥50% of the entry, ≥60% of the window) removed whole single-window RefSeq snoRNAs that hg38 keeps;
- the T2T 45S rDNA arrays (chr13/14/15/21/22) and the 5S array (chr1), plus the hg38 rDNA regions lifted (21,212 windows).

27,084 windows in total (27,121 on the chrM build). Skipper matches these exactly against the partition, so rebuild the blacklist whenever the partition changes. UCSC chains (`chain/`): `hs1ToHg38.over.chain.gz` and `hg38ToHs1.over.chain.gz` from hgdownload.soe.ucsc.edu (hs1 = CHM13v2.0 with chr names).

## T2T + chrM (`CHM13v2.0_RS2026_11_chrM.*`, `skipper_chrM/`, `star_2.7.11b_RS2026_11_chrM_sjdb/`)
`bash build_chrM.sh` after `build.sh`. It appends rCRS (NC_012920.1, identical to hg38 chrM) and its annotation from the GRCh38 RefSeq release of the same version (RS_2026_11), as UCSC hs1 does. Without chrM, mito reads align to nuclear NUMTs (MTRNR2L genes): 69% of the hg38 chrM input reads, which shifted skipper's GC-bin background and added ~100 CDS windows in DKC1. Outputs: genome + `.fai`/chrom sizes, `ncbi_chrM/` (rCRS FASTA/GFF, assembly report and GFF with chrM), `region_beds_chrM/`, STAR index (same `*.star.gtf` junctions, 346,761), `CHM13v2.0_RS2026_11_chrM.filtered.gff3.gz` and `skipper_chrM/` (partition, features). 58,648 genes (+37 MT).

## Fix 2026-12-15: CR in chromosome names
The NCBI assembly report has CRLF line endings, so `refseq_to_ucsc.tsv` (and from it the FASTA headers and `*.star.gtf` seqnames) carried a trailing `\r`. samtools and STAR treat it as whitespace: the `.fai`, the STAR index (`chrName.txt`; all 346,761 junctions on clean names), the partition and the region BEDs were clean, so no results changed. `build.sh` now strips the CR. The map, the FASTA headers, the `.fai` and the GTF were cleaned in place with their mtimes kept, so Snakemake doesn't rebuild anything.

## chrY PAR-masked genome (`CHM13v2.0_RS2026_11_chrM_maskedYPAR.fa`, `star_2.7.11b_RS2026_11_chrM_maskedYPAR_sjdb/`)
`bash build_maskY.sh`: chrY PAR1/PAR2 hard-masked (coordinates from the T2T consortium's `analysis_set/chm13v2.0_PAR.bed`, kept as `chm13v2.0_PAR.bed`), the counterpart of GRCh38's no-alt analysis set. Same partition, GFF and blacklist as the chrM build; STAR index with the same junctions.

## GENCODE on T2T (`gencode_liftoff/`)
`sbatch build.sh` (copy: skipper `tools/t2t/build_gencode_liftoff.sh`). Liftoff 1.6.3 (env `~/miniconda3/envs/liftoff`) lifts skipper 2.0.0 `gencode.v40.filtered.annotation.gff3` from GRCh38 (no-alt analysis set) to T2T+chrM, chromosome to chromosome; 353 genes unmapped (`*.unmapped.txt`). `Parent` is stripped before `parse_gff.R` (it isn't used, and rtracklayer then returns a DataFrame that dplyr rejects). Partition 15,878,720 windows (hg38: 15,915,223); blacklist 5,977 (5,821 ENCODE3, 156 rDNA).

## RefSeq on hg38 (`hg38_refseq/`)
`sbatch build.sh` (copy: skipper `tools/t2t/build_hg38_refseq.sh`). GRCh38.p14 RefSeq RS_2026_11 GFF, assembled molecules only (chr1-22, X, Y, M), through the same converter and `parse_gff.R` as T2T. Partition 17,676,066 windows. Blacklist 6,819: ENCODE3 entries containing a window (6,043) + windows in the collapsed rDNA regions (776).

