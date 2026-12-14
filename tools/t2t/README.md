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

There's no chrM: the RefSeq assembly has no mitochondrial sequence (its RefSeq accession is `na`).

## Region BEDs (`region_beds/CHM13v2.0_RS2026_11_*.bed`)
These follow `hg38/gencode_v40/GRCh38_v40_*.bed`: BED6, score 0, sorted.
- `*_transcript.bed`: one record per transcript, name = RefSeq transcript ID (e.g. `NM_002046.7`).
- No suffix: per gene, union over the gene's transcripts, name = gene ID (symbol, e.g. `GAPDH`). UTRs have the gene's CDS removed, and introns have the gene's exons removed.

Regions: `cds`, `five_prime_utrs`, `three_prime_utrs`, `introns`, `proxintron500` (intronic bases within 500 nt of a splice site; introns of 1 kb or less are entirely proximal), `distintron500` (more than 500 nt from both splice sites), `genes` (gene/pseudogene spans, all 58,646), and `transcripts` (transcript spans).

Definitions, from the GFF:
- Transcripts are features parented by a gene. Mature miRNAs (parented by `precursor_RNA`) are skipped.
- Exons parented directly by a pseudogene count as one transcript named after the gene. Pseudogenes without exons appear only in `genes`.
- UTR = exon minus [first CDS base, last CDS base]. RefSeq has no UTR features, and its CDS includes the stop codon.
- Intron = gap between consecutive (merged) exons of a transcript.

## Checks (2026-12-14)
- Proximal + distal = intron bp for all 177,618 transcripts with introns.
- Exon bp = CDS + UTR bp for all but 75 of 131,443 coding transcripts (multi-locus IDs and annotation exceptions).
- CDS start matches the GTF `start_codon` for 130,801 of 130,829 transcripts.

## Caveats
- 93 transcript IDs map to more than one locus (for example chrX/chrY PAR copies), so a name can repeat at different places in `*_transcript.bed`.
- 361 transcript introns are shorter than 30 nt. These are most likely gaps from RefSeq-vs-genome indels, not real introns, and they are kept as annotated.
