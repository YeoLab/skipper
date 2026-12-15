#!/bin/bash
# T2T-CHM13v2.0 + chrM (rCRS, NC_012920.1). NCBI's T2T assembly has no mitochondrial genome, so
# mito reads align to nuclear NUMTs (e.g. MTRNR2L genes) instead of chrM, while hg38 counts them on
# chrM (rCRS, the same sequence). UCSC hs1 adds chrM the same way. The chrM annotation is the
# NC_012920.1 part of the GRCh38 RefSeq release with the same version as the T2T one (RS_2026_11).
# Run from this directory after build.sh: bash build_chrM.sh (submits the STAR index and the
# skipper GFF/partition as two Slurm jobs).
set -euo pipefail

ASM=GCF_009914755.1_T2T-CHM13v2.0
BASE=CHM13v2.0_RS2026_11
PREFIX=CHM13v2.0_RS2026_11_chrM
SKIPPER=/tscc/projects/ps-yeolab3/bay001/codebase/skipper
STAR=/tscc/lustre/ddn/scratch/bay001/snakeconda/240592cc8b3a89faa647cf4fdb0dc5c9_/bin/STAR
PY=/tscc/projects/ps-yeolab4/software/miniconda_tscc2/envs/python3essential-1.99.0/bin/python3
SBATCH="sbatch --partition=condo --qos=condo --account=csd792"

# rCRS sequence and annotation.
U=https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/GCF_000001405.40-RS_2026_11
mkdir -p ncbi_chrM
[ -s ncbi_chrM/GCF_000001405.40_GRCh38.p14_genomic.gff.gz ] || curl -sSf -o ncbi_chrM/GCF_000001405.40_GRCh38.p14_genomic.gff.gz $U/GCF_000001405.40_GRCh38.p14_genomic.gff.gz
[ -s ncbi_chrM/md5checksums.txt ] || curl -sSf -o ncbi_chrM/md5checksums.txt $U/md5checksums.txt
(cd ncbi_chrM && grep "GCF_000001405.40_GRCh38.p14_genomic.gff.gz$" md5checksums.txt | sed 's#  \./#  #' | md5sum -c -)
[ -s ncbi_chrM/NC_012920.1.fasta ] || curl -sSf -o ncbi_chrM/NC_012920.1.fasta \
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_012920.1&rettype=fasta&retmode=text"
zcat ncbi_chrM/GCF_000001405.40_GRCh38.p14_genomic.gff.gz | awk -F'\t' '$1 == "NC_012920.1"' > ncbi_chrM/NC_012920.1.gff

# Genome, name map, chrom sizes.
{ cat $BASE.fa; sed '1s/.*/>chrM/' ncbi_chrM/NC_012920.1.fasta; } > $PREFIX.fa
samtools faidx $PREFIX.fa
cut -f1,2 $PREFIX.fa.fai > $PREFIX.chrom.sizes
{ cat $BASE.refseq_to_ucsc.tsv; printf "NC_012920.1\tchrM\n"; } > $PREFIX.refseq_to_ucsc.tsv

# Assembly report + GFF with chrM, for the converter and make_region_beds.py (they read the report's
# col 7 RefSeq accession and col 10 UCSC name).
{ tr -d '\r' < ncbi/${ASM}_assembly_report.txt
  printf "MT\tassembled-molecule\tMT\tMitochondrion\tna\t=\tNC_012920.1\tnon-nuclear\t16569\tchrM\n"; } > ncbi_chrM/${PREFIX}_assembly_report.txt
{ zcat ncbi/${ASM}_genomic.gff.gz; cat ncbi_chrM/NC_012920.1.gff; } | gzip > ncbi_chrM/${PREFIX}_genomic.gff.gz

$PY make_region_beds.py ncbi_chrM/${PREFIX}_genomic.gff.gz ncbi_chrM/${PREFIX}_assembly_report.txt region_beds_chrM $PREFIX

# STAR index: same splice junctions as build_star.sh (chrM has no introns), genome with chrM.
OUT=star_2.7.11b_RS2026_11_chrM_sjdb
mkdir -p $OUT
$SBATCH --job-name=t2t_star_chrM --cpus-per-task=16 --mem=96G --time=4:00:00 --output=$OUT.%j.log --wrap "
    $STAR --runMode genomeGenerate --runThreadN 16 --genomeDir $OUT --genomeFastaFiles $PREFIX.fa \
        --sjdbGTFfile $BASE.star.gtf --sjdbOverhang 99 --limitGenomeGenerateRAM 90000000000 \
        --outTmpDir /tscc/lustre/ddn/scratch/$USER/star_tmp_\$SLURM_JOB_ID"

# Skipper GFF + partition (as in build.sh).
mkdir -p skipper_chrM
cp $SKIPPER/annotations/refseq_accession_type_ranking.txt skipper_chrM/
$SBATCH --job-name=t2t_gff_chrM --cpus-per-task=2 --mem=32G --time=4:00:00 --output=skipper_chrM/build.%j.log --wrap "
    set -e
    /tscc/nfs/home/bay001/miniconda3/envs/gff_utils_env/bin/Rscript --vanilla $SKIPPER/gff_utils/gff_transcript_quality_filter.R \
        refseq ncbi_chrM/${PREFIX}_genomic.gff.gz $PREFIX.filtered.gff3.gz ncbi_chrM/${PREFIX}_assembly_report.txt
    ~/miniconda3/envs/skipper_R/bin/Rscript --vanilla $SKIPPER/tools/parse_gff.R $PREFIX.filtered.gff3.gz skipper_chrM/refseq_accession_type_ranking.txt \
        skipper_chrM/$PREFIX.filtered.tiled_partition.bed.gz skipper_chrM/$PREFIX.filtered.feature_annotations.tsv.gz > skipper_chrM/parse_gff.log 2>&1"
