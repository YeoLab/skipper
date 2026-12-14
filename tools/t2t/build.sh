#!/bin/bash
# Download NCBI T2T-CHM13v2.0 RefSeq release RS_2026_11, rename chromosomes to chr*,
# and generate region BED files. Run from this directory.
set -euo pipefail
module load python3essential   # python 3, samtools

URL=https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/GCF_009914755.1-RS_2026_11
ASM=GCF_009914755.1_T2T-CHM13v2.0
PREFIX=CHM13v2.0_RS2026_11
PY=/tscc/projects/ps-yeolab4/software/miniconda_tscc2/envs/python3essential-1.99.0/bin/python3

mkdir -p ncbi
for f in ${ASM}_genomic.fna.gz ${ASM}_genomic.gtf.gz ${ASM}_genomic.gff.gz ${ASM}_assembly_report.txt md5checksums.txt README_GCF_009914755.1-RS_2026_11; do
    [ -s ncbi/$f ] || curl -sSf -o ncbi/$f $URL/$f
done
(cd ncbi && grep -E "  \./(${ASM}_genomic\.(fna|gtf|gff)\.gz|${ASM}_assembly_report\.txt)$" md5checksums.txt | sed 's#  \./#  #' | md5sum -c -)

# Genome with UCSC-style names (assembly report col 7 RefSeq accession -> col 10 UCSC name).
awk -F'\t' '!/^#/ && $7!="na" {print $7"\t"$10}' ncbi/${ASM}_assembly_report.txt > ${PREFIX}.refseq_to_ucsc.tsv
zcat ncbi/${ASM}_genomic.fna.gz \
    | awk -F'\t' 'NR==FNR {m[$1]=$2; next} /^>/ {id=substr($1,2); sub(/ .*/,"",id); print ">"m[id]; next} {print}' ${PREFIX}.refseq_to_ucsc.tsv - \
    > ${PREFIX}.fa
samtools faidx ${PREFIX}.fa
cut -f1,2 ${PREFIX}.fa.fai > ${PREFIX}.chrom.sizes

$PY make_region_beds.py ncbi/${ASM}_genomic.gff.gz ncbi/${ASM}_assembly_report.txt region_beds ${PREFIX}
