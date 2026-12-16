#!/bin/bash
# RefSeq on hg38: the GRCh38 RefSeq release with the same version as the T2T one (RS_2026_11), through the same
# converter (gff_transcript_quality_filter.R refseq) and skipper partition, plus a blacklist built the T2T way
# (skipper#71). Gives hg38 runs the same kind of gene models as T2T runs. Primary chromosomes + chrM only, like
# skipper's GENCODE annotation. Run from this directory after ../build_chrM.sh (which downloads the GFF): sbatch build.sh
#SBATCH --job-name=hg38_refseq
#SBATCH --partition=condo
#SBATCH --qos=condo
#SBATCH --account=csd792
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=6:00:00
#SBATCH --output=build.%j.log
set -euo pipefail
T2T=/tscc/projects/ps-yeolab3/bay001/annotations/T2T
SKIPPER=/tscc/projects/ps-yeolab3/bay001/codebase/skipper
ENCODE3=/tscc/projects/ps-yeolab4/software/skipper/bb63a25/bin/skipper/annotations/encode3_eclip_blacklist.bed
U=https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/GCF_000001405.40-RS_2026_11
ASM=GCF_000001405.40_GRCh38.p14
PREFIX=GRCh38_RS2026_11

[ -s ${ASM}_assembly_report.txt ] || curl -sSf -o ${ASM}_assembly_report.txt $U/${ASM}_assembly_report.txt
grep " ./${ASM}_assembly_report.txt$" $T2T/ncbi_chrM/md5checksums.txt | sed 's#  \./#  #' | md5sum -c -
tr -d '\r' < ${ASM}_assembly_report.txt > ${ASM}_assembly_report.noCR.txt

# Keep the assembled molecules (chr1-22, X, Y, MT).
zcat $T2T/ncbi_chrM/${ASM}_genomic.gff.gz | awk -F'\t' 'NR == FNR {if ($2 == "assembled-molecule") keep[$7]; next}
    /^#/ || ($1 in keep)' ${ASM}_assembly_report.noCR.txt - | gzip > ${PREFIX}_primary_genomic.gff.gz

/tscc/nfs/home/bay001/miniconda3/envs/gff_utils_env/bin/Rscript --vanilla $SKIPPER/gff_utils/gff_transcript_quality_filter.R \
    refseq ${PREFIX}_primary_genomic.gff.gz $PREFIX.filtered.gff3.gz ${ASM}_assembly_report.noCR.txt
cp $SKIPPER/annotations/refseq_accession_type_ranking.txt .
~/miniconda3/envs/skipper_R/bin/Rscript --vanilla $SKIPPER/tools/parse_gff.R $PREFIX.filtered.gff3.gz refseq_accession_type_ranking.txt \
    $PREFIX.filtered.tiled_partition.bed.gz $PREFIX.filtered.feature_annotations.tsv.gz > parse_gff.log 2>&1

# Blacklist the T2T way: ENCODE3 entries remove the windows they contain (same strand), plus every window in the
# collapsed rDNA arrays (the regions of make_hg38_rdna_blacklist.sh).
zcat $PREFIX.filtered.tiled_partition.bed.gz | cut -f1-6 > partition.bed
printf "chr21\t8190000\t8460000\nchr1\t228600000\t228650000\n" > rdna.bed
{ ~/miniconda3/envs/liftover/bin/bedtools intersect -s -u -f 1.0 -a partition.bed -b $ENCODE3 | awk -F'\t' -v OFS='\t' '{print $1, $2, $3, "ENCODE3", 0, $6}'
  ~/miniconda3/envs/liftover/bin/bedtools intersect -u -a partition.bed -b rdna.bed | awk -F'\t' -v OFS='\t' '{print $1, $2, $3, "rDNA", 0, $6}'
} | sort -k1,1 -k2,2n -k3,3n -k6,6 -u > $PREFIX.filtered.blacklist.bed
rm partition.bed rdna.bed
