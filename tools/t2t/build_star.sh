#!/bin/bash
#SBATCH --job-name=t2t_star
#SBATCH --partition=condo
#SBATCH --qos=condo
#SBATCH --account=csd792
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=4:00:00
#SBATCH --output=star_2.7.11b_RS2026_11_sjdb.%j.log
# STAR index for CHM13v2.0 (chr names), splice junctions from the full NCBI GTF minus transcripts
# NCBI notes as frameshifted or with a transcription discrepancy (same rule as make_region_beds.py).
# Run from this directory after build.sh: sbatch build_star.sh
set -euo pipefail

ASM=GCF_009914755.1_T2T-CHM13v2.0
PREFIX=CHM13v2.0_RS2026_11
STAR=/tscc/lustre/ddn/scratch/bay001/snakeconda/240592cc8b3a89faa647cf4fdb0dc5c9_/bin/STAR  # skipper rules/envs/star.yaml (2.7.11b)
OUT=star_2.7.11b_RS2026_11_sjdb

# Transcript IDs to exclude.
zcat ncbi/${ASM}_genomic.gff.gz \
    | awk -F'\t' '$9 ~ /Note=[^;]*[0-9]+ frameshift|exception=unclassified transcription discrepancy/' \
    | grep -o 'transcript_id=[^;]*' | cut -d= -f2 | sort -u > ${OUT}.excluded_transcripts.txt

# GTF with chr names, without excluded transcripts.
zcat ncbi/${ASM}_genomic.gtf.gz \
    | awk -F'\t' -v OFS='\t' 'FILENAME==ARGV[1] {m[$1]=$2; next} FILENAME==ARGV[2] {x[$1]; next}
                  /^#/ {next} !($1 in m) {next}
                  {match($9, /transcript_id "[^"]*"/); t=substr($9, RSTART+15, RLENGTH-16); if (t in x) next; $1=m[$1]; print}' \
          ${PREFIX}.refseq_to_ucsc.tsv ${OUT}.excluded_transcripts.txt - > ${PREFIX}.star.gtf

mkdir -p $OUT
$STAR --runMode genomeGenerate \
    --runThreadN $SLURM_CPUS_PER_TASK \
    --genomeDir $OUT \
    --genomeFastaFiles ${PREFIX}.fa \
    --sjdbGTFfile ${PREFIX}.star.gtf \
    --sjdbOverhang 99 \
    --limitGenomeGenerateRAM 90000000000 \
    --outTmpDir /tscc/lustre/ddn/scratch/$USER/star_tmp_$SLURM_JOB_ID
