#!/bin/bash
#SBATCH --job-name=t2t_allnmnr
#SBATCH --partition=condo
#SBATCH --qos=condo
#SBATCH --account=csd792
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=build_allnmnr.%j.log
# Variant skipper GFF + partition keeping every NM/NR isoform per gene (converter isoforms = all_nmnr).
# Run from this directory after build.sh: sbatch build_allnmnr.sh
set -euo pipefail

ASM=GCF_009914755.1_T2T-CHM13v2.0
PREFIX=CHM13v2.0_RS2026_11.allNMNR
SKIPPER=/tscc/projects/ps-yeolab3/bay001/codebase/skipper

/tscc/nfs/home/bay001/miniconda3/envs/gff_utils_env/bin/Rscript --vanilla $SKIPPER/gff_utils/gff_transcript_quality_filter.R \
    refseq ncbi/${ASM}_genomic.gff.gz ${PREFIX}.filtered.gff3.gz ncbi/${ASM}_assembly_report.txt all_nmnr

mkdir -p skipper_allNMNR
cp $SKIPPER/annotations/refseq_accession_type_ranking.txt skipper_allNMNR/
~/miniconda3/envs/skipper_R/bin/Rscript --vanilla $SKIPPER/tools/parse_gff.R ${PREFIX}.filtered.gff3.gz skipper_allNMNR/refseq_accession_type_ranking.txt \
    skipper_allNMNR/${PREFIX}.filtered.tiled_partition.bed.gz skipper_allNMNR/${PREFIX}.filtered.feature_annotations.tsv.gz > skipper_allNMNR/parse_gff.log 2>&1
