#!/bin/bash
# T2T-CHM13v2.0 + chrM with the chrY PARs hard-masked, the T2T counterpart of GRCh38's no-alt analysis set used by
# skipper's hg38 runs (and of the T2T consortium's chm13v2.0_maskedY_rCRS). Unmasked, PAR reads split randomly
# between chrX and chrY (STAR keeps one random alignment per multimapper), halving their window counts.
# PAR coordinates: T2T consortium analysis_set/chm13v2.0_PAR.bed. Run from this directory after build_chrM.sh.
# Same partition, GFF and blacklist as the chrM build; only GENOME and STAR_DIR change.
set -euo pipefail
PREFIX=CHM13v2.0_RS2026_11_chrM
STAR=/tscc/lustre/ddn/scratch/bay001/snakeconda/240592cc8b3a89faa647cf4fdb0dc5c9_/bin/STAR
SBATCH="sbatch --partition=condo --qos=condo --account=csd792"

[ -s chm13v2.0_PAR.bed ] || curl -sSf -o chm13v2.0_PAR.bed \
    https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0_PAR.bed
awk '$1 == "chrY"' chm13v2.0_PAR.bed > chrY_PAR.bed
~/miniconda3/envs/liftover/bin/bedtools maskfasta -fi $PREFIX.fa -bed chrY_PAR.bed -fo ${PREFIX}_maskedYPAR.fa
samtools faidx ${PREFIX}_maskedYPAR.fa

OUT=star_2.7.11b_RS2026_11_chrM_maskedYPAR_sjdb
mkdir -p $OUT
$SBATCH --job-name=t2t_star_maskY --cpus-per-task=16 --mem=96G --time=4:00:00 --output=$OUT.%j.log --wrap "
    $STAR --runMode genomeGenerate --runThreadN 16 --genomeDir $OUT --genomeFastaFiles ${PREFIX}_maskedYPAR.fa \
        --sjdbGTFfile CHM13v2.0_RS2026_11.star.gtf --sjdbOverhang 99 --limitGenomeGenerateRAM 90000000000 \
        --outTmpDir /tscc/lustre/ddn/scratch/$USER/star_tmp_\$SLURM_JOB_ID"
