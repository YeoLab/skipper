#!/bin/bash
#SBATCH --job-name=hg38rdna_RBFOX2
#SBATCH --partition=condo
#SBATCH --qos=condo
#SBATCH --account=csd792
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=48:00:00
#SBATCH --output=driver.%j.out
# Snakemake driver; submits rule jobs to Slurm. Run from this directory: sbatch run_skipper.sh [targets] (default: all)
# This rerun copied the unblacklisted workdir and was submitted as: sbatch run_skipper.sh all -R call_enriched_windows
R=/tscc/projects/ps-yeolab3/bay001/codebase/skipper
module load singularitypro
module unload nodejs galyleo python3essential globus 2>/dev/null
source ~/.bashrc >/dev/null 2>&1
conda activate snakemake9
unset SLURM_JOB_ID
snakemake "${@:-all}" -s $R/Skipper.py \
    --configfile $PWD/config.yaml \
    --profile $R/profiles/tscc2_snakemake9 \
    --conda-prefix /tscc/lustre/ddn/scratch/bay001/snakeconda \
    --singularity-prefix /tscc/lustre/ddn/scratch/bay001/singularity > snakemake.log 2>&1
