#!/bin/bash
# GENCODE on T2T: skipper's hg38 annotation (skipper 2.0.0 gencode.v40.filtered) lifted to T2T-CHM13v2.0 + chrM
# with Liftoff, then the skipper partition and T2T blacklist (skipper#71). Gives T2T runs the same gene models as
# hg38 runs, so a hg38-vs-T2T comparison measures the genome alone. Run from this directory after ../build_chrM.sh:
# sbatch build.sh
#SBATCH --job-name=t2t_gencode_liftoff
#SBATCH --partition=condo
#SBATCH --qos=condo
#SBATCH --account=csd792
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --output=build.%j.log
set -euo pipefail
T2T=/tscc/projects/ps-yeolab3/bay001/annotations/T2T
SKIPPER=/tscc/projects/ps-yeolab3/bay001/codebase/skipper
ANN=/tscc/projects/ps-yeolab4/software/skipper/2.0.0/bin/skipper/annotations
HG38=/tscc/projects/ps-yeolab4/genomes/GRCh38/chromosomes/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta
ENCODE3=/tscc/projects/ps-yeolab4/software/skipper/bb63a25/bin/skipper/annotations/encode3_eclip_blacklist.bed
PREFIX=gencode.v40.filtered.CHM13v2.0_chrM
export PATH=~/miniconda3/envs/liftoff/bin:$PATH   # liftoff calls minimap2

# Liftoff, chromosome to chromosome (the GFF has only chr1-22, X, Y, M).
if [ ! -s $PREFIX.liftoff.gff3.gz ]; then
    zcat $ANN/gencode.v40.filtered.annotation.gff3.gz > gencode.v40.filtered.annotation.gff3
    for c in $(seq 1 22) X Y M; do echo "chr$c,chr$c"; done > chroms.txt
    liftoff -g gencode.v40.filtered.annotation.gff3 -o $PREFIX.liftoff.gff3 -u $PREFIX.unmapped.txt \
        -dir liftoff_tmp -p 16 -chroms chroms.txt $T2T/CHM13v2.0_RS2026_11_chrM.fa $HG38
    gzip -f $PREFIX.liftoff.gff3
fi
# parse_gff.R doesn't use Parent, and with it rtracklayer::readGFF returns a DataFrame that dplyr::filter rejects.
zcat $PREFIX.liftoff.gff3.gz | sed -E 's/(^|;)Parent=[^;]*/\1/; s/;;/;/' | gzip > $PREFIX.gff3.gz

# Skipper partition + features, with skipper's GENCODE rankings.
cp $ANN/accession_type_ranking.txt .
~/miniconda3/envs/skipper_R/bin/Rscript --vanilla $SKIPPER/tools/parse_gff.R $PREFIX.gff3.gz accession_type_ranking.txt \
    $PREFIX.tiled_partition.bed.gz $PREFIX.feature_annotations.tsv.gz > parse_gff.log 2>&1

# T2T blacklist for this partition.
PATH=~/miniconda3/envs/liftover/bin:$PATH bash $SKIPPER/tools/t2t/make_t2t_blacklist.sh $PREFIX.tiled_partition.bed.gz \
    $T2T/ncbi_chrM/CHM13v2.0_RS2026_11_chrM_genomic.gff.gz $T2T/CHM13v2.0_RS2026_11_chrM.refseq_to_ucsc.tsv \
    $ENCODE3 $T2T/chain/hg38ToHs1.over.chain.gz $PREFIX.blacklist.bed
