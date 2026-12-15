#!/bin/bash
# hg38 blacklist for the skipper#71 hg38-vs-T2T comparison: ENCODE3 eCLIP blacklist + every
# partition window in the chr21 rDNA copies.
#
# Why: GRCh38 has a few 45S rDNA copies on chr21 (ENSG00000278996 at 8,197,620-8,227,646 and
# ENSG00000280441 at 8,380,643-8,454,792, plus the 5.8S genes RNA5-8SN1/2/3 and 5_8S_rRNA), so
# rRNA reads map uniquely there. They held 34% (RBFOX2) and 46-48% (CELF1) of size-matched input
# reads counted in windows. T2T-CHM13 has the full rDNA arrays, so those reads are multimappers and
# get dropped. Blacklisting these windows on hg38 removes that genome difference from the comparison.
#
# skipper applies BLACKLIST in call_enriched_windows.R as an exact chr/start/end/strand match on
# partition windows, so the rDNA entries are taken from the partition itself. Note that
# fit_clip_betabinom.R (OVERDISPERSION_MODE: clip) does not apply the blacklist.
#
# usage: make_hg38_rdna_blacklist.sh PARTITION.bed.gz ENCODE3_BLACKLIST.bed OUT.bed
set -euo pipefail
partition=$1
encode3=$2
out=$3

RDNA_CHR=chr21
RDNA_START=8190000   # spans both rDNA-unit loci and all four chr21 5.8S genes
RDNA_END=8460000

{
    cat "$encode3"
    zcat "$partition" | awk -F'\t' -v OFS='\t' -v c=$RDNA_CHR -v s=$RDNA_START -v e=$RDNA_END \
        '$1 == c && $3 > s && $2 < e {print $1, $2, $3, "rDNA", 0, $6}'
} | sort -k1,1 -k2,2n -k3,3n -k6,6 -u > "$out"
