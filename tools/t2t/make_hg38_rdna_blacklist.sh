#!/bin/bash
# hg38 blacklist for the skipper#71 hg38-vs-T2T comparison: ENCODE3 eCLIP blacklist + every
# partition window in the rDNA arrays that GRCh38 collapses (45S on chr21, 5S on chr1).
#
# Why: GRCh38 has only a few 45S rDNA copies (chr21: ENSG00000278996 at 8,197,620-8,227,646 and
# ENSG00000280441 at 8,380,643-8,454,792, plus the 5.8S genes RNA5-8SN1/2/3 and 5_8S_rRNA; and the
# unplaced chrUn_GL000220v1, which has no partition windows). rRNA reads map to these few copies as
# multimappers (<=100 loci), and skipper's STAR keeps one random alignment per read
# (--outSAMmultNmax 1 --outMultimapperOrder Random), so they are counted. The chr21 windows held 34%
# (RBFOX2) and 46-48% (CELF1) of size-matched input reads counted in windows. T2T-CHM13 has ~210 rDNA
# copies, so the same reads exceed --winAnchorMultimapNmax/--outFilterMultimapNmax 100 and stay
# unmapped ("unmapped: other"). Blacklisting these windows on hg38 removes that genome difference.
#
# The 5S rDNA array (chr1q42) behaves the same way: GRCh38 has 17 copies (RNA5S1-17,
# chr1:228,610,268-228,646,158), T2T has 90 (chr1:227.75-227.99 Mb). 5S reads are counted on hg38
# (632k RBFOX2 input reads, 7.5% of window reads) but not on T2T (2.7k).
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

# chrom start end: 45S units + all four chr21 5.8S genes; RNA5S1-17 cluster.
RDNA_REGIONS="chr21 8190000 8460000
chr1 228600000 228650000"

{
    cat "$encode3"
    zcat "$partition" | awk -F'\t' -v OFS='\t' -v regions="$RDNA_REGIONS" '
        BEGIN {n = split(regions, r, "\n"); for (i = 1; i <= n; i++) split(r[i], reg[i], " ")}
        {for (i = 1; i <= n; i++) if ($1 == reg[i][1] && $3 > reg[i][2] && $2 < reg[i][3]) {print $1, $2, $3, "rDNA", 0, $6; next}}'
} | sort -k1,1 -k2,2n -k3,3n -k6,6 -u > "$out"
