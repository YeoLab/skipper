#!/bin/bash
# T2T-CHM13v2.0 skipper blacklist, the counterpart of the hg38 one from make_hg38_rdna_blacklist.sh
# (skipper#71). The same sequence is blacklisted in both genomes:
#   1. the ENCODE3 eCLIP blacklist, lifted hg38 -> hs1 (UCSC chain);
#   2. the hg38 rDNA regions (chr21 45S units, chr1 RNA5S1-17), lifted hg38 -> hs1. Part of this
#      sequence is outside the T2T arrays and still collects counted reads on T2T (~116k RBFOX2
#      input reads, all in the top GC bin), which shifts skipper's GC-bin background;
#   3. the T2T rDNA arrays themselves: 45S (18S/5.8S/28S rRNA features, chr13/14/15/21/22) and
#      5S (chr1), from the NCBI GFF. Most of their reads exceed STAR's 100-loci limit and stay
#      unmapped, so this mostly guards against reads that do align there.
#
# skipper applies BLACKLIST as an exact chr/start/end/strand match on partition windows, so the
# output lists T2T partition windows: strand-matched windows that are >=60% lifted ENCODE3 sequence,
# and all windows overlapping an rDNA region. The 60%-of-window rule (not >=50% of the lifted entry)
# keeps partition-boundary shifts from blacklisting a whole small RNA: RefSeq SNORD91B is one 86-nt
# T2T window holding 47 nt of an ENCODE3 entry that, on hg38, flags only 1 of the gene's 3 windows.
# With it, ENCODE3 removes the same windows in DKC1-bound snoRNA/scaRNA genes on both genomes.
#
# usage: make_t2t_blacklist.sh T2T_PARTITION.bed.gz NCBI_GFF.gz REFSEQ_TO_UCSC.tsv ENCODE3_BLACKLIST.bed CHAIN_hg38ToHs1 OUT.bed
# Needs liftOver and bedtools on PATH (env: ~/miniconda3/envs/liftover).
set -euo pipefail
partition=$1
gff=$2
chrom_map=$3
encode3=$4
chain=$5
out=$6
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

# Same hg38 rDNA regions as make_hg38_rdna_blacklist.sh.
printf "chr21\t8190000\t8460000\nchr1\t228600000\t228650000\n" > "$tmp/hg38_rdna.bed"

zcat "$partition" | cut -f1-6 > "$tmp/partition.bed"

# 1. ENCODE3 blacklist on T2T windows.
liftOver -bedPlus=6 "$encode3" "$chain" "$tmp/encode3.hs1.bed" "$tmp/encode3.unlifted" 2>/dev/null
bedtools intersect -s -u -f 0.6 -a "$tmp/partition.bed" -b "$tmp/encode3.hs1.bed" \
    | awk -F'\t' -v OFS='\t' '{print $1, $2, $3, "ENCODE3_lifted", 0, $6}' > "$tmp/bl_encode3.bed"

# 2 + 3. rDNA regions: lifted hg38 rDNA (-minMatch 0.1 keeps partial matches of the repetitive
# units) and the T2T 45S/5S arrays (rRNA features merged within 50 kb).
liftOver -minMatch=0.1 "$tmp/hg38_rdna.bed" "$chain" "$tmp/rdna_lifted.bed" "$tmp/rdna.unlifted" 2>/dev/null
zcat "$gff" | awk -F'\t' -v OFS='\t' 'NR == FNR {m[$1] = $2; next}
    $3 == "rRNA" && $9 ~ /product=(45S|28S|18S|5\.8S|5S) ribosomal RNA/ && ($1 in m) {print m[$1], $4 - 1, $5}' "$chrom_map" - \
    | sort -k1,1 -k2,2n | bedtools merge -d 50000 -i - > "$tmp/rdna_arrays.bed"
cat "$tmp/rdna_lifted.bed" "$tmp/rdna_arrays.bed" | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge -i - > "$tmp/rdna.bed"
bedtools intersect -u -a "$tmp/partition.bed" -b "$tmp/rdna.bed" \
    | awk -F'\t' -v OFS='\t' '{print $1, $2, $3, "rDNA", 0, $6}' > "$tmp/bl_rdna.bed"

cat "$tmp/bl_encode3.bed" "$tmp/bl_rdna.bed" | sort -k1,1 -k2,2n -k3,3n -k6,6 -u > "$out"
echo "ENCODE3 lifted windows: $(wc -l < "$tmp/bl_encode3.bed"); rDNA regions:" >&2
cat "$tmp/rdna.bed" >&2
echo "rDNA windows: $(wc -l < "$tmp/bl_rdna.bed"); total: $(wc -l < "$out")" >&2
