#!/usr/bin/env python3
"""Coordinate-level similarity of reproducible enriched windows between a hg38 run and a T2T run
of the same dataset (skipper#71).

T2T windows are lifted to hg38 (UCSC hs1ToHg38 chain), then compared strand-aware (>=1 nt overlap).
chrM is copied as is: a T2T reference with chrM (build_chrM.sh) uses rCRS like hg38, while the chain's
chrM is CHM13's own mito sequence.
  t2t_recall  = lifted T2T windows overlapping a hg38 window / lifted T2T windows
  hg38_recall = hg38 windows overlapping a lifted T2T window / hg38 windows
  similarity  = min(t2t_recall, hg38_recall); the #71 target is > 0.90.

usage: similarity.py HG38_RUN_DIR T2T_RUN_DIR SAMPLE
Needs liftOver and bedtools on PATH (env: ~/miniconda3/envs/liftover).
"""
import gzip
import os
import subprocess
import sys
import tempfile

CHAIN = "/tscc/projects/ps-yeolab3/bay001/annotations/T2T/chain/hs1ToHg38.over.chain.gz"


def write_bed(run, sample, path):
    with gzip.open(f"{run}/output/reproducible_enriched_windows/{sample}.reproducible_enriched_windows.tsv.gz", "rt") as f, open(path, "w") as out:
        header = f.readline().rstrip("\n").split("\t")
        cols = [header.index(c) for c in ("chr", "start", "end", "name")] + [header.index("strand")]
        n = 0
        for line in f:
            r = line.rstrip("\n").split("\t")
            out.write("\t".join([r[cols[0]], r[cols[1]], r[cols[2]], r[cols[3]], "0", r[cols[4]]]) + "\n")
            n += 1
    return n


def count_overlapping(a, b):
    out = subprocess.run(["bedtools", "intersect", "-s", "-u", "-a", a, "-b", b], check=True, capture_output=True, text=True).stdout
    return len(out.splitlines())


hg38_run, t2t_run, sample = sys.argv[1:4]
with tempfile.TemporaryDirectory() as tmp:
    hg38_bed, t2t_bed, lifted, unlifted = (os.path.join(tmp, x) for x in ("hg38.bed", "t2t.bed", "lifted.bed", "unlifted.bed"))
    n_hg38 = write_bed(hg38_run, sample, hg38_bed)
    n_t2t = write_bed(t2t_run, sample, t2t_bed)
    nuclear = os.path.join(tmp, "t2t.nuclear.bed")
    with open(nuclear, "w") as out:
        out.writelines(line for line in open(t2t_bed) if not line.startswith("chrM\t"))
    # Drop chains to hg38 alt/fix contigs (e.g. chr11_ML143359v1_fix): hg38 runs have no windows there.
    chain = os.path.join(tmp, "primary.chain")
    with gzip.open(CHAIN, "rt") as f, open(chain, "w") as out:
        keep = False
        for line in f:
            if line.startswith("chain"):
                keep = "_" not in line.split()[7]
            if keep:
                out.write(line)
    subprocess.run(["liftOver", nuclear, chain, lifted, unlifted], check=True, capture_output=True)
    with open(lifted, "a") as out:
        out.writelines(line for line in open(t2t_bed) if line.startswith("chrM\t"))
    n_lifted = sum(1 for _ in open(lifted))
    t2t_recall = count_overlapping(lifted, hg38_bed) / n_lifted
    hg38_recall = count_overlapping(hg38_bed, lifted) / n_hg38
print(f"{sample}\thg38={n_hg38}\tt2t={n_t2t}\tlifted={n_lifted}\tt2t_recall={t2t_recall:.3f}\thg38_recall={hg38_recall:.3f}\tsimilarity={min(t2t_recall, hg38_recall):.3f}")
