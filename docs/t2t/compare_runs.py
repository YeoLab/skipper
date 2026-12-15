#!/usr/bin/env python3
"""Compare skipper runs of one dataset: reproducible windows by feature type, bound genes,
top HOMER de novo motifs and unique mapping rate. Prints markdown tables.

usage: compare_runs.py SAMPLE LABEL=RUN_DIR [LABEL=RUN_DIR ...]
RUN_DIR is a skipper WORKDIR (containing output/).
"""
import collections
import glob
import gzip
import sys


def windows(run, sample):
    with gzip.open(f"{run}/output/reproducible_enriched_windows/{sample}.reproducible_enriched_windows.tsv.gz", "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        ft, gn = header.index("feature_type_top"), header.index("gene_name")
        rows = [line.rstrip("\n").split("\t") for line in f]
    return collections.Counter(r[ft] for r in rows), {r[gn] for r in rows}


def top_motifs(run, sample, n=3):
    motifs = []
    for path in glob.glob(f"{run}/output/homer/finemapped_results/{sample}/homerMotifs.motifs*"):
        for line in open(path):
            if line.startswith(">"):
                fields = line.split("\t")
                motifs.append((float(fields[3]), fields[1].split(",")[0]))
    return " ".join(m for _, m in sorted(motifs)[:n])


def unique_mapping(run):
    rates = []
    for path in sorted(glob.glob(f"{run}/output/**/bams/raw/genome/*Log.final.out", recursive=True)):
        for line in open(path):
            if "Uniquely mapped reads %" in line:
                rates.append(line.split("|")[1].strip())
    return ", ".join(rates)


sample = sys.argv[1]
runs = [a.split("=", 1) for a in sys.argv[2:]]
data = {label: windows(run, sample) for label, run in runs}
labels = [label for label, _ in runs]

print(f"### {sample}\n")
print("| feature_type_top | " + " | ".join(labels) + " |")
print("|---" * (len(labels) + 1) + "|")
types = sorted(set().union(*(c for c, _ in data.values())), key=lambda t: -data[labels[0]][0][t])
for t in types + ["**total**"]:
    vals = [sum(data[l][0].values()) if t == "**total**" else data[l][0][t] for l in labels]
    print(f"| {t} | " + " | ".join(f"{v:,}" for v in vals) + " |")

print("\n| | " + " | ".join(labels) + " |")
print("|---" * (len(labels) + 1) + "|")
print("| bound genes | " + " | ".join(f"{len(data[l][1]):,}" for l in labels) + " |")
print(f"| genes shared with {labels[0]} | " + " | ".join(f"{len(data[l][1] & data[labels[0]][1]):,}" for l in labels) + " |")
print("| top de novo motifs | " + " | ".join(top_motifs(r, sample) or "n/a" for _, r in runs) + " |")
print("| unique mapping | " + " | ".join(unique_mapping(r) or "n/a" for _, r in runs) + " |")
