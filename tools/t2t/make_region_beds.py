"""Region BED files (CDS, UTRs, introns, prox/dist introns, genes, transcripts) from an NCBI RefSeq GFF3.

Usage: make_region_beds.py <genomic.gff.gz> <assembly_report.txt> <out_dir> <prefix>

Writes BED6 at two levels, following hg38/gencode_v40/GRCh38_v40_*.bed:
  <prefix>_<region>_transcript.bed  one record per transcript feature, name = transcript ID
  <prefix>_<region>.bed             per gene, union over its transcripts, name = gene ID
Gene level: UTRs exclude the gene's CDS; introns exclude the gene's exons.
Proximal intron = within 500 nt of a splice site; distal = more than 500 nt from both.
Chromosomes are renamed RefSeq accession -> UCSC-style name from the assembly report.
Transcripts NCBI notes as frameshifted vs the genome (or with a transcription discrepancy) are skipped.
"""
import gzip
import os
import re
import sys
from collections import defaultdict
from urllib.parse import unquote

FLANK = 500
GENE_FEATURES = {"gene", "pseudogene"}


def parse_attrs(field):
    out = {}
    for kv in field.strip().split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k] = unquote(v)
    return out


def merge(ivs):
    """Merge half-open intervals (overlapping or touching)."""
    out = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def subtract(ivs, minus):
    """Merged ivs minus merged minus."""
    out, minus = [], merge(minus)
    for s, e in merge(ivs):
        for ms, me in minus:
            if me <= s or ms >= e:
                continue
            if ms > s:
                out.append((s, ms))
            s = max(s, me)
            if s >= e:
                break
        if s < e:
            out.append((s, e))
    return out


def gaps(ivs):
    m = merge(ivs)
    return [(a[1], b[0]) for a, b in zip(m, m[1:])]


def prox_dist(introns):
    prox, dist = [], []
    for s, e in introns:
        prox += [(s, min(s + FLANK, e)), (max(e - FLANK, s), e)]
        if e - s > 2 * FLANK:
            dist.append((s + FLANK, e - FLANK))
    return merge(prox), dist


def utrs(exons, cds, strand):
    lo, hi = min(s for s, _ in cds), max(e for _, e in cds)
    left = subtract(exons, [(lo, max(e for _, e in exons))])
    right = subtract(exons, [(min(s for s, _ in exons), hi)])
    return (left, right) if strand == "+" else (right, left)  # (5'UTR, 3'UTR)


def is_misaligned(a):
    """NCBI flags transcripts whose alignment to the genome has frameshifts; their exons are
    split by short artifactual gaps. Non-frameshifting indels are too common to exclude."""
    return (re.search(r"\d+ frameshift", a.get("Note", "")) is not None
            or "unclassified transcription discrepancy" in a.get("exception", ""))


def read_chrom_map(report):
    m = {}
    for line in open(report):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if f[6] != "na" and f[9] != "na":
            m[f[6]] = f[9]
    return m


def main(gff, report, out_dir, prefix):
    chrom_map = read_chrom_map(report)
    genes = {}                     # gene ID -> (chrom, start, end, strand)
    tx = {}                        # transcript ID -> (gene ID, chrom, strand, name)
    exons, cds = defaultdict(list), defaultdict(list)
    dropped = 0
    with gzip.open(gff, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            chrom, ftype, s, e, strand = chrom_map[f[0]], f[2], int(f[3]) - 1, int(f[4]), f[6]
            a = parse_attrs(f[8])
            if ftype in GENE_FEATURES and "Parent" not in a:
                genes[a["ID"]] = (chrom, s, e, strand)
            elif ftype == "exon":
                exons[a["Parent"]].append((s, e))
            elif ftype == "CDS":
                cds[a["Parent"]].append((s, e))
            elif "Parent" in a:
                if is_misaligned(a):
                    dropped += 1
                    continue
                tx[a["ID"]] = (a["Parent"], chrom, strand, a.get("transcript_id", a["ID"]))

    print(f"dropped {dropped} transcripts with frameshifts or transcription discrepancies", file=sys.stderr)

    # Transcripts are features parented directly by a gene (mature miRNAs, parented by
    # their precursor, are skipped). Exons parented directly by a gene (pseudogenes)
    # count as one transcript named after the gene.
    models = {}
    for tid, (gid, chrom, strand, name) in tx.items():
        if gid in genes and tid in exons:
            models[tid] = (gid, chrom, strand, name)
    for gid in genes:
        if gid in exons:
            models[gid] = (gid, genes[gid][0], genes[gid][3], gid.removeprefix("gene-"))

    regions = ["cds", "five_prime_utrs", "three_prime_utrs", "introns", "proxintron500", "distintron500"]
    tx_out = {r: [] for r in regions + ["transcripts"]}
    by_gene = defaultdict(lambda: defaultdict(list))
    for tid, (gid, chrom, strand, name) in models.items():
        ex = merge(exons[tid])
        feats = {"introns": gaps(ex)}
        feats["proxintron500"], feats["distintron500"] = prox_dist(feats["introns"])
        if tid in cds:
            feats["cds"] = merge(cds[tid])
            feats["five_prime_utrs"], feats["three_prime_utrs"] = utrs(ex, feats["cds"], strand)
        tx_out["transcripts"].append((chrom, ex[0][0], ex[-1][1], name, strand))
        for r, ivs in feats.items():
            tx_out[r] += [(chrom, s, e, name, strand) for s, e in ivs]
        by_gene[gid]["exons"] += ex
        for r in ("cds", "five_prime_utrs", "three_prime_utrs", "introns"):
            by_gene[gid][r] += feats.get(r, [])

    gene_out = {r: [] for r in regions + ["genes"]}
    for gid, (chrom, s, e, strand) in genes.items():
        name = gid.removeprefix("gene-")
        gene_out["genes"].append((chrom, s, e, name, strand))
        g = by_gene.get(gid)
        if not g:
            continue
        feats = {
            "cds": merge(g["cds"]),
            "five_prime_utrs": subtract(g["five_prime_utrs"], g["cds"]),
            "three_prime_utrs": subtract(g["three_prime_utrs"], g["cds"]),
            "introns": subtract(g["introns"], g["exons"]),
        }
        feats["proxintron500"], feats["distintron500"] = prox_dist(feats["introns"])
        for r, ivs in feats.items():
            gene_out[r] += [(chrom, s, e, name, strand) for s, e in ivs]

    order = {c: i for i, c in enumerate(dict.fromkeys(chrom_map.values()))}
    os.makedirs(out_dir, exist_ok=True)
    for suffix, table in (("_transcript", tx_out), ("", gene_out)):
        for r, rows in table.items():
            path = os.path.join(out_dir, f"{prefix}_{r}{suffix if r not in ('genes', 'transcripts') else ''}.bed")
            rows.sort(key=lambda x: (order[x[0]], x[1], x[2], x[3]))
            with open(path, "w") as out:
                for chrom, s, e, name, strand in rows:
                    out.write(f"{chrom}\t{s}\t{e}\t{name}\t0\t{strand}\n")
            print(f"{path}\t{len(rows)}", file=sys.stderr)


if __name__ == "__main__":
    main(*sys.argv[1:5])
