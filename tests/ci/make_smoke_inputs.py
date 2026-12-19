"""Write a throwaway config, manifest and placeholder inputs for CI dry-runs.

Usage: python tests/ci/make_smoke_inputs.py OUTDIR [--protocol ENCODE4|ENCODE3]

The FASTQ and genome files are empty placeholders: they let Snakemake build the
job graph (`--dry-run`, `--lint`) without the real data. Never run the workflow on them.
The GFF, accession ranking and blacklist are the real files tracked in annotations/.
"""

import argparse
import gzip
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--protocol", choices=["ENCODE4", "ENCODE3"], default="ENCODE4")
    args = parser.parse_args()

    out = args.outdir.resolve()
    fastqs = out / "fastqs"
    fastqs.mkdir(parents=True, exist_ok=True)
    adapter = REPO / "example" / "InvRiL19.fasta"
    mates = ["_1", "_2"] if args.protocol == "ENCODE3" else [""]

    def fastq(kind: str, rep: int, mate: str) -> Path:
        path = fastqs / f"RBFOX2_{kind}_rep{rep}{mate}.fastq.gz"
        with gzip.open(path, "wt"):
            pass
        return path

    header = ["Experiment", "Sample", "Cells"]
    for side in ("Input", "CLIP"):
        header.append(f"{side}_replicate")
        header += [f"{side}_adapter{m}" for m in mates]
        header += [f"{side}_fastq{m}" for m in mates]
    rows = []
    for rep in (1, 2):
        row = ["RBFOX2", "RBFOX2", "K562"]
        for side, kind in (("Input", "input"), ("CLIP", "clip")):
            row.append(str(rep))
            row += [str(adapter) for _ in mates]
            row += [str(fastq(kind, rep, m)) for m in mates]
        rows.append(row)
    manifest = out / "manifest.csv"
    manifest.write_text("\n".join(",".join(r) for r in [header, *rows]) + "\n")

    genome = out / "genome.fa"
    genome.write_text(">chr1\nACGT\n")

    ann = REPO / "annotations"
    work = out / "work"
    (out / "config.yaml").write_text(
        f"""WORKDIR: {work}
MANIFEST: {manifest}
TOOL_DIR: {REPO / "tools"}
GFF: {ann / "gencode.v49.filtered.annotation.gff3.gz"}
GENOME: {genome}
ACCESSION_RANKINGS: {ann / "accession_type_ranking.txt"}
BLACKLIST: {ann / "encode3_eclip_blacklist.bed"}
PARTITION: {work}/annotations/smoke.tiled_partition.bed.gz
FEATURE_ANNOTATIONS: {work}/annotations/smoke.tiled_partition.features.tsv.gz
STAR_DIR: {work}/annotations/smoke_star_ref
protocol: {args.protocol}
UMI_SIZE: 10
INFORMATIVE_READ: 1
OVERDISPERSION_MODE: input
GINI_CUTOFF: 0.9
NORMALIZATION_MODE: new
THRESHOLD_MIN: 2
DEFINITION_OF_REPRODUCIBILITY: ALL
"""
    )
    print(out / "config.yaml")


if __name__ == "__main__":
    main()
