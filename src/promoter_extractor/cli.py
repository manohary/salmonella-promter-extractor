from __future__ import annotations

import argparse
import csv
from pathlib import Path

from promoter_extractor.fasta import read_fasta
from promoter_extractor.gff import read_cds_features
from promoter_extractor.promoter import extract_promoter_row


FIELDNAMES = [
    "seqid",
    "cds_start",
    "cds_end",
    "strand",
    "gene",
    "locus_tag",
    "product",
    "translational_start",
    "upstream_start",
    "upstream_end",
    "upstream_length",
    "promoter_sequence_5to3",
    "tata_box_hits",
    "minus35_hits",
    "best_tata_box",
    "best_minus35_box",
]


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Extract 150 bp upstream promoter candidates from NCBI FASTA/GFF3 files."
    )
    parser.add_argument("--genome", type=Path, required=True, help="Genome FASTA file, e.g. NCBI .fna")
    parser.add_argument("--gff", type=Path, required=True, help="NCBI GFF3 annotation file")
    parser.add_argument("--output", type=Path, required=True, help="Output CSV path")
    parser.add_argument("--upstream-bp", type=int, default=150, help="Upstream bases to extract")
    args = parser.parse_args()

    genome = read_fasta(args.genome)
    cds_features = read_cds_features(args.gff)
    if not cds_features:
        raise SystemExit("No CDS features found in GFF3 file.")

    rows = []
    skipped = 0
    for feature in cds_features:
        try:
            rows.append(extract_promoter_row(feature, genome, upstream_bp=args.upstream_bp))
        except KeyError:
            skipped += 1

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDNAMES)
        writer.writeheader()
        writer.writerows(rows)

    print(f"Genome records: {len(genome)}")
    print(f"CDS features: {len(cds_features)}")
    print(f"Rows written: {len(rows)}")
    if skipped:
        print(f"Skipped CDS features with missing FASTA seqid: {skipped}")
    print(f"Output: {args.output}")


if __name__ == "__main__":
    main()
