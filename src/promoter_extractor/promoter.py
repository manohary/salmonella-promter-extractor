from __future__ import annotations

from dataclasses import dataclass

from promoter_extractor.fasta import reverse_complement
from promoter_extractor.gff import CdsFeature


TATA_BOX = "TATAAT"
MINUS35_BOX = "TTGACA"


@dataclass(frozen=True)
class MotifHit:
    motif: str
    position: int
    distance_from_start_codon: int

    def as_text(self) -> str:
        return f"{self.motif}@{self.position}:-{self.distance_from_start_codon}"


def extract_promoter_row(
    feature: CdsFeature,
    genome: dict[str, str],
    upstream_bp: int = 150,
) -> dict[str, str | int]:
    if feature.seqid not in genome:
        raise KeyError(f"Sequence {feature.seqid!r} not found in FASTA.")

    sequence = genome[feature.seqid]
    seq_len = len(sequence)

    if feature.strand == "+":
        translational_start = feature.start
        upstream_start = max(1, feature.start - upstream_bp)
        upstream_end = feature.start - 1
        promoter_sequence = sequence[upstream_start - 1 : upstream_end]
    else:
        translational_start = feature.end
        upstream_start = feature.end + 1
        upstream_end = min(seq_len, feature.end + upstream_bp)
        promoter_sequence = reverse_complement(sequence[upstream_start - 1 : upstream_end])

    tata_hits = find_motif_hits(promoter_sequence, TATA_BOX)
    minus35_hits = find_motif_hits(promoter_sequence, MINUS35_BOX)
    best_tata = best_expected_hit(tata_hits, expected_distance=10)
    best_minus35 = best_expected_hit(minus35_hits, expected_distance=35)

    return {
        "seqid": feature.seqid,
        "cds_start": feature.start,
        "cds_end": feature.end,
        "strand": feature.strand,
        "gene": feature.gene,
        "locus_tag": feature.locus_tag,
        "product": feature.product,
        "translational_start": translational_start,
        "upstream_start": upstream_start,
        "upstream_end": upstream_end,
        "upstream_length": len(promoter_sequence),
        "promoter_sequence_5to3": promoter_sequence,
        "tata_box_hits": ";".join(hit.as_text() for hit in tata_hits),
        "minus35_hits": ";".join(hit.as_text() for hit in minus35_hits),
        "best_tata_box": best_tata.as_text() if best_tata else "",
        "best_minus35_box": best_minus35.as_text() if best_minus35 else "",
    }


def find_motif_hits(sequence: str, motif: str) -> list[MotifHit]:
    hits: list[MotifHit] = []
    sequence = sequence.upper()
    motif = motif.upper()
    start = 0
    while True:
        idx = sequence.find(motif, start)
        if idx == -1:
            break
        position = idx + 1
        motif_center = position + (len(motif) - 1) / 2
        distance = round(len(sequence) - motif_center + 1)
        hits.append(MotifHit(motif=motif, position=position, distance_from_start_codon=distance))
        start = idx + 1
    return hits


def best_expected_hit(hits: list[MotifHit], expected_distance: int) -> MotifHit | None:
    if not hits:
        return None
    return min(hits, key=lambda hit: abs(hit.distance_from_start_codon - expected_distance))
