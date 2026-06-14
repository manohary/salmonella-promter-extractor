from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from urllib.parse import unquote


@dataclass(frozen=True)
class CdsFeature:
    seqid: str
    start: int
    end: int
    strand: str
    attributes: dict[str, str]

    @property
    def gene(self) -> str:
        return self.attributes.get("gene", "")

    @property
    def locus_tag(self) -> str:
        return self.attributes.get("locus_tag", "")

    @property
    def product(self) -> str:
        return self.attributes.get("product", "")


def read_cds_features(path: str | Path) -> list[CdsFeature]:
    features: list[CdsFeature] = []

    with Path(path).open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) != 9:
                continue
            seqid, _source, feature_type, start, end, _score, strand, _phase, attrs = fields
            if feature_type != "CDS":
                continue
            if strand not in {"+", "-"}:
                continue
            features.append(
                CdsFeature(
                    seqid=seqid,
                    start=int(start),
                    end=int(end),
                    strand=strand,
                    attributes=parse_attributes(attrs),
                )
            )

    return features


def parse_attributes(text: str) -> dict[str, str]:
    attributes: dict[str, str] = {}
    for item in text.split(";"):
        if not item:
            continue
        if "=" not in item:
            continue
        key, value = item.split("=", 1)
        attributes[key] = unquote(value)
    return attributes
