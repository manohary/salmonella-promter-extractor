from __future__ import annotations

from pathlib import Path


def read_fasta(path: str | Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    current_id: str | None = None

    with Path(path).open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                current_id = line[1:].split()[0]
                records[current_id] = []
            elif current_id is None:
                raise ValueError("FASTA sequence encountered before header.")
            else:
                records[current_id].append(line.upper())

    return {record_id: "".join(parts) for record_id, parts in records.items()}


def reverse_complement(sequence: str) -> str:
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return sequence.translate(table)[::-1].upper()
