from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class FastaRecord:
    raw_id: str
    description: str
    sequence: str


def parse_fasta_text(text: str) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    header: str | None = None
    seq_chunks: list[str] = []

    def flush() -> None:
        if header is None:
            return
        tokens = header.split(None, 1)
        raw_id = tokens[0] if tokens else ""
        description = tokens[1].strip() if len(tokens) > 1 else ""
        records.append(
            FastaRecord(raw_id=raw_id, description=description, sequence="".join(seq_chunks))
        )

    for line in text.splitlines():
        line = line.rstrip("\r\n")
        if not line.strip():
            continue
        if line.startswith(">"):
            flush()
            header = line[1:].strip()
            seq_chunks = []
        else:
            if header is None:
                raise ValueError("FASTA content found before the first '>' header")
            seq_chunks.append("".join(line.split()))
    flush()
    return records


def parse_fasta(path: Path) -> list[FastaRecord]:
    return parse_fasta_text(Path(path).read_text())


def write_fasta(records: list[tuple[str, str, str]], path: Path, line_width: int = 70) -> None:
    lines: list[str] = []
    for seq_id, description, sequence in records:
        header = f">{seq_id} {description}".rstrip() if description else f">{seq_id}"
        lines.append(header)
        for i in range(0, len(sequence), line_width):
            lines.append(sequence[i : i + line_width])
    Path(path).write_text("\n".join(lines) + ("\n" if lines else ""))
