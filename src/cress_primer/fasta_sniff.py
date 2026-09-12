from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from cress_primer.io.fasta import parse_fasta
from cress_primer.iupac import IUPAC_NUCLEOTIDE_CHARS

# Fast whole-file pre-flight gate: "is this even nucleotide FASTA at all"
# (protein sequence, corrupted upload, plain text). Distinct from Stage 00's
# own per-sequence "warn, don't reject" philosophy, which is about individual
# bad records inside an otherwise-legitimate multi-FASTA -- this operates one
# level up, before any stage runs.
_MAX_INVALID_FRACTION = 0.05
_VALID_CHARS = IUPAC_NUCLEOTIDE_CHARS | {"-"}


@dataclass(frozen=True)
class SniffResult:
    ok: bool
    reason: str | None = None
    record_count: int = 0
    # Quick, pre-alignment stats -- a raw scan of the upload, not the
    # normalized/aligned numbers a real run would report once it starts.
    avg_length: float = 0.0
    avg_gc_percent: float = 0.0


def sniff_fasta(path: Path) -> SniffResult:
    try:
        records = parse_fasta(path)
    except ValueError as exc:
        return SniffResult(ok=False, reason=f"not a valid FASTA file: {exc}")

    if not records:
        return SniffResult(ok=False, reason="no FASTA records found")

    total = 0
    invalid = 0
    gc = 0
    lengths: list[int] = []
    for record in records:
        sequence = record.sequence.upper()
        lengths.append(len(sequence))
        for base in sequence:
            total += 1
            if base not in _VALID_CHARS:
                invalid += 1
            elif base in ("G", "C"):
                gc += 1

    if total == 0:
        return SniffResult(ok=False, reason="FASTA records contain no sequence data", record_count=len(records))

    if invalid / total > _MAX_INVALID_FRACTION:
        return SniffResult(
            ok=False,
            reason=(
                f"{invalid / total:.0%} of characters are not valid nucleotide codes -- "
                "this doesn't look like DNA/RNA FASTA (protein sequence or corrupted file?)"
            ),
            record_count=len(records),
        )

    return SniffResult(
        ok=True,
        record_count=len(records),
        avg_length=sum(lengths) / len(lengths),
        avg_gc_percent=gc / total * 100,
    )
