from __future__ import annotations

from dataclasses import dataclass

from cress_primer.models.coordinates import CircularInterval, LinearInterval


@dataclass(frozen=True)
class Amplicon:
    pair_id: str
    sequence_id: str
    status: str  # e.g. "predicted" | "primer_missing" | "orientation_invalid" | "mismatch_warning"
    span: LinearInterval | CircularInterval | None = None
    wraps_origin: bool = False

    def __post_init__(self) -> None:
        if not self.pair_id:
            raise ValueError("Amplicon.pair_id must be non-empty")
        if not self.sequence_id:
            raise ValueError("Amplicon.sequence_id must be non-empty")
        if isinstance(self.span, CircularInterval) and self.span.wraps() != self.wraps_origin:
            raise ValueError(
                f"wraps_origin ({self.wraps_origin}) does not match span.wraps() "
                f"({self.span.wraps()})"
            )

    @property
    def length(self) -> int | None:
        return self.span.length() if self.span is not None else None
