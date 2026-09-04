from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class ConservedRegion:
    """A candidate conserved region in alignment-column coordinates.

    A conserved region is a candidate region, not automatically a primer-binding
    site (ARCHITECTURE.md Stage 05) — primer generation is a later stage's job.
    """

    id: str
    alignment_start: int  # inclusive
    alignment_end: int  # exclusive
    length: int
    similarity: float  # mean per-column conservation over the region, in [0, 1]
    coverage: float  # mean per-column sequence coverage over the region, in [0, 1]
    gap_fraction: float  # mean per-column gap fraction over the region, in [0, 1]
    consensus: str  # majority-base consensus, len == length
    iupac_consensus: str  # IUPAC-ambiguity consensus, len == length
    variable_positions: tuple[int, ...] = field(default_factory=tuple)  # absolute column indices
    suitability_score: float = 0.0

    def __post_init__(self) -> None:
        if not self.id:
            raise ValueError("ConservedRegion.id must be non-empty")
        if self.alignment_start < 0:
            raise ValueError(f"alignment_start must be >= 0, got {self.alignment_start}")
        if self.alignment_end <= self.alignment_start:
            raise ValueError(
                f"alignment_end ({self.alignment_end}) must be > alignment_start "
                f"({self.alignment_start})"
            )
        if self.length != self.alignment_end - self.alignment_start:
            raise ValueError("length must equal alignment_end - alignment_start")
        if len(self.consensus) != self.length:
            raise ValueError("consensus length must match region length")
        if len(self.iupac_consensus) != self.length:
            raise ValueError("iupac_consensus length must match region length")
        for field_name, value in (
            ("similarity", self.similarity),
            ("coverage", self.coverage),
            ("gap_fraction", self.gap_fraction),
        ):
            if not (0.0 <= value <= 1.0):
                raise ValueError(f"{field_name} must be in [0, 1], got {value}")
        for pos in self.variable_positions:
            if not (self.alignment_start <= pos < self.alignment_end):
                raise ValueError(
                    f"variable_positions entry {pos} is outside the region range "
                    f"[{self.alignment_start}, {self.alignment_end})"
                )
