from __future__ import annotations

from dataclasses import dataclass

from cress_primer.models.coordinates import CircularInterval, CoordinateSpace, LinearInterval

_STRANDS = {"forward", "reverse"}


@dataclass(frozen=True)
class PrimerCandidate:
    id: str
    sequence: str  # may contain IUPAC degeneracy codes
    strand: str
    binding_interval: LinearInterval | CircularInterval
    coordinate_space: CoordinateSpace
    degeneracy: int = 1

    def __post_init__(self) -> None:
        if self.strand not in _STRANDS:
            raise ValueError(f"strand must be one of {_STRANDS}, got {self.strand!r}")
        if self.degeneracy < 1:
            raise ValueError(f"degeneracy must be >= 1, got {self.degeneracy}")
        if len(self.sequence) != self.binding_interval.length():
            raise ValueError(
                f"sequence length ({len(self.sequence)}) does not match "
                f"binding_interval length ({self.binding_interval.length()})"
            )

    @property
    def length(self) -> int:
        return len(self.sequence)


@dataclass(frozen=True)
class PrimerPair:
    id: str
    forward: PrimerCandidate
    reverse: PrimerCandidate
    product_size_min: int | None = None
    product_size_max: int | None = None

    def __post_init__(self) -> None:
        if self.forward.strand != "forward":
            raise ValueError(f"PrimerPair.forward must have strand='forward', got {self.forward.strand!r}")
        if self.reverse.strand != "reverse":
            raise ValueError(f"PrimerPair.reverse must have strand='reverse', got {self.reverse.strand!r}")
