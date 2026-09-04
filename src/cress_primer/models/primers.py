from __future__ import annotations

from dataclasses import dataclass, field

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
    # Which Stage 05 ConservedRegion(s) this candidate was generated from.
    # Usually one; an origin-spanning circular candidate can straddle two.
    source_region_ids: tuple[str, ...] = field(default_factory=tuple)
    # Concrete (non-degenerate) variants this sequence expands to, when
    # retained (IMPLEMENTATION_PLAN.md M11: "retain both ... where feasible").
    # Empty when not computed/retained -- not a claim that degeneracy is 1.
    concrete_variants: tuple[str, ...] = field(default_factory=tuple)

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
        if self.concrete_variants and len(self.concrete_variants) != self.degeneracy:
            raise ValueError(
                f"concrete_variants count ({len(self.concrete_variants)}) does not match "
                f"degeneracy ({self.degeneracy})"
            )

    @property
    def length(self) -> int:
        return len(self.sequence)


@dataclass(frozen=True)
class PrimerPair:
    id: str
    forward: PrimerCandidate
    reverse: PrimerCandidate
    # The predicted amplicon in the same coordinate space as both candidates
    # (alignment space, as of Stage 08). Circular iff the product wraps the
    # origin between the two primers.
    amplicon_interval: LinearInterval | CircularInterval | None = None
    wraps_origin: bool = False
    product_size_min: int | None = None
    product_size_max: int | None = None

    def __post_init__(self) -> None:
        if self.forward.strand != "forward":
            raise ValueError(f"PrimerPair.forward must have strand='forward', got {self.forward.strand!r}")
        if self.reverse.strand != "reverse":
            raise ValueError(f"PrimerPair.reverse must have strand='reverse', got {self.reverse.strand!r}")
        if self.amplicon_interval is not None:
            is_circular = isinstance(self.amplicon_interval, CircularInterval)
            if is_circular != self.wraps_origin:
                raise ValueError(
                    f"wraps_origin ({self.wraps_origin}) does not match amplicon_interval type "
                    f"({'circular' if is_circular else 'linear'})"
                )

    @property
    def product_length(self) -> int | None:
        return self.amplicon_interval.length() if self.amplicon_interval is not None else None
