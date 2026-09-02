from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any


class AnchorStatus(str, Enum):
    UNIQUE = "unique"
    NOT_FOUND = "not_found"
    MULTIPLE_CANDIDATES = "multiple_candidates"
    NOT_APPLICABLE = "not_applicable"


@dataclass(frozen=True)
class Anchor:
    sequence_id: str
    motif: str
    status: AnchorStatus
    position: int | None = None
    strand: str | None = None
    candidate_positions: tuple[int, ...] = field(default_factory=tuple)

    def __post_init__(self) -> None:
        if self.status == AnchorStatus.UNIQUE and self.position is None:
            raise ValueError("AnchorStatus.UNIQUE requires a position")
        if self.status == AnchorStatus.MULTIPLE_CANDIDATES and len(self.candidate_positions) < 2:
            raise ValueError(
                "AnchorStatus.MULTIPLE_CANDIDATES requires at least 2 candidate_positions"
            )


@dataclass(frozen=True)
class RotationDecision:
    """The Stage 01 outcome for one sequence, regardless of which rotation mode produced it."""

    # "anchor" | "reference" | "repeat-trim" (matches RotationMode.value), or one of
    # _NO_OFFSET_MODES below where no rotation was computed/applied.
    sequence_id: str
    mode: str
    retained: bool
    offset: int | None = None
    expected_position: int | None = None
    evidence: dict[str, Any] = field(default_factory=dict)

    _NO_OFFSET_MODES = frozenset({"rotated_passthrough", "not_applicable"})

    def __post_init__(self) -> None:
        if self.retained and self.offset is None and self.mode not in self._NO_OFFSET_MODES:
            raise ValueError(
                f"retained RotationDecision for mode {self.mode!r} must record an offset"
            )
