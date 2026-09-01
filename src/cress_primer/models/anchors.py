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

    sequence_id: str
    mode: str  # "anchor" | "reference" | "repeat_trim" | "rotated_passthrough"
    retained: bool
    offset: int | None = None
    expected_position: int | None = None
    evidence: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.retained and self.offset is None and self.mode != "rotated_passthrough":
            raise ValueError(
                f"retained RotationDecision for mode {self.mode!r} must record an offset"
            )
