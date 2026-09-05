from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from typing import Any

from cress_primer.models.anchors import Anchor


@dataclass(frozen=True)
class RotationOutcome:
    """The per-sequence result of applying a rotation strategy.

    Either retained (offset + rotated_sequence set) or excluded (exclusion_reason
    set) — never both. A sequence that can't be confidently rotated is excluded,
    never guessed at.

    `anchor` is set only by anchor-based strategies (a motif was searched for);
    other strategies (e.g. repeat-trim, which compares two windows rather than
    searching for a motif) leave it `None` and record their own evidence in
    `evidence` instead.
    """

    retained: bool
    offset: int | None = None
    rotated_sequence: str | None = None
    anchor: Anchor | None = None
    evidence: dict[str, Any] = field(default_factory=dict)
    exclusion_reason: str | None = None
    exclusion_detail: str = ""

    def __post_init__(self) -> None:
        if self.retained:
            if self.offset is None or self.rotated_sequence is None:
                raise ValueError(
                    "a retained RotationOutcome must include offset and rotated_sequence"
                )
        elif not self.exclusion_reason:
            raise ValueError("an excluded RotationOutcome must include a non-empty exclusion_reason")


class AnchorStrategy(ABC):
    """Shared interface for rotation strategies.

    Only `resolve()` is part of the shared contract — `NonanucleotideAnchorStrategy`
    additionally exposes a concrete `locate()` for the `--rotated` informational
    search, but that's specific to motif-searching strategies and isn't something
    e.g. repeat-trim (which doesn't search for anything) can meaningfully implement.
    """

    mode: str

    @abstractmethod
    def resolve(self, sequence_id: str, sequence: str) -> RotationOutcome: ...
