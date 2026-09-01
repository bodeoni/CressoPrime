from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class ExclusionRecord:
    sequence_id: str
    stage: str
    reason: str
    detail: str = ""

    def __post_init__(self) -> None:
        if not self.sequence_id:
            raise ValueError("ExclusionRecord.sequence_id must be non-empty")
        if not self.stage:
            raise ValueError("ExclusionRecord.stage must be non-empty")
        if not self.reason:
            raise ValueError("ExclusionRecord.reason must be non-empty")
