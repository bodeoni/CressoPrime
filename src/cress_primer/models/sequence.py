from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Iterator

from cress_primer.models.coordinates import CircularInterval, LinearInterval


class Topology(str, Enum):
    CIRCULAR = "circular"
    LINEAR = "linear"


class Representation(str, Enum):
    GENOME = "genome"
    GENE = "gene"
    CDS = "cds"
    FRAGMENT = "fragment"
    OTHER = "other"


@dataclass(frozen=True)
class SequenceRecord:
    id: str
    description: str
    sequence: str
    topology: Topology
    representation: Representation
    original_fasta_coordinates: LinearInterval | CircularInterval | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not self.id:
            raise ValueError("SequenceRecord.id must be non-empty")
        if not self.sequence:
            raise ValueError(f"SequenceRecord {self.id!r} has an empty sequence")
        if self.original_fasta_coordinates is None:
            object.__setattr__(
                self,
                "original_fasta_coordinates",
                LinearInterval(0, len(self.sequence)),
            )

    @property
    def length(self) -> int:
        return len(self.sequence)


@dataclass(frozen=True)
class SequenceCollection:
    records: tuple[SequenceRecord, ...]

    def __post_init__(self) -> None:
        seen: set[str] = set()
        for record in self.records:
            if record.id in seen:
                raise ValueError(f"duplicate SequenceRecord id: {record.id!r}")
            seen.add(record.id)

    def __len__(self) -> int:
        return len(self.records)

    def __iter__(self) -> Iterator[SequenceRecord]:
        return iter(self.records)

    def by_id(self, sequence_id: str) -> SequenceRecord:
        for record in self.records:
            if record.id == sequence_id:
                return record
        raise KeyError(f"no SequenceRecord with id {sequence_id!r}")

    def ids(self) -> tuple[str, ...]:
        return tuple(record.id for record in self.records)
