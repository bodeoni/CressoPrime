from __future__ import annotations

from dataclasses import dataclass
from enum import Enum


class CoordinateSpace(str, Enum):
    ORIGINAL_FASTA = "original_fasta"
    ROTATED = "rotated"
    ALIGNMENT = "alignment"
    CIRCULAR_GENOMIC = "circular_genomic"
    PRIMER_BINDING = "primer_binding"
    AMPLICON = "amplicon"


@dataclass(frozen=True)
class Coordinate:
    """A position that always carries the coordinate space and sequence it belongs to.

    Positions are 0-based. Bare ints must never cross a stage boundary un-tagged
    (ARCHITECTURE.md 2.3) — this type is the tag.
    """

    space: CoordinateSpace
    sequence_id: str
    position: int

    def __post_init__(self) -> None:
        if self.position < 0:
            raise ValueError(f"position must be >= 0, got {self.position}")

    def in_space(self, space: CoordinateSpace) -> bool:
        return self.space == space


def rotate_position(position: int, offset: int, sequence_length: int) -> int:
    """Map an original-frame position to the rotated frame.

    offset is the number of bases the sequence was rotated by (the original position
    that now sits at rotated position 0).
    """
    if sequence_length <= 0:
        raise ValueError("sequence_length must be > 0")
    if not (0 <= position < sequence_length):
        raise ValueError(f"position {position} out of range for length {sequence_length}")
    return (position - offset) % sequence_length


def unrotate_position(position: int, offset: int, sequence_length: int) -> int:
    """Inverse of rotate_position: map a rotated-frame position back to the original frame."""
    if sequence_length <= 0:
        raise ValueError("sequence_length must be > 0")
    if not (0 <= position < sequence_length):
        raise ValueError(f"position {position} out of range for length {sequence_length}")
    return (position + offset) % sequence_length


def original_to_rotated(coord: Coordinate, offset: int, sequence_length: int) -> Coordinate:
    if coord.space != CoordinateSpace.ORIGINAL_FASTA:
        raise ValueError(f"expected ORIGINAL_FASTA coordinate, got {coord.space}")
    return Coordinate(
        space=CoordinateSpace.ROTATED,
        sequence_id=coord.sequence_id,
        position=rotate_position(coord.position, offset, sequence_length),
    )


def rotated_to_original(coord: Coordinate, offset: int, sequence_length: int) -> Coordinate:
    if coord.space != CoordinateSpace.ROTATED:
        raise ValueError(f"expected ROTATED coordinate, got {coord.space}")
    return Coordinate(
        space=CoordinateSpace.ORIGINAL_FASTA,
        sequence_id=coord.sequence_id,
        position=unrotate_position(coord.position, offset, sequence_length),
    )


@dataclass(frozen=True)
class LinearInterval:
    """A half-open [start, end) interval that can never wrap.

    Used for linear-topology sequences, where an interval crossing the origin
    is a bug, not a feature (ARCHITECTURE.md 2.4 / IMPLEMENTATION_PLAN.md M1).
    """

    start: int
    end: int

    def __post_init__(self) -> None:
        if self.start < 0:
            raise ValueError(f"start must be >= 0, got {self.start}")
        if self.end < self.start:
            raise ValueError(
                f"LinearInterval cannot wrap: end ({self.end}) < start ({self.start})"
            )

    def length(self) -> int:
        return self.end - self.start

    def contains(self, position: int) -> bool:
        return self.start <= position < self.end


@dataclass(frozen=True)
class CircularInterval:
    """An interval on a circular sequence of a known total length.

    Positions are 0-based, half-open [start, end). Convention: the interval wraps
    the origin iff end < start (e.g. start=1950, end=80 on a length-2000 sequence).
    end == start is treated as zero-length, not a full-circle interval — full-circle
    spans are out of scope until a real use case needs them.
    """

    start: int
    end: int
    sequence_length: int

    def __post_init__(self) -> None:
        if self.sequence_length <= 0:
            raise ValueError("sequence_length must be > 0")
        if not (0 <= self.start < self.sequence_length):
            raise ValueError(f"start {self.start} out of range for length {self.sequence_length}")
        if not (0 <= self.end <= self.sequence_length):
            raise ValueError(f"end {self.end} out of range for length {self.sequence_length}")

    def wraps(self) -> bool:
        return self.end < self.start

    def length(self) -> int:
        if self.wraps():
            return (self.sequence_length - self.start) + self.end
        return self.end - self.start

    def contains(self, position: int) -> bool:
        if not (0 <= position < self.sequence_length):
            return False
        if self.wraps():
            return position >= self.start or position < self.end
        return self.start <= position < self.end

    def split(self) -> tuple[LinearInterval, ...]:
        """Decompose into one or two non-wrapping linear segments."""
        if self.wraps():
            return (
                LinearInterval(self.start, self.sequence_length),
                LinearInterval(0, self.end),
            )
        return (LinearInterval(self.start, self.end),)

    def to_dict(self) -> dict:
        return {"start": self.start, "end": self.end, "sequence_length": self.sequence_length}

    @classmethod
    def from_dict(cls, data: dict) -> "CircularInterval":
        return cls(start=data["start"], end=data["end"], sequence_length=data["sequence_length"])
