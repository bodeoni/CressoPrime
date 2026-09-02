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


@dataclass(frozen=True)
class RotationCoordinateMap:
    """Maps a single sequence's positions between Stage 00's original frame and
    Stage 01's rotated/trimmed frame.

    Stage 01 produces exactly two shapes of transform, unified here rather than
    kept as separate classes: a length-preserving circular rotation (anchor
    mode, and identity for `--rotated`/linear passthrough, both offset=0) or a
    length-shortening truncation (repeat-trim, always offset=0, drops a
    trailing duplicate). Which applies is derived from whether
    original_length == rotated_length; there is no separate mode flag to keep
    in sync.
    """

    sequence_id: str
    original_length: int
    rotated_length: int
    offset: int

    def __post_init__(self) -> None:
        if self.original_length <= 0:
            raise ValueError("original_length must be > 0")
        if self.rotated_length <= 0:
            raise ValueError("rotated_length must be > 0")
        if self.rotated_length > self.original_length:
            raise ValueError("rotated_length cannot exceed original_length")
        if self._is_trim and self.offset != 0:
            raise ValueError("a length-changing (trimmed) map must have offset=0")
        if not (0 <= self.offset < self.original_length):
            raise ValueError(f"offset must be in [0, original_length), got {self.offset}")

    @property
    def _is_trim(self) -> bool:
        return self.rotated_length < self.original_length

    def to_rotated(self, coord: Coordinate) -> Coordinate:
        self._check(coord, CoordinateSpace.ORIGINAL_FASTA)
        if not (0 <= coord.position < self.original_length):
            raise ValueError(
                f"position {coord.position} out of range for original_length {self.original_length}"
            )
        if self._is_trim:
            if coord.position >= self.rotated_length:
                raise ValueError(
                    f"original position {coord.position} falls within the trimmed repeat "
                    f"for sequence {self.sequence_id!r} and has no rotated-frame position"
                )
            position = coord.position
        else:
            position = rotate_position(coord.position, self.offset, self.original_length)
        return Coordinate(space=CoordinateSpace.ROTATED, sequence_id=self.sequence_id, position=position)

    def to_original(self, coord: Coordinate) -> Coordinate:
        self._check(coord, CoordinateSpace.ROTATED)
        if not (0 <= coord.position < self.rotated_length):
            raise ValueError(
                f"position {coord.position} out of range for rotated_length {self.rotated_length}"
            )
        if self._is_trim:
            position = coord.position
        else:
            position = unrotate_position(coord.position, self.offset, self.original_length)
        return Coordinate(space=CoordinateSpace.ORIGINAL_FASTA, sequence_id=self.sequence_id, position=position)

    def _check(self, coord: Coordinate, expected_space: CoordinateSpace) -> None:
        if coord.space != expected_space:
            raise ValueError(f"expected {expected_space} coordinate, got {coord.space}")
        if coord.sequence_id != self.sequence_id:
            raise ValueError(
                f"coordinate sequence_id {coord.sequence_id!r} does not match "
                f"this map's sequence_id {self.sequence_id!r}"
            )


@dataclass(frozen=True)
class AlignmentCoordinateMap:
    """Maps a single sequence's positions between Stage 01's rotated (ungapped)
    frame and Stage 03's alignment (gapped) columns.

    Lookup tables are precomputed in __post_init__ from `aligned_sequence` —
    an alignment column with a gap has no rotated-frame position (nothing in
    this sequence occupies it); every rotated-frame position maps to exactly
    one column.
    """

    sequence_id: str
    aligned_sequence: str
    gap_char: str = "-"

    def __post_init__(self) -> None:
        rotated_to_column: list[int] = []
        column_to_rotated: list[int | None] = []
        for base in self.aligned_sequence:
            if base == self.gap_char:
                column_to_rotated.append(None)
            else:
                column_to_rotated.append(len(rotated_to_column))
                rotated_to_column.append(len(column_to_rotated) - 1)
        object.__setattr__(self, "_rotated_to_column", tuple(rotated_to_column))
        object.__setattr__(self, "_column_to_rotated", tuple(column_to_rotated))

    @property
    def ungapped_length(self) -> int:
        return len(self._rotated_to_column)

    def to_alignment(self, coord: Coordinate) -> Coordinate:
        self._check(coord, CoordinateSpace.ROTATED)
        if not (0 <= coord.position < len(self._rotated_to_column)):
            raise ValueError(
                f"position {coord.position} out of range for ungapped length "
                f"{len(self._rotated_to_column)}"
            )
        column = self._rotated_to_column[coord.position]
        return Coordinate(space=CoordinateSpace.ALIGNMENT, sequence_id=self.sequence_id, position=column)

    def to_rotated(self, coord: Coordinate) -> Coordinate:
        self._check(coord, CoordinateSpace.ALIGNMENT)
        if not (0 <= coord.position < len(self._column_to_rotated)):
            raise ValueError(
                f"column {coord.position} out of range for alignment length "
                f"{len(self._column_to_rotated)}"
            )
        rotated_position = self._column_to_rotated[coord.position]
        if rotated_position is None:
            raise ValueError(
                f"alignment column {coord.position} is a gap for sequence "
                f"{self.sequence_id!r}; no corresponding rotated-frame position"
            )
        return Coordinate(
            space=CoordinateSpace.ROTATED, sequence_id=self.sequence_id, position=rotated_position
        )

    def _check(self, coord: Coordinate, expected_space: CoordinateSpace) -> None:
        if coord.space != expected_space:
            raise ValueError(f"expected {expected_space} coordinate, got {coord.space}")
        if coord.sequence_id != self.sequence_id:
            raise ValueError(
                f"coordinate sequence_id {coord.sequence_id!r} does not match "
                f"this map's sequence_id {self.sequence_id!r}"
            )


def alignment_to_original(
    alignment_map: AlignmentCoordinateMap, rotation_map: RotationCoordinateMap, coord: Coordinate
) -> Coordinate:
    """Compose the two maps: alignment column -> rotated position -> original position."""
    return rotation_map.to_original(alignment_map.to_rotated(coord))
