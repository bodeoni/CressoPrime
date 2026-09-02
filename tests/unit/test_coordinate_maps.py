import pytest

from cress_primer.models.coordinates import (
    AlignmentCoordinateMap,
    Coordinate,
    CoordinateSpace,
    RotationCoordinateMap,
    alignment_to_original,
)

ORIGINAL = CoordinateSpace.ORIGINAL_FASTA
ROTATED = CoordinateSpace.ROTATED
ALIGNMENT = CoordinateSpace.ALIGNMENT


# ---------- RotationCoordinateMap: circular rotation (anchor mode) ----------


def test_rotation_map_circular_round_trips():
    m = RotationCoordinateMap(sequence_id="seq1", original_length=100, rotated_length=100, offset=30)
    for pos in (0, 30, 69, 70, 99):
        original = Coordinate(ORIGINAL, "seq1", pos)
        rotated = m.to_rotated(original)
        assert rotated.space == ROTATED
        back = m.to_original(rotated)
        assert back == original


def test_rotation_map_circular_offset_matches_expected_values():
    # anchor found at original position 30 -> rotated position 0 (default expected_position=0)
    m = RotationCoordinateMap(sequence_id="seq1", original_length=100, rotated_length=100, offset=30)
    assert m.to_rotated(Coordinate(ORIGINAL, "seq1", 30)).position == 0
    assert m.to_rotated(Coordinate(ORIGINAL, "seq1", 0)).position == 70


def test_rotation_map_origin_spanning_offset_near_sequence_end():
    # offset=99 on a length-100 sequence: original position 0 (just before the
    # anchor, circularly) must wrap to a valid low rotated position, and the
    # anchor itself (position 99) maps to rotated position 0.
    m = RotationCoordinateMap(sequence_id="seq1", original_length=100, rotated_length=100, offset=99)
    assert m.to_rotated(Coordinate(ORIGINAL, "seq1", 99)).position == 0
    assert m.to_rotated(Coordinate(ORIGINAL, "seq1", 0)).position == 1
    for pos in (0, 1, 50, 98, 99):
        original = Coordinate(ORIGINAL, "seq1", pos)
        assert m.to_original(m.to_rotated(original)) == original


def test_rotation_map_identity_when_offset_zero_and_length_unchanged():
    # e.g. --rotated passthrough or linear topology
    m = RotationCoordinateMap(sequence_id="seq1", original_length=50, rotated_length=50, offset=0)
    for pos in (0, 10, 49):
        coord = Coordinate(ORIGINAL, "seq1", pos)
        assert m.to_rotated(coord).position == pos
        assert m.to_original(Coordinate(ROTATED, "seq1", pos)).position == pos


# ---------- RotationCoordinateMap: repeat-trim (length-changing) ----------


def test_rotation_map_trim_is_identity_within_retained_region():
    m = RotationCoordinateMap(sequence_id="seq1", original_length=100, rotated_length=80, offset=0)
    for pos in (0, 40, 79):
        original = Coordinate(ORIGINAL, "seq1", pos)
        rotated = m.to_rotated(original)
        assert rotated.position == pos
        assert m.to_original(rotated) == original


def test_rotation_map_trim_rejects_positions_in_trimmed_region():
    m = RotationCoordinateMap(sequence_id="seq1", original_length=100, rotated_length=80, offset=0)
    with pytest.raises(ValueError):
        m.to_rotated(Coordinate(ORIGINAL, "seq1", 80))
    with pytest.raises(ValueError):
        m.to_rotated(Coordinate(ORIGINAL, "seq1", 99))


def test_rotation_map_trim_requires_zero_offset():
    with pytest.raises(ValueError):
        RotationCoordinateMap(sequence_id="seq1", original_length=100, rotated_length=80, offset=5)


# ---------- RotationCoordinateMap: validation ----------


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(original_length=0, rotated_length=10, offset=0),
        dict(original_length=10, rotated_length=0, offset=0),
        dict(original_length=10, rotated_length=20, offset=0),  # rotated > original
        dict(original_length=10, rotated_length=10, offset=10),  # offset out of range
        dict(original_length=10, rotated_length=10, offset=-1),
    ],
)
def test_rotation_map_rejects_invalid_construction(kwargs):
    with pytest.raises(ValueError):
        RotationCoordinateMap(sequence_id="seq1", **kwargs)


def test_rotation_map_rejects_wrong_coordinate_space():
    m = RotationCoordinateMap(sequence_id="seq1", original_length=10, rotated_length=10, offset=0)
    with pytest.raises(ValueError):
        m.to_rotated(Coordinate(ROTATED, "seq1", 0))
    with pytest.raises(ValueError):
        m.to_original(Coordinate(ORIGINAL, "seq1", 0))


def test_rotation_map_rejects_mismatched_sequence_id():
    m = RotationCoordinateMap(sequence_id="seq1", original_length=10, rotated_length=10, offset=0)
    with pytest.raises(ValueError):
        m.to_rotated(Coordinate(ORIGINAL, "other", 0))


# ---------- AlignmentCoordinateMap ----------


def test_alignment_map_no_gaps_is_identity():
    m = AlignmentCoordinateMap(sequence_id="seq1", aligned_sequence="ACGT")
    for pos in range(4):
        assert m.to_alignment(Coordinate(ROTATED, "seq1", pos)).position == pos
        assert m.to_rotated(Coordinate(ALIGNMENT, "seq1", pos)).position == pos


def test_alignment_map_handles_insertion_gap_in_this_sequence():
    # this sequence has a 2-base deletion relative to the alignment width (6);
    # ungapped "ACGT" occupies columns 0,1,4,5
    m = AlignmentCoordinateMap(sequence_id="seq1", aligned_sequence="AC--GT")
    assert m.ungapped_length == 4
    assert m.to_alignment(Coordinate(ROTATED, "seq1", 0)).position == 0
    assert m.to_alignment(Coordinate(ROTATED, "seq1", 1)).position == 1
    assert m.to_alignment(Coordinate(ROTATED, "seq1", 2)).position == 4
    assert m.to_alignment(Coordinate(ROTATED, "seq1", 3)).position == 5

    assert m.to_rotated(Coordinate(ALIGNMENT, "seq1", 4)).position == 2
    with pytest.raises(ValueError):
        m.to_rotated(Coordinate(ALIGNMENT, "seq1", 2))  # gap column


def test_alignment_map_handles_leading_and_trailing_gaps():
    m = AlignmentCoordinateMap(sequence_id="seq1", aligned_sequence="--ACGT--")
    assert m.ungapped_length == 4
    assert m.to_alignment(Coordinate(ROTATED, "seq1", 0)).position == 2
    assert m.to_alignment(Coordinate(ROTATED, "seq1", 3)).position == 5
    with pytest.raises(ValueError):
        m.to_rotated(Coordinate(ALIGNMENT, "seq1", 0))
    with pytest.raises(ValueError):
        m.to_rotated(Coordinate(ALIGNMENT, "seq1", 7))


def test_alignment_map_rejects_out_of_range_positions():
    m = AlignmentCoordinateMap(sequence_id="seq1", aligned_sequence="AC--GT")
    with pytest.raises(ValueError):
        m.to_alignment(Coordinate(ROTATED, "seq1", 4))
    with pytest.raises(ValueError):
        m.to_rotated(Coordinate(ALIGNMENT, "seq1", 6))


def test_alignment_map_rejects_wrong_coordinate_space_and_mismatched_id():
    m = AlignmentCoordinateMap(sequence_id="seq1", aligned_sequence="ACGT")
    with pytest.raises(ValueError):
        m.to_alignment(Coordinate(ALIGNMENT, "seq1", 0))
    with pytest.raises(ValueError):
        m.to_rotated(Coordinate(ALIGNMENT, "other", 0))


# ---------- composed alignment -> original ----------


def test_alignment_to_original_composes_both_maps_with_snp_and_indel_and_rotation():
    # Simulates: original sequence rotated by offset=2, then aligned against a
    # longer consensus that introduces a 1-base insertion gap for this sequence.
    # original: "TACGTA" (length 6), rotated by offset=2 -> "CGTATA"
    rotation_map = RotationCoordinateMap(
        sequence_id="seq1", original_length=6, rotated_length=6, offset=2
    )
    # aligned form of the rotated sequence "CGTATA" with a gap inserted at column 3
    alignment_map = AlignmentCoordinateMap(sequence_id="seq1", aligned_sequence="CGT-ATA")

    # alignment column 0 ('C') -> rotated 0 -> original 2
    assert alignment_to_original(alignment_map, rotation_map, Coordinate(ALIGNMENT, "seq1", 0)) == Coordinate(
        ORIGINAL, "seq1", 2
    )
    # alignment column 4 ('A', the second A, rotated index 3) -> original position (3+2)%6=5
    assert alignment_to_original(alignment_map, rotation_map, Coordinate(ALIGNMENT, "seq1", 4)) == Coordinate(
        ORIGINAL, "seq1", 5
    )
    # the gap column has no original position
    with pytest.raises(ValueError):
        alignment_to_original(alignment_map, rotation_map, Coordinate(ALIGNMENT, "seq1", 3))
