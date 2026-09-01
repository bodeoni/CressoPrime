import pytest

from cress_primer.models.coordinates import (
    Coordinate,
    CoordinateSpace,
    original_to_rotated,
    rotate_position,
    rotated_to_original,
    unrotate_position,
)


def test_rotate_and_unrotate_are_inverses():
    length = 2000
    offset = 1950
    for position in (0, 50, 1949, 1950, 1999):
        rotated = rotate_position(position, offset, length)
        assert unrotate_position(rotated, offset, length) == position


def test_rotate_position_wraps_correctly():
    # offset=1950 means original position 1950 becomes rotated position 0
    assert rotate_position(1950, offset=1950, sequence_length=2000) == 0
    assert rotate_position(0, offset=1950, sequence_length=2000) == 50
    assert rotate_position(1949, offset=1950, sequence_length=2000) == 1999


def test_original_to_rotated_and_back_round_trips_via_coordinate_objects():
    original = Coordinate(space=CoordinateSpace.ORIGINAL_FASTA, sequence_id="seq1", position=1950)
    rotated = original_to_rotated(original, offset=1950, sequence_length=2000)
    assert rotated.space == CoordinateSpace.ROTATED
    assert rotated.position == 0

    back = rotated_to_original(rotated, offset=1950, sequence_length=2000)
    assert back == original


def test_original_to_rotated_rejects_wrong_space():
    rotated = Coordinate(space=CoordinateSpace.ROTATED, sequence_id="seq1", position=0)
    with pytest.raises(ValueError):
        original_to_rotated(rotated, offset=1950, sequence_length=2000)


def test_coordinate_rejects_negative_position():
    with pytest.raises(ValueError):
        Coordinate(space=CoordinateSpace.ORIGINAL_FASTA, sequence_id="seq1", position=-1)


def test_rotate_position_rejects_out_of_range():
    with pytest.raises(ValueError):
        rotate_position(2000, offset=0, sequence_length=2000)
