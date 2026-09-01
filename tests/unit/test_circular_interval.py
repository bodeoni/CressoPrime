import pytest

from cress_primer.models.coordinates import CircularInterval, LinearInterval


def test_non_wrapping_interval_length():
    interval = CircularInterval(start=1800, end=1950, sequence_length=2000)
    assert not interval.wraps()
    assert interval.length() == 150


def test_wrapping_interval_crosses_origin():
    interval = CircularInterval(start=1950, end=80, sequence_length=2000)
    assert interval.wraps()
    assert interval.length() == (2000 - 1950) + 80


def test_wrapping_interval_contains_positions_on_both_sides_of_origin():
    interval = CircularInterval(start=1950, end=80, sequence_length=2000)
    assert interval.contains(1975)
    assert interval.contains(0)
    assert interval.contains(50)
    assert not interval.contains(100)
    assert not interval.contains(1900)


def test_non_wrapping_interval_contains():
    interval = CircularInterval(start=1800, end=1950, sequence_length=2000)
    assert interval.contains(1800)
    assert interval.contains(1949)
    assert not interval.contains(1950)
    assert not interval.contains(1799)


def test_split_wrapping_interval_into_two_linear_segments():
    interval = CircularInterval(start=1950, end=80, sequence_length=2000)
    segments = interval.split()
    assert segments == (LinearInterval(1950, 2000), LinearInterval(0, 80))
    assert sum(s.length() for s in segments) == interval.length()


def test_split_non_wrapping_interval_into_one_segment():
    interval = CircularInterval(start=1800, end=1950, sequence_length=2000)
    segments = interval.split()
    assert segments == (LinearInterval(1800, 1950),)


def test_zero_length_interval_when_start_equals_end():
    interval = CircularInterval(start=100, end=100, sequence_length=2000)
    assert interval.length() == 0
    assert not interval.wraps()


def test_serialization_round_trip():
    interval = CircularInterval(start=1950, end=80, sequence_length=2000)
    restored = CircularInterval.from_dict(interval.to_dict())
    assert restored == interval


@pytest.mark.parametrize(
    "start,end,sequence_length",
    [
        (-1, 10, 2000),
        (2000, 2001, 2000),
        (10, 2001, 2000),
    ],
)
def test_invalid_coordinates_are_rejected(start, end, sequence_length):
    with pytest.raises(ValueError):
        CircularInterval(start=start, end=end, sequence_length=sequence_length)


def test_invalid_sequence_length_is_rejected():
    with pytest.raises(ValueError):
        CircularInterval(start=0, end=10, sequence_length=0)
