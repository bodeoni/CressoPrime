import pytest

from cress_primer.models.coordinates import LinearInterval


def test_linear_interval_length_and_contains():
    interval = LinearInterval(10, 30)
    assert interval.length() == 20
    assert interval.contains(10)
    assert interval.contains(29)
    assert not interval.contains(30)


def test_linear_interval_cannot_silently_wrap():
    with pytest.raises(ValueError):
        LinearInterval(start=100, end=10)


def test_linear_interval_rejects_negative_start():
    with pytest.raises(ValueError):
        LinearInterval(start=-1, end=10)


def test_zero_length_linear_interval_is_allowed():
    interval = LinearInterval(5, 5)
    assert interval.length() == 0
