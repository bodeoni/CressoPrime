import pytest

from cress_primer.models.amplicons import Amplicon
from cress_primer.models.coordinates import CircularInterval, LinearInterval


def test_amplicon_length_from_span():
    amplicon = Amplicon(
        pair_id="pair1",
        sequence_id="seq1",
        status="predicted",
        span=LinearInterval(100, 300),
        wraps_origin=False,
    )
    assert amplicon.length == 200


def test_amplicon_without_span_has_no_length():
    amplicon = Amplicon(pair_id="pair1", sequence_id="seq1", status="primer_missing")
    assert amplicon.length is None


def test_amplicon_wraps_origin_must_match_span():
    interval = CircularInterval(start=1950, end=80, sequence_length=2000)
    amplicon = Amplicon(
        pair_id="pair1", sequence_id="seq1", status="predicted", span=interval, wraps_origin=True
    )
    assert amplicon.length == interval.length()

    with pytest.raises(ValueError):
        Amplicon(
            pair_id="pair1",
            sequence_id="seq1",
            status="predicted",
            span=interval,
            wraps_origin=False,
        )


def test_amplicon_requires_pair_id_and_sequence_id():
    with pytest.raises(ValueError):
        Amplicon(pair_id="", sequence_id="seq1", status="predicted")
    with pytest.raises(ValueError):
        Amplicon(pair_id="pair1", sequence_id="", status="predicted")
