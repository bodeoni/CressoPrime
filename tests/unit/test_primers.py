import pytest

from cress_primer.models.coordinates import CircularInterval, CoordinateSpace, LinearInterval
from cress_primer.models.primers import PrimerCandidate, PrimerPair


def make_primer(strand, sequence="ACGTACGTAC", start=0):
    return PrimerCandidate(
        id=f"primer_{strand}",
        sequence=sequence,
        strand=strand,
        binding_interval=LinearInterval(start, start + len(sequence)),
        coordinate_space=CoordinateSpace.ROTATED,
    )


def test_primer_candidate_length_matches_binding_interval():
    primer = make_primer("forward")
    assert primer.length == 10


def test_primer_candidate_rejects_invalid_strand():
    with pytest.raises(ValueError):
        PrimerCandidate(
            id="p1",
            sequence="ACGT",
            strand="sideways",
            binding_interval=LinearInterval(0, 4),
            coordinate_space=CoordinateSpace.ROTATED,
        )


def test_primer_candidate_rejects_length_mismatch():
    with pytest.raises(ValueError):
        PrimerCandidate(
            id="p1",
            sequence="ACGT",
            strand="forward",
            binding_interval=LinearInterval(0, 10),
            coordinate_space=CoordinateSpace.ROTATED,
        )


def test_primer_candidate_rejects_invalid_degeneracy():
    with pytest.raises(ValueError):
        PrimerCandidate(
            id="p1",
            sequence="ACGT",
            strand="forward",
            binding_interval=LinearInterval(0, 4),
            coordinate_space=CoordinateSpace.ROTATED,
            degeneracy=0,
        )


def test_primer_candidate_supports_circular_binding_interval():
    interval = CircularInterval(start=1990, end=5, sequence_length=2000)
    primer = PrimerCandidate(
        id="p1",
        sequence="A" * interval.length(),
        strand="forward",
        binding_interval=interval,
        coordinate_space=CoordinateSpace.ROTATED,
    )
    assert primer.binding_interval.wraps()


def test_primer_pair_requires_correct_strands():
    forward = make_primer("forward")
    reverse = make_primer("reverse", start=100)
    pair = PrimerPair(id="pair1", forward=forward, reverse=reverse)
    assert pair.forward.strand == "forward"

    with pytest.raises(ValueError):
        PrimerPair(id="pair2", forward=reverse, reverse=forward)


def test_primer_pair_product_length_from_amplicon_interval():
    forward = make_primer("forward")
    reverse = make_primer("reverse", start=100)
    pair = PrimerPair(
        id="pair1",
        forward=forward,
        reverse=reverse,
        amplicon_interval=LinearInterval(0, 110),
        wraps_origin=False,
    )
    assert pair.product_length == 110


def test_primer_pair_amplicon_type_must_match_wraps_origin():
    forward = make_primer("forward")
    reverse = make_primer("reverse", start=100)
    with pytest.raises(ValueError):
        PrimerPair(
            id="pair1",
            forward=forward,
            reverse=reverse,
            amplicon_interval=LinearInterval(0, 110),
            wraps_origin=True,
        )


def test_primer_pair_without_amplicon_has_no_product_length():
    forward = make_primer("forward")
    reverse = make_primer("reverse", start=100)
    pair = PrimerPair(id="pair1", forward=forward, reverse=reverse)
    assert pair.product_length is None
