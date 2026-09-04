import pytest

from cress_primer.primers.thermodynamics import (
    calculate_gc_percent,
    calculate_tm,
    has_hairpin_risk,
    has_homodimer_risk,
)


def test_calculate_gc_percent():
    assert calculate_gc_percent("GGCC") == 100.0
    assert calculate_gc_percent("AATT") == 0.0
    assert calculate_gc_percent("ACGT") == 50.0
    assert calculate_gc_percent("") == 0.0


def test_calculate_tm_increases_with_gc_content():
    low_gc = calculate_tm("AATTAATTAATTAATTAATT")
    high_gc = calculate_tm("GGCCGGCCGGCCGGCCGGCC")
    assert high_gc > low_gc


def test_calculate_tm_rejects_empty_sequence():
    with pytest.raises(ValueError):
        calculate_tm("")


def test_has_hairpin_risk_detects_complementary_stem_with_loop():
    assert has_hairpin_risk("GGGGAAACCCC") is True


def test_has_hairpin_risk_false_for_homopolymer():
    assert has_hairpin_risk("A" * 20) is False


def test_has_hairpin_risk_false_when_no_complementary_regions():
    assert has_hairpin_risk("AAAAACCCCCAAAAACCCCC") is False


def test_has_homodimer_risk_detects_self_complementary_kmer():
    assert has_homodimer_risk("AAAACCCCGGGGTTTT") is True


def test_has_homodimer_risk_false_for_homopolymer():
    assert has_homodimer_risk("A" * 20) is False


def test_has_homodimer_risk_false_for_short_sequence():
    assert has_homodimer_risk("AC") is False
