import pytest

from cress_primer.iupac import calculate_degeneracy, expand_degenerate_sequence


def test_calculate_degeneracy_concrete_sequence_is_one():
    assert calculate_degeneracy("ACGT") == 1


def test_calculate_degeneracy_single_ambiguity_code():
    assert calculate_degeneracy("ACGN") == 4  # N = 4 concrete bases
    assert calculate_degeneracy("ARGT") == 2  # R = 2 concrete bases


def test_calculate_degeneracy_multiplies_across_positions():
    assert calculate_degeneracy("RYSW") == 2 * 2 * 2 * 2  # each is a 2-way code


def test_expand_degenerate_sequence_concrete_returns_itself():
    assert expand_degenerate_sequence("ACGT") == ("ACGT",)


def test_expand_degenerate_sequence_single_ambiguity():
    assert expand_degenerate_sequence("AR") == ("AA", "AG")


def test_expand_degenerate_sequence_count_matches_calculate_degeneracy():
    seq = "ARYN"
    variants = expand_degenerate_sequence(seq)
    assert len(variants) == calculate_degeneracy(seq)
    assert len(set(variants)) == len(variants)  # all distinct


def test_calculate_degeneracy_rejects_invalid_character():
    with pytest.raises(KeyError):
        calculate_degeneracy("AC-T")
