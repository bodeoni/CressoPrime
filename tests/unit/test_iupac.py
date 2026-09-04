import pytest

from cress_primer.iupac import (
    count_degenerate_positions,
    is_degenerate_base,
    iupac_code_for_bases,
    reverse_complement,
)


def test_reverse_complement_simple():
    assert reverse_complement("ACGT") == "ACGT"  # palindrome
    assert reverse_complement("AACCGGTT") == "AACCGGTT"
    assert reverse_complement("GATTACA") == "TGTAATC"


def test_reverse_complement_handles_ambiguity_codes():
    assert reverse_complement("RYSWKM") == "KMWSRY"
    assert reverse_complement("N") == "N"


def test_reverse_complement_rejects_gap_character():
    with pytest.raises(KeyError):
        reverse_complement("AC-GT")


def test_iupac_code_for_bases_single_base():
    assert iupac_code_for_bases(frozenset("A")) == "A"


def test_iupac_code_for_bases_ambiguous():
    assert iupac_code_for_bases(frozenset("AG")) == "R"
    assert iupac_code_for_bases(frozenset("ACGT")) == "N"


def test_iupac_code_for_bases_empty_falls_back_to_n():
    assert iupac_code_for_bases(frozenset()) == "N"


def test_is_degenerate_base():
    assert is_degenerate_base("A") is False
    assert is_degenerate_base("R") is True
    assert is_degenerate_base("N") is True


def test_count_degenerate_positions():
    assert count_degenerate_positions("ACGT") == 0
    assert count_degenerate_positions("ARCGYT") == 2
    assert count_degenerate_positions("NNNN") == 4
