import pytest

from cress_primer.models.alignment import Alignment


def test_alignment_basic_properties():
    alignment = Alignment(aligned_sequences={"a": "ACGT--", "b": "ACGTAC"})
    assert alignment.length == 6
    assert alignment.sequence_ids == ("a", "b")


def test_alignment_column_reads_across_sequences():
    alignment = Alignment(aligned_sequences={"a": "AC-T", "b": "AGGT"})
    assert alignment.column(0) == "AA"
    assert alignment.column(2) == "-G"


def test_alignment_rejects_unequal_lengths():
    with pytest.raises(ValueError):
        Alignment(aligned_sequences={"a": "ACGT", "b": "ACG"})


def test_alignment_rejects_empty():
    with pytest.raises(ValueError):
        Alignment(aligned_sequences={})
