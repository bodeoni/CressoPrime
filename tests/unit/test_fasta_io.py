import pytest

from cress_primer.io.fasta import FastaRecord, parse_fasta_text, write_fasta


def test_parse_single_record():
    records = parse_fasta_text(">seq1 a description\nACGT\n")
    assert records == [FastaRecord(raw_id="seq1", description="a description", sequence="ACGT")]


def test_parse_multiline_sequence_is_concatenated():
    text = ">seq1\nACGT\nACGT\nAC\n"
    records = parse_fasta_text(text)
    assert records[0].sequence == "ACGTACGTAC"


def test_parse_multiple_records():
    text = ">seq1 first\nACGT\n>seq2 second\nTTTT\n"
    records = parse_fasta_text(text)
    assert [r.raw_id for r in records] == ["seq1", "seq2"]
    assert [r.sequence for r in records] == ["ACGT", "TTTT"]


def test_parse_header_with_no_description():
    records = parse_fasta_text(">seq1\nACGT\n")
    assert records[0].description == ""


def test_parse_strips_internal_whitespace_in_sequence_lines():
    records = parse_fasta_text(">seq1\nAC GT\n")
    assert records[0].sequence == "ACGT"


def test_parse_ignores_blank_lines():
    text = ">seq1\nACGT\n\n\n>seq2\nTTTT\n"
    records = parse_fasta_text(text)
    assert len(records) == 2


def test_parse_rejects_content_before_first_header():
    with pytest.raises(ValueError):
        parse_fasta_text("ACGT\n>seq1\nACGT\n")


def test_parse_empty_text_returns_no_records():
    assert parse_fasta_text("") == []


def test_write_fasta_round_trips_through_parse(tmp_path):
    path = tmp_path / "out.fasta"
    write_fasta([("seq1", "desc one", "ACGT" * 20)], path)
    records = parse_fasta_text(path.read_text())
    assert len(records) == 1
    assert records[0].raw_id == "seq1"
    assert records[0].description == "desc one"
    assert records[0].sequence == "ACGT" * 20


def test_write_fasta_wraps_long_sequences(tmp_path):
    path = tmp_path / "out.fasta"
    write_fasta([("seq1", "", "A" * 150)], path, line_width=70)
    lines = path.read_text().splitlines()
    assert lines[0] == ">seq1"
    assert len(lines[1]) == 70
    assert len(lines[2]) == 70
    assert len(lines[3]) == 10
