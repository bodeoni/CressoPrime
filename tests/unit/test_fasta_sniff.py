from cress_primer.fasta_sniff import sniff_fasta


def test_valid_dna_fasta_passes(tmp_path):
    path = tmp_path / "in.fasta"
    path.write_text(">seq1\nACGTACGTACGTNNRYSWKM\n>seq2\nACGTACGTACGT\n")

    result = sniff_fasta(path)

    assert result.ok is True
    assert result.record_count == 2


def test_empty_file_is_rejected(tmp_path):
    path = tmp_path / "empty.fasta"
    path.write_text("")

    result = sniff_fasta(path)

    assert result.ok is False
    assert "no FASTA records" in result.reason


def test_protein_like_sequence_is_rejected(tmp_path):
    path = tmp_path / "protein.fasta"
    path.write_text(">protein1\nMKVLILACLVALALARPSQFRVIGPRHPIRALVGDEA\n")

    result = sniff_fasta(path)

    assert result.ok is False
    assert "doesn't look like DNA/RNA" in result.reason


def test_non_fasta_text_is_rejected(tmp_path):
    path = tmp_path / "garbage.fasta"
    path.write_text("this is just some plain text, not a fasta file at all\n")

    result = sniff_fasta(path)

    assert result.ok is False


def test_gaps_and_lowercase_are_tolerated(tmp_path):
    path = tmp_path / "in.fasta"
    path.write_text(">seq1\nacgt--acgtACGT\n")

    result = sniff_fasta(path)

    assert result.ok is True


def test_reports_avg_length_and_gc_percent(tmp_path):
    path = tmp_path / "in.fasta"
    # seq1: 8nt, 50% GC. seq2: 4nt, 100% GC. avg length (8+4)/2=6, avg GC (4+4)/12=66.67%
    path.write_text(">seq1\nACGTACGT\n>seq2\nGCGC\n")

    result = sniff_fasta(path)

    assert result.ok is True
    assert result.avg_length == 6.0
    assert round(result.avg_gc_percent, 2) == 66.67
