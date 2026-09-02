import shutil

import pytest

from cress_primer.alignment.mafft import MafftNotFoundError, find_mafft, mafft_version, run_mafft

mafft_available = shutil.which("mafft") is not None
requires_mafft = pytest.mark.skipif(not mafft_available, reason="mafft is not installed")


def test_find_mafft_raises_clear_error_for_nonexistent_executable():
    with pytest.raises(MafftNotFoundError):
        find_mafft("definitely-not-a-real-mafft-binary-xyz")


def test_run_mafft_raises_clear_error_for_nonexistent_executable(tmp_path):
    fasta = tmp_path / "in.fasta"
    fasta.write_text(">a\nACGT\n")
    with pytest.raises(MafftNotFoundError):
        run_mafft(fasta, executable="definitely-not-a-real-mafft-binary-xyz")


@requires_mafft
def test_mafft_version_returns_nonempty_string():
    version = mafft_version()
    assert version
    assert version != "unknown"


@requires_mafft
def test_run_mafft_aligns_and_records_metadata(tmp_path):
    fasta = tmp_path / "in.fasta"
    fasta.write_text(">a\nACGTACGTACGT\n>b\nACGTACGTACG\n>c\nACGTACGTACGTAA\n")

    result = run_mafft(fasta)

    assert result.exit_code == 0
    assert result.version
    assert fasta.name in result.command[-1]

    # aligned output should be parseable and all sequences equal length
    from cress_primer.io.fasta import parse_fasta_text

    records = parse_fasta_text(result.alignment_fasta)
    assert {r.raw_id for r in records} == {"a", "b", "c"}
    lengths = {len(r.sequence) for r in records}
    assert len(lengths) == 1
