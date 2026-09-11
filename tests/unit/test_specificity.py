import pytest

from cress_primer.iupac import reverse_complement
from cress_primer.models.sequence import Topology
from cress_primer.specificity import (
    PrimerPairInput,
    check_pair_against_sequence,
    find_binding_sites,
    load_primer_pairs,
    load_target_sequences,
    run_specificity_check,
)

FWD = "ACGTACGTAC"


def write_csv(tmp_path, text):
    path = tmp_path / "pairs.csv"
    path.write_text(text)
    return path


def write_fasta(tmp_path, records):
    path = tmp_path / "sequences.fasta"
    text = "".join(f">{seq_id}\n{seq}\n" for seq_id, seq in records)
    path.write_text(text)
    return path


# ---------- load_primer_pairs ----------


def test_load_primer_pairs_reads_and_uppercases(tmp_path):
    path = write_csv(
        tmp_path,
        "pair_id,forward_sequence,reverse_sequence,extra_column\n"
        "pair_1,acgtacgtac,tgcatgcatg,ignored\n",
    )
    pairs = load_primer_pairs(path)
    assert pairs == [PrimerPairInput("pair_1", "ACGTACGTAC", "TGCATGCATG")]


def test_load_primer_pairs_missing_column_raises(tmp_path):
    path = write_csv(tmp_path, "pair_id,forward_sequence\npair_1,ACGT\n")
    with pytest.raises(ValueError, match="missing column"):
        load_primer_pairs(path)


# ---------- load_target_sequences ----------


def test_load_target_sequences_disambiguates_duplicate_ids(tmp_path):
    path = write_fasta(tmp_path, [("seq1", "ACGT"), ("seq1", "TTTT")])
    sequences = load_target_sequences(path)
    assert set(sequences) == {"seq1", "seq1_2"}


def test_load_target_sequences_empty_file_raises(tmp_path):
    path = tmp_path / "empty.fasta"
    path.write_text("")
    with pytest.raises(ValueError, match="no FASTA records"):
        load_target_sequences(path)


# ---------- find_binding_sites ----------


def test_find_binding_sites_exact_forward_match():
    sequence = "AAAA" + FWD + "TTTT"
    sites = find_binding_sites(FWD, sequence, "forward", Topology.LINEAR, max_mismatches=0)
    assert len(sites) == 1
    assert sites[0]["position"] == 4
    assert sites[0]["mismatch_count"] == 0
    assert sites[0]["wraps_origin"] is False


def test_find_binding_sites_respects_mismatch_threshold():
    sequence = "AAAA" + "ACGTACGTAG" + "TTTT"  # last base differs from FWD
    assert find_binding_sites(FWD, sequence, "forward", Topology.LINEAR, max_mismatches=0) == []
    sites = find_binding_sites(FWD, sequence, "forward", Topology.LINEAR, max_mismatches=1)
    assert len(sites) == 1
    assert sites[0]["mismatch_count"] == 1
    assert sites[0]["three_prime_mismatch"] is True


def test_find_binding_sites_reverse_strand_compares_to_reverse_complement():
    window = FWD
    sequence = "GGGG" + window + "CCCC"
    reverse_primer = reverse_complement(window)
    sites = find_binding_sites(reverse_primer, sequence, "reverse", Topology.LINEAR, max_mismatches=0)
    assert len(sites) == 1
    assert sites[0]["position"] == 4


def test_find_binding_sites_circular_wraps_origin():
    tail = "TTTTT"
    head = "GGGGG"
    sequence = tail + ("A" * 10) + head  # length 20, primer spans positions 15-4
    primer = head + tail  # sequence[15:] (head) followed by sequence[:5] (tail)
    linear_sites = find_binding_sites(primer, sequence, "forward", Topology.LINEAR, max_mismatches=0)
    circular_sites = find_binding_sites(primer, sequence, "forward", Topology.CIRCULAR, max_mismatches=0)
    assert linear_sites == []  # can't wrap on a linear sequence
    assert len(circular_sites) == 1
    assert circular_sites[0]["position"] == 15
    assert circular_sites[0]["wraps_origin"] is True


def test_find_binding_sites_primer_longer_than_sequence_returns_nothing():
    assert find_binding_sites("ACGTACGTACGTACGT", "ACGT", "forward", Topology.LINEAR, max_mismatches=5) == []


# ---------- check_pair_against_sequence ----------


def test_check_pair_finds_unique_linear_product():
    forward = "AAAAACGTAC"
    reverse = "TTTTTGCATG"  # reverse_complement("CATGCATGCA")... construct explicitly below
    template_for_reverse = reverse_complement(reverse)
    sequence = forward + ("N" * 20) + template_for_reverse
    pair = PrimerPairInput("pair_1", forward, reverse)

    result = check_pair_against_sequence(pair, "seq1", sequence, Topology.LINEAR, max_mismatches=0)

    assert result["forward_binds"] is True
    assert result["reverse_binds"] is True
    assert result["off_target_risk"] is False
    assert result["best_product"]["product_length"] == len(sequence)
    assert result["best_product"]["wraps_origin"] is False


def test_check_pair_detects_off_target_when_primer_binds_twice():
    forward = "AAAAACGTAC"
    reverse = "TTTTTGCATG"
    template_for_reverse = reverse_complement(reverse)
    # forward motif appears twice -> two forward binding sites -> off-target risk
    sequence = forward + ("N" * 10) + forward + ("N" * 10) + template_for_reverse
    pair = PrimerPairInput("pair_1", forward, reverse)

    result = check_pair_against_sequence(pair, "seq1", sequence, Topology.LINEAR, max_mismatches=0)

    assert result["forward_site_count"] == 2
    assert result["off_target_risk"] is True


def test_check_pair_wrapping_product_only_on_circular_topology():
    forward = "AAAAACGTAC"
    reverse = "TTTTTGCATG"
    template_for_reverse = reverse_complement(reverse)
    # reverse's binding site comes *before* forward's in linear order -> only
    # valid if the sequence is circular and the product wraps the origin.
    sequence = template_for_reverse + ("N" * 20) + forward
    pair = PrimerPairInput("pair_1", forward, reverse)

    linear_result = check_pair_against_sequence(pair, "seq1", sequence, Topology.LINEAR, max_mismatches=0)
    circular_result = check_pair_against_sequence(pair, "seq1", sequence, Topology.CIRCULAR, max_mismatches=0)

    assert linear_result["best_product"] is None
    assert circular_result["best_product"] is not None
    assert circular_result["best_product"]["wraps_origin"] is True


# ---------- run_specificity_check ----------


def test_run_specificity_check_writes_report_and_summary(tmp_path):
    forward = "AAAAACGTAC"
    reverse = "TTTTTGCATG"
    template_for_reverse = reverse_complement(reverse)
    sequence = forward + ("N" * 20) + template_for_reverse
    pair = PrimerPairInput("pair_1", forward, reverse)
    messages = []

    result = run_specificity_check(
        pairs=[pair],
        sequences={"seq1": sequence},
        topology=Topology.LINEAR,
        max_mismatches=0,
        outdir=tmp_path / "out",
        on_progress=messages.append,
    )

    assert result["report_path"].exists()
    assert result["summary_path"].exists()
    assert result["report"]["pair_count"] == 1
    assert any("pair_1" in m for m in messages)

    summary_text = result["summary_path"].read_text()
    assert "seq1" in summary_text


def test_run_specificity_check_requires_pairs_and_sequences(tmp_path):
    with pytest.raises(ValueError, match="no primer pairs"):
        run_specificity_check([], {"seq1": "ACGT"}, Topology.LINEAR, 0, tmp_path)
    with pytest.raises(ValueError, match="no target sequences"):
        run_specificity_check(
            [PrimerPairInput("pair_1", "ACGT", "ACGT")], {}, Topology.LINEAR, 0, tmp_path
        )
