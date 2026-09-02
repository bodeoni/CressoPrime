import pytest

from cress_primer.models.anchors import AnchorStatus
from cress_primer.rotation.nonanucleotide import NonanucleotideAnchorStrategy

MOTIF = "TAATATTAC"


def make_sequence(motif_position: int, total_length: int = 100, motif: str = MOTIF) -> str:
    filler = "G" * total_length
    return filler[:motif_position] + motif + filler[motif_position + len(motif) :]


def test_unique_anchor_is_located_and_rotated_to_expected_position():
    sequence = make_sequence(30)
    strategy = NonanucleotideAnchorStrategy(nonanucleotide=MOTIF, expected_position=0)

    anchor = strategy.locate("seq1", sequence)
    assert anchor.status == AnchorStatus.UNIQUE
    assert anchor.position == 30
    assert anchor.strand == "forward"

    outcome = strategy.resolve("seq1", sequence)
    assert outcome.retained
    assert outcome.offset == 30
    assert outcome.rotated_sequence.startswith(MOTIF)
    assert outcome.rotated_sequence == sequence[30:] + sequence[:30]


def test_rotation_offset_respects_nonzero_expected_position():
    sequence = make_sequence(30)
    strategy = NonanucleotideAnchorStrategy(nonanucleotide=MOTIF, expected_position=10)

    outcome = strategy.resolve("seq1", sequence)
    assert outcome.retained
    # anchor should now sit at position 10 in the rotated sequence
    assert outcome.rotated_sequence[10 : 10 + len(MOTIF)] == MOTIF


def test_not_found_is_excluded_with_no_offset():
    sequence = "G" * 100
    strategy = NonanucleotideAnchorStrategy(nonanucleotide=MOTIF)

    anchor = strategy.locate("seq1", sequence)
    assert anchor.status == AnchorStatus.NOT_FOUND
    assert anchor.position is None

    outcome = strategy.resolve("seq1", sequence)
    assert not outcome.retained
    assert outcome.exclusion_reason == "anchor_not_found"
    assert outcome.offset is None
    assert outcome.rotated_sequence is None


def test_multiple_non_overlapping_matches_are_excluded():
    filler = "G" * 100
    sequence = filler[:20] + MOTIF + filler[29:60] + MOTIF + filler[69:]
    strategy = NonanucleotideAnchorStrategy(nonanucleotide=MOTIF)

    anchor = strategy.locate("seq1", sequence)
    assert anchor.status == AnchorStatus.MULTIPLE_CANDIDATES
    assert anchor.candidate_positions == (20, 60)

    outcome = strategy.resolve("seq1", sequence)
    assert not outcome.retained
    assert outcome.exclusion_reason == "anchor_multiple_candidates"


def test_search_length_restricts_window():
    sequence = make_sequence(80)  # anchor sits outside a 50-base search window
    strategy = NonanucleotideAnchorStrategy(nonanucleotide=MOTIF, search_length=50)

    anchor = strategy.locate("seq1", sequence)
    assert anchor.status == AnchorStatus.NOT_FOUND


def test_search_length_finds_anchor_within_window():
    sequence = make_sequence(10)
    strategy = NonanucleotideAnchorStrategy(nonanucleotide=MOTIF, search_length=50)

    anchor = strategy.locate("seq1", sequence)
    assert anchor.status == AnchorStatus.UNIQUE
    assert anchor.position == 10


def test_degenerate_motif_matches_either_iupac_alternative():
    # Y = C or T at that position
    degenerate_motif = "TAATAYTAC"
    strategy = NonanucleotideAnchorStrategy(nonanucleotide=degenerate_motif)

    for concrete in ("TAATACTAC", "TAATATTAC"):
        sequence = make_sequence(25, motif=concrete)
        anchor = strategy.locate("seq1", sequence)
        assert anchor.status == AnchorStatus.UNIQUE
        assert anchor.position == 25


def test_degenerate_motif_still_excludes_when_ambiguous_across_two_positions():
    # A degenerate motif can pick up two distinct concrete variants in the same
    # sequence — still correctly excluded as multiple_candidates.
    degenerate_motif = "TAATAYTAC"
    filler = "G" * 100
    sequence = filler[:20] + "TAATACTAC" + filler[29:60] + "TAATATTAC" + filler[69:]
    strategy = NonanucleotideAnchorStrategy(nonanucleotide=degenerate_motif)

    anchor = strategy.locate("seq1", sequence)
    assert anchor.status == AnchorStatus.MULTIPLE_CANDIDATES
    assert anchor.candidate_positions == (20, 60)


def test_nonanucleotide_is_uppercased_at_construction():
    strategy = NonanucleotideAnchorStrategy(nonanucleotide="taatattac")
    assert strategy.nonanucleotide == "TAATATTAC"

    sequence = make_sequence(15)
    anchor = strategy.locate("seq1", sequence)
    assert anchor.status == AnchorStatus.UNIQUE


def test_invalid_iupac_character_rejected_at_construction():
    with pytest.raises(ValueError):
        NonanucleotideAnchorStrategy(nonanucleotide="TAAT-XTAC")
