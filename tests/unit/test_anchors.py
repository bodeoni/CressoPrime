import pytest

from cress_primer.models.anchors import Anchor, AnchorStatus, RotationDecision


def test_unique_anchor_requires_position():
    with pytest.raises(ValueError):
        Anchor(sequence_id="seq1", motif="TAATATTAC", status=AnchorStatus.UNIQUE, position=None)


def test_unique_anchor_valid():
    anchor = Anchor(sequence_id="seq1", motif="TAATATTAC", status=AnchorStatus.UNIQUE, position=42)
    assert anchor.position == 42


def test_multiple_candidates_requires_at_least_two_positions():
    with pytest.raises(ValueError):
        Anchor(
            sequence_id="seq1",
            motif="TAATATTAC",
            status=AnchorStatus.MULTIPLE_CANDIDATES,
            candidate_positions=(10,),
        )


def test_multiple_candidates_valid():
    anchor = Anchor(
        sequence_id="seq1",
        motif="TAATATTAC",
        status=AnchorStatus.MULTIPLE_CANDIDATES,
        candidate_positions=(10, 500),
    )
    assert len(anchor.candidate_positions) == 2


def test_not_found_anchor_needs_no_position():
    anchor = Anchor(sequence_id="seq1", motif="TAATATTAC", status=AnchorStatus.NOT_FOUND)
    assert anchor.position is None


def test_rotation_decision_retained_requires_offset():
    with pytest.raises(ValueError):
        RotationDecision(sequence_id="seq1", mode="anchor", retained=True, offset=None)


def test_rotation_decision_retained_with_offset():
    decision = RotationDecision(
        sequence_id="seq1", mode="anchor", retained=True, offset=42, expected_position=0
    )
    assert decision.offset == 42


def test_rotation_decision_excluded_needs_no_offset():
    decision = RotationDecision(sequence_id="seq1", mode="anchor", retained=False)
    assert decision.offset is None


def test_rotation_decision_rotated_passthrough_does_not_require_offset():
    decision = RotationDecision(sequence_id="seq1", mode="rotated_passthrough", retained=True)
    assert decision.offset is None
