import pytest

from cress_primer.models.exclusions import ExclusionRecord


def test_exclusion_record_holds_required_fields():
    record = ExclusionRecord(
        sequence_id="seq1",
        stage="01_anchor_and_rotation",
        reason="anchor_not_found",
        detail="no occurrence of TAATATTAC found",
    )
    assert record.sequence_id == "seq1"
    assert record.reason == "anchor_not_found"


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(sequence_id="", stage="01_anchor_and_rotation", reason="anchor_not_found"),
        dict(sequence_id="seq1", stage="", reason="anchor_not_found"),
        dict(sequence_id="seq1", stage="01_anchor_and_rotation", reason=""),
    ],
)
def test_exclusion_record_requires_non_empty_reason_and_stage(kwargs):
    with pytest.raises(ValueError):
        ExclusionRecord(**kwargs)
