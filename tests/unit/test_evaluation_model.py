import pytest

from cress_primer.models.evaluation import PrimerEvaluation


def test_non_binding_record_needs_no_extra_fields():
    record = PrimerEvaluation(candidate_id="c1", sequence_id="s1", binds=False, coverage=0.5)
    assert record.position is None


def test_binding_record_requires_full_fields():
    with pytest.raises(ValueError):
        PrimerEvaluation(candidate_id="c1", sequence_id="s1", binds=True, coverage=1.0)


def test_binding_record_valid_with_all_fields():
    record = PrimerEvaluation(
        candidate_id="c1",
        sequence_id="s1",
        binds=True,
        coverage=1.0,
        position=10,
        mismatch_count=0,
        three_prime_mismatch=False,
        tm=60.0,
        gc=50.0,
        hairpin=False,
        homodimer=False,
    )
    assert record.mismatch_count == 0


def test_rejects_coverage_out_of_range():
    with pytest.raises(ValueError):
        PrimerEvaluation(candidate_id="c1", sequence_id="s1", binds=False, coverage=1.5)


def test_rejects_negative_mismatch_count():
    with pytest.raises(ValueError):
        PrimerEvaluation(
            candidate_id="c1",
            sequence_id="s1",
            binds=True,
            coverage=1.0,
            position=0,
            mismatch_count=-1,
            three_prime_mismatch=False,
            tm=60.0,
            gc=50.0,
            hairpin=False,
            homodimer=False,
        )
