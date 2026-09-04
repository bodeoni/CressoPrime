import pytest

from cress_primer.models.conservation import ConservedRegion


def make_region(**overrides):
    defaults = dict(
        id="region_1",
        alignment_start=10,
        alignment_end=20,
        length=10,
        similarity=0.95,
        coverage=1.0,
        gap_fraction=0.0,
        consensus="A" * 10,
        iupac_consensus="A" * 10,
        variable_positions=(11, 15),
        suitability_score=0.9,
    )
    defaults.update(overrides)
    return ConservedRegion(**defaults)


def test_valid_region_constructs():
    region = make_region()
    assert region.length == 10


def test_rejects_empty_id():
    with pytest.raises(ValueError):
        make_region(id="")


def test_rejects_end_not_greater_than_start():
    with pytest.raises(ValueError):
        make_region(alignment_start=10, alignment_end=10)


def test_rejects_length_mismatch():
    with pytest.raises(ValueError):
        make_region(length=5)


def test_rejects_consensus_length_mismatch():
    with pytest.raises(ValueError):
        make_region(consensus="AAA")


def test_rejects_iupac_consensus_length_mismatch():
    with pytest.raises(ValueError):
        make_region(iupac_consensus="AAA")


@pytest.mark.parametrize("field_name", ["similarity", "coverage", "gap_fraction"])
def test_rejects_fraction_out_of_range(field_name):
    with pytest.raises(ValueError):
        make_region(**{field_name: 1.5})
    with pytest.raises(ValueError):
        make_region(**{field_name: -0.1})


def test_rejects_variable_position_outside_region():
    with pytest.raises(ValueError):
        make_region(variable_positions=(5,))  # before alignment_start=10
    with pytest.raises(ValueError):
        make_region(variable_positions=(25,))  # at/after alignment_end=20
