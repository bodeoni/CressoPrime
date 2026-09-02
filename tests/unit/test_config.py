import pytest

from cress_primer.config import (
    DEFAULT_NONANUCLEOTIDE,
    AnalysisConfig,
    AnchorConfig,
    PrimerConfig,
    RepeatTrimConfig,
    RotationConfig,
    RotationMode,
    RotationQCConfig,
)
from cress_primer.models.sequence import Topology


def test_defaults_match_architecture_spec():
    config = AnalysisConfig()
    assert config.topology == Topology.CIRCULAR
    assert config.rotated_input is False
    assert config.rotation.mode == RotationMode.ANCHOR
    assert config.rotation.anchor.nonanucleotide == DEFAULT_NONANUCLEOTIDE == "TAATATTAC"
    assert config.rotation_qc.prefix_length == 20
    assert config.rotation_qc.high_exclusion_fraction_threshold == 0.20
    assert config.conservation.similarity_threshold == 0.95
    assert config.primer.min_length == 18
    assert config.primer.max_length == 22
    assert config.primer.fixed_length is None
    assert config.primer.allow_degenerate is False


def test_rotation_qc_validation():
    with pytest.raises(ValueError):
        RotationQCConfig(prefix_length=0)
    with pytest.raises(ValueError):
        RotationQCConfig(high_exclusion_fraction_threshold=1.5)
    with pytest.raises(ValueError):
        RotationQCConfig(high_exclusion_fraction_threshold=-0.1)


def test_fixed_primer_length_overrides_range():
    config = AnalysisConfig(primer=PrimerConfig(fixed_length=20))
    assert config.primer.effective_length_range == (20, 20)


def test_default_primer_length_range_used_when_no_fixed_length():
    config = AnalysisConfig()
    assert config.primer.effective_length_range == (18, 22)


def test_rotated_input_true_with_linear_topology_is_rejected():
    with pytest.raises(ValueError):
        AnalysisConfig(topology=Topology.LINEAR, rotated_input=True)


def test_rotated_input_true_with_circular_topology_is_fine():
    config = AnalysisConfig(topology=Topology.CIRCULAR, rotated_input=True)
    assert config.rotated_input is True


def test_repeat_trim_mode_requires_repeat_length():
    with pytest.raises(ValueError):
        RotationConfig(mode=RotationMode.REPEAT_TRIM, repeat_trim=RepeatTrimConfig())


def test_repeat_trim_mode_with_repeat_length_is_fine():
    config = RotationConfig(
        mode=RotationMode.REPEAT_TRIM, repeat_trim=RepeatTrimConfig(repeat_length=45)
    )
    assert config.repeat_trim.repeat_length == 45


def test_anchor_expected_position_defaults_to_zero_and_is_validated():
    assert AnchorConfig().expected_position == 0
    with pytest.raises(ValueError):
        AnchorConfig(expected_position=-1)


def test_nonanucleotide_is_normalized_to_uppercase():
    assert AnchorConfig(nonanucleotide="taatattac").nonanucleotide == "TAATATTAC"


def test_nonanucleotide_allows_iupac_degenerate_codes():
    assert AnchorConfig(nonanucleotide="TAATAYTAC").nonanucleotide == "TAATAYTAC"


def test_nonanucleotide_rejects_non_iupac_characters():
    with pytest.raises(ValueError):
        AnchorConfig(nonanucleotide="TAAT-XTAC")


def test_custom_nonanucleotide():
    config = AnalysisConfig(rotation=RotationConfig(anchor=AnchorConfig(nonanucleotide="ACTGACTGA")))
    assert config.rotation.anchor.nonanucleotide == "ACTGACTGA"


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(min_length=0, max_length=22),
        dict(min_length=25, max_length=22),
        dict(fixed_length=0),
        dict(max_degeneracy=0),
    ],
)
def test_invalid_primer_config_rejected(kwargs):
    with pytest.raises(ValueError):
        PrimerConfig(**kwargs)


def test_conservation_threshold_must_be_in_range():
    from cress_primer.config import ConservationConfig

    with pytest.raises(ValueError):
        ConservationConfig(similarity_threshold=0.0)
    with pytest.raises(ValueError):
        ConservationConfig(similarity_threshold=1.5)


def test_pairing_min_must_not_exceed_max():
    from cress_primer.config import PairingConfig

    with pytest.raises(ValueError):
        PairingConfig(product_size_min=1000, product_size_max=100)


def test_to_dict_and_from_dict_round_trip():
    config = AnalysisConfig(
        topology=Topology.CIRCULAR,
        rotation=RotationConfig(
            mode=RotationMode.REPEAT_TRIM, repeat_trim=RepeatTrimConfig(repeat_length=45)
        ),
        primer=PrimerConfig(fixed_length=20, allow_degenerate=True, max_degeneracy=4),
    )
    data = config.to_dict()
    assert data["rotation"]["mode"] == "repeat-trim"
    assert data["topology"] == "circular"

    restored = AnalysisConfig.from_dict(data)
    assert restored == config


def test_to_yaml_and_from_yaml_round_trip():
    config = AnalysisConfig()
    restored = AnalysisConfig.from_yaml(config.to_yaml())
    assert restored == config


def test_to_json_and_from_json_round_trip():
    config = AnalysisConfig(primer=PrimerConfig(fixed_length=20))
    restored = AnalysisConfig.from_json(config.to_json())
    assert restored == config
