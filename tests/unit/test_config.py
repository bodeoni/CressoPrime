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
    SelectionConfig,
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
    assert config.rotation_qc.max_variant_hamming_distance == 2
    assert config.conservation.similarity_threshold == 0.95
    assert config.primer.min_length == 18
    assert config.primer.max_length == 22
    assert config.primer.fixed_length is None
    assert config.primer.allow_degenerate is False
    assert config.primer.max_degenerate_positions == 3
    assert config.selection.max_forward_candidates == 50
    assert config.selection.max_reverse_candidates == 50
    assert config.ranking.max_final_pairs == 15
    assert config.ranking.three_prime_penalty_weight == 0.15


def test_rotation_qc_validation():
    with pytest.raises(ValueError):
        RotationQCConfig(prefix_length=0)
    with pytest.raises(ValueError):
        RotationQCConfig(high_exclusion_fraction_threshold=1.5)
    with pytest.raises(ValueError):
        RotationQCConfig(high_exclusion_fraction_threshold=-0.1)
    with pytest.raises(ValueError):
        RotationQCConfig(max_variant_hamming_distance=-1)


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
        dict(max_degenerate_positions=0),
    ],
)
def test_invalid_primer_config_rejected(kwargs):
    with pytest.raises(ValueError):
        PrimerConfig(**kwargs)


def test_selection_config_defaults_and_validation():
    selection = SelectionConfig()
    assert selection.max_forward_candidates == 50
    assert selection.max_reverse_candidates == 50
    assert selection.thermo_weight == 0.4
    with pytest.raises(ValueError):
        SelectionConfig(max_forward_candidates=0)
    with pytest.raises(ValueError):
        SelectionConfig(max_reverse_candidates=0)
    with pytest.raises(ValueError):
        SelectionConfig(thermo_weight=-0.1)


def test_conservation_threshold_must_be_in_range():
    from cress_primer.config import ConservationConfig

    with pytest.raises(ValueError):
        ConservationConfig(similarity_threshold=0.0)
    with pytest.raises(ValueError):
        ConservationConfig(similarity_threshold=1.5)


def test_conservation_min_region_length_defaults_and_validates():
    from cress_primer.config import ConservationConfig

    assert ConservationConfig().min_region_length == 18
    with pytest.raises(ValueError):
        ConservationConfig(min_region_length=0)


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


def test_ranking_config_defaults_and_validation():
    from cress_primer.config import RankingConfig

    weights = RankingConfig()
    assert weights.coverage_weight == 0.25
    assert weights.max_final_pairs == 15
    with pytest.raises(ValueError):
        RankingConfig(coverage_weight=-0.1)
    with pytest.raises(ValueError):
        RankingConfig(three_prime_penalty_weight=-0.1)
    with pytest.raises(ValueError):
        RankingConfig(max_final_pairs=0)


def test_ranking_config_max_final_pairs_none_is_valid():
    from cress_primer.config import RankingConfig

    assert RankingConfig(max_final_pairs=None).max_final_pairs is None


def test_ranking_config_round_trips_through_yaml():
    from cress_primer.config import RankingConfig

    config = AnalysisConfig(ranking=RankingConfig(coverage_weight=0.5, max_final_pairs=None))
    restored = AnalysisConfig.from_yaml(config.to_yaml())
    assert restored == config


def test_selection_config_round_trips_through_yaml():
    config = AnalysisConfig(selection=SelectionConfig(max_forward_candidates=30))
    restored = AnalysisConfig.from_yaml(config.to_yaml())
    assert restored == config
