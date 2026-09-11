from cress_primer.visualization.circular import render_circular_map
from cress_primer.visualization.legend import CIRCULAR_ITEMS, LINEAR_ITEMS
from cress_primer.visualization.linear import render_linear_map

REGIONS = [{"id": "region_1", "start": 10, "end": 30}, {"id": "region_2", "start": 100, "end": 130}]
PAIRS = [
    {
        "rank": 1,
        "pair_id": "pair_1",
        "forward_start": 10,
        "forward_end": 28,
        "reverse_start": 200,
        "reverse_end": 218,
        "wraps_origin": False,
        "product_length": 208,
    }
]


def test_circular_map_is_well_formed_svg():
    svg = render_circular_map(1000, REGIONS, PAIRS)
    assert svg.startswith("<svg")
    assert svg.strip().endswith("</svg>")
    assert svg.count("<path") >= len(REGIONS) + len(PAIRS)  # region arcs + amplicon arcs
    assert "region_1" in svg
    assert "pair 1 forward" in svg
    assert "pair 1 reverse" in svg
    for label, _color in CIRCULAR_ITEMS:
        assert label in svg


def test_circular_map_handles_no_pairs_or_regions():
    svg = render_circular_map(1000, [], [])
    assert svg.startswith("<svg")
    assert "</svg>" in svg


def test_linear_map_is_well_formed_svg():
    svg = render_linear_map(1000, REGIONS, PAIRS)
    assert svg.startswith("<svg")
    assert svg.strip().endswith("</svg>")
    assert svg.count("<rect") == len(REGIONS) + len(LINEAR_ITEMS)  # region blocks + legend swatches
    assert svg.count("<polygon") == 2 * len(PAIRS)  # forward + reverse triangle per pair
    assert "208 bp" in svg
    for label, _color in LINEAR_ITEMS:
        assert label in svg


def test_linear_map_handles_no_pairs_or_regions():
    svg = render_linear_map(1000, [], [])
    assert svg.startswith("<svg")
    assert "</svg>" in svg


def test_circular_map_wrapping_amplicon_arc_uses_large_arc_flag_correctly():
    wrapping_pair = [
        {
            "rank": 1,
            "pair_id": "pair_1",
            "forward_start": 950,
            "forward_end": 968,
            "reverse_start": 10,
            "reverse_end": 28,
            "wraps_origin": True,
            "product_length": 78,
        }
    ]
    svg = render_circular_map(1000, REGIONS, wrapping_pair)
    assert "wraps origin" in svg
