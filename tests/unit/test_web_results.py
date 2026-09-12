import json

from cress_primer.web.results import build_exclusions_view, build_pairs_view


def _write(path, data):
    path.write_text(json.dumps(data))


def test_build_pairs_view_enriches_report_with_thermo_fields(tmp_path):
    report_dir = tmp_path / "stages" / "10_visualization_and_report"
    pairing_dir = tmp_path / "stages" / "08_pairing"
    design_dir = tmp_path / "stages" / "primer3_design"
    report_dir.mkdir(parents=True)
    pairing_dir.mkdir(parents=True)
    design_dir.mkdir(parents=True)

    _write(
        report_dir / "report.json",
        {
            "pairs": [
                {
                    "rank": 1,
                    "pair_id": "pair_1",
                    "forward_sequence": "ACGT",
                    "reverse_sequence": "TGCA",
                    "product_length": 100,
                    "final_penalty": 0.2,
                }
            ]
        },
    )
    _write(
        pairing_dir / "pairs.json",
        {"pairs": [{"id": "pair_1", "forward_id": "fwd_1", "reverse_id": "rev_1"}]},
    )
    _write(
        design_dir / "candidates.json",
        {
            "candidates": [
                {"id": "fwd_1", "primer3_tm": 59.9, "primer3_gc_percent": 50.0, "primer3_hairpin_th": 0.0,
                 "primer3_self_any_th": 0.0, "primer3_end_stability": 1.0},
                {"id": "rev_1", "primer3_tm": 60.1, "primer3_gc_percent": 55.0, "primer3_hairpin_th": 2.0,
                 "primer3_self_any_th": 1.0, "primer3_end_stability": 1.5},
            ]
        },
    )

    rows = build_pairs_view(tmp_path)

    assert len(rows) == 1
    row = rows[0]
    assert row["pair_id"] == "pair_1"
    assert row["forward_primer3_tm"] == 59.9
    assert row["reverse_primer3_tm"] == 60.1
    assert row["forward_primer3_gc_percent"] == 50.0
    assert row["reverse_primer3_hairpin_th"] == 2.0


def test_build_pairs_view_missing_report_returns_empty(tmp_path):
    assert build_pairs_view(tmp_path) == []


def test_build_pairs_view_tolerates_missing_pairing_or_candidates(tmp_path):
    report_dir = tmp_path / "stages" / "10_visualization_and_report"
    report_dir.mkdir(parents=True)
    _write(report_dir / "report.json", {"pairs": [{"pair_id": "pair_1", "rank": 1}]})

    rows = build_pairs_view(tmp_path)

    assert len(rows) == 1
    assert rows[0]["forward_primer3_tm"] is None


def test_build_exclusions_view_reads_stage_01_exclusions(tmp_path):
    stage_dir = tmp_path / "stages" / "01_anchor_and_rotation"
    stage_dir.mkdir(parents=True)
    _write(
        stage_dir / "exclusions.json",
        [{"sequence_id": "seq3", "stage": "01_anchor_and_rotation", "reason": "no_anchor_match", "detail": "x"}],
    )

    rows = build_exclusions_view(tmp_path)

    assert len(rows) == 1
    assert rows[0]["sequence_id"] == "seq3"


def test_build_exclusions_view_missing_file_returns_empty(tmp_path):
    assert build_exclusions_view(tmp_path) == []
