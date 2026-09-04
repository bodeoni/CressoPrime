import importlib.util
import json
import sys
from pathlib import Path

SCRIPT_PATH = Path(__file__).resolve().parents[2] / "scripts" / "summarize_run.py"
spec = importlib.util.spec_from_file_location("summarize_run", SCRIPT_PATH)
summarize_run = importlib.util.module_from_spec(spec)
sys.modules["summarize_run"] = summarize_run
spec.loader.exec_module(summarize_run)


def build_fake_run(tmp_path):
    rundir = tmp_path / "run1"
    stages_dir = rundir / "stages"

    def write(stage, filename, data):
        d = stages_dir / stage
        d.mkdir(parents=True, exist_ok=True)
        path = d / filename
        path.write_text(json.dumps(data))
        return f"stages/{stage}/{filename}"

    manifest = {"run_id": "run1", "stages": {}}

    validation_rel = write(
        "00_validate", "validation_report.json", {"total_input_records": 5, "retained_count": 5}
    )
    manifest["stages"]["00_validate"] = {
        "status": "completed",
        "output_paths": {"validation_report": validation_rel},
    }

    rotation_rel = write(
        "01_anchor_and_rotation",
        "rotation_report.json",
        {"retained_count": 4, "excluded_count": 1},
    )
    exclusions_rel = write(
        "01_anchor_and_rotation",
        "exclusions.json",
        [{"sequence_id": "x1", "stage": "01_anchor_and_rotation", "reason": "anchor_not_found", "detail": ""}],
    )
    manifest["stages"]["01_anchor_and_rotation"] = {
        "status": "completed",
        "output_paths": {"rotation_report": rotation_rel, "exclusions": exclusions_rel},
    }

    pairs_rel = write("08_pairing", "pairs.json", {"pair_count": 3})
    manifest["stages"]["08_pairing"] = {"status": "completed", "output_paths": {"pairs": pairs_rel}}

    predictions_summary_rel = write(
        "09_product_prediction",
        "product_predictions_summary.json",
        {"pairs_with_full_coverage": 2, "pairs_with_partial_coverage": 1},
    )
    manifest["stages"]["09_product_prediction"] = {
        "status": "completed",
        "output_paths": {"product_predictions_summary": predictions_summary_rel},
    }

    (rundir / "manifest.json").write_text(json.dumps(manifest))
    return rundir


def test_summarize_reads_key_fields(tmp_path):
    rundir = build_fake_run(tmp_path)
    summary = summarize_run.summarize(rundir)

    assert summary["input_sequence_count"] == 5
    assert summary["rotation_retained_count"] == 4
    assert summary["rotation_excluded_count"] == 1
    assert summary["exclusion_reasons"] == {"anchor_not_found": 1}
    assert summary["pair_count"] == 3
    assert summary["pairs_with_full_coverage"] == 2
    assert summary["pairs_with_partial_coverage"] == 1
    assert summary["stage_statuses"]["00_validate"] == "completed"


def test_summarize_handles_missing_stages_gracefully(tmp_path):
    rundir = tmp_path / "run_empty"
    rundir.mkdir()
    (rundir / "manifest.json").write_text(json.dumps({"run_id": "run_empty", "stages": {}}))

    summary = summarize_run.summarize(rundir)
    assert summary["stage_statuses"] == {}
    assert "pair_count" not in summary


def test_diff_summaries_reports_changed_keys():
    old = {"pair_count": 3, "candidate_count": 10, "stage_statuses": {"a": "completed"}}
    new = {"pair_count": 5, "candidate_count": 10, "stage_statuses": {"a": "failed"}}

    changes = summarize_run.diff_summaries(old, new)

    assert changes == ["pair_count: 3 -> 5"]  # stage_statuses is intentionally excluded


def test_diff_summaries_empty_when_identical():
    summary = {"pair_count": 3}
    assert summarize_run.diff_summaries(summary, dict(summary)) == []


def test_main_prints_summary_and_returns_zero(tmp_path, capsys):
    rundir = build_fake_run(tmp_path)
    exit_code = summarize_run.main([str(rundir)])
    assert exit_code == 0
    out = json.loads(capsys.readouterr().out)
    assert out["pair_count"] == 3


def test_main_diff_mode_returns_nonzero_on_changes(tmp_path, capsys):
    rundir = build_fake_run(tmp_path)
    previous_path = tmp_path / "previous.json"
    previous_path.write_text(json.dumps({"pair_count": 999}))

    exit_code = summarize_run.main([str(rundir), "--diff", str(previous_path)])

    assert exit_code == 1
    assert "pair_count: 999 -> 3" in capsys.readouterr().err


def test_main_save_writes_summary_file(tmp_path):
    rundir = build_fake_run(tmp_path)
    save_path = tmp_path / "saved.json"

    summarize_run.main([str(rundir), "--save", str(save_path)])

    assert json.loads(save_path.read_text())["pair_count"] == 3
