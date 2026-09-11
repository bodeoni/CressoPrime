import json

from cress_primer.artifacts import Artifact, hash_file
from cress_primer.config import AnalysisConfig, PairingConfig
from cress_primer.manifest import StageStatus
from cress_primer.pipeline import StageContext
from cress_primer.stages.pairing import PairingStage


def make_eval(candidate_id, mean_tm):
    return {"candidate_id": candidate_id, "aggregate": {"mean_tm": mean_tm}}


def write_artifact(tmp_path, name, data):
    path = tmp_path / f"{name}.json"
    path.write_text(json.dumps(data))
    return Artifact(name=name, path=path, content_hash=hash_file(path))


def make_context(tmp_path, config=None):
    config = config or AnalysisConfig()
    context = StageContext(run_dir=tmp_path / "run1", config=config)
    context.stage_dir(PairingStage.name).mkdir(parents=True, exist_ok=True)
    return context


def base_raw_pair(pair_id="pair_1", forward_id="fwd1", reverse_id="rev1"):
    return {
        "id": pair_id,
        "forward_id": forward_id,
        "reverse_id": reverse_id,
        "amplicon_interval": {"type": "linear", "start": 10, "end": 120},
        "wraps_origin": False,
        "product_length": 110,
        "primer3_pair_penalty": 0.15,
    }


def test_missing_input_artifacts_fails_cleanly(tmp_path):
    context = make_context(tmp_path)
    result = PairingStage().run(context, {})
    assert result.status == StageStatus.FAILED


def test_pair_within_tm_difference_is_kept(tmp_path):
    primer3_pairs = write_artifact(tmp_path, "primer3_pairs", {"pairs": [base_raw_pair()]})
    evaluations = write_artifact(
        tmp_path,
        "candidate_evaluations",
        {"candidates": [make_eval("fwd1", 60.0), make_eval("rev1", 61.0)]},
    )
    config = AnalysisConfig(pairing=PairingConfig(max_tm_difference=5.0))
    context = make_context(tmp_path, config)

    result = PairingStage().run(
        context, {"primer3_pairs": primer3_pairs, "candidate_evaluations": evaluations}
    )

    assert result.status == StageStatus.COMPLETED
    report = json.loads(result.outputs["pairs"].read_text())
    assert report["pair_count"] == 1
    pair = report["pairs"][0]
    assert pair["id"] == "pair_1"
    assert pair["forward_tm"] == 60.0
    assert pair["reverse_tm"] == 61.0
    assert pair["tm_difference"] == 1.0
    assert pair["primer3_pair_penalty"] == 0.15
    assert pair["wraps_origin"] is False
    assert pair["product_length"] == 110


def test_pair_exceeding_tm_difference_is_dropped(tmp_path):
    primer3_pairs = write_artifact(tmp_path, "primer3_pairs", {"pairs": [base_raw_pair()]})
    evaluations = write_artifact(
        tmp_path,
        "candidate_evaluations",
        {"candidates": [make_eval("fwd1", 55.0), make_eval("rev1", 65.0)]},
    )
    config = AnalysisConfig(pairing=PairingConfig(max_tm_difference=5.0))
    context = make_context(tmp_path, config)

    result = PairingStage().run(
        context, {"primer3_pairs": primer3_pairs, "candidate_evaluations": evaluations}
    )

    assert result.status == StageStatus.COMPLETED
    report = json.loads(result.outputs["pairs"].read_text())
    assert report["pair_count"] == 0
    assert any("max_tm_difference" in w for w in result.warnings)


def test_pair_with_no_binding_isolates_is_dropped(tmp_path):
    primer3_pairs = write_artifact(tmp_path, "primer3_pairs", {"pairs": [base_raw_pair()]})
    evaluations = write_artifact(
        tmp_path,
        "candidate_evaluations",
        {"candidates": [make_eval("fwd1", None), make_eval("rev1", 60.0)]},
    )
    context = make_context(tmp_path)

    result = PairingStage().run(
        context, {"primer3_pairs": primer3_pairs, "candidate_evaluations": evaluations}
    )

    assert result.status == StageStatus.COMPLETED
    report = json.loads(result.outputs["pairs"].read_text())
    assert report["pair_count"] == 0


def test_no_raw_pairs_completes_with_warning(tmp_path):
    primer3_pairs = write_artifact(tmp_path, "primer3_pairs", {"pairs": []})
    evaluations = write_artifact(tmp_path, "candidate_evaluations", {"candidates": []})
    context = make_context(tmp_path)

    result = PairingStage().run(
        context, {"primer3_pairs": primer3_pairs, "candidate_evaluations": evaluations}
    )

    assert result.status == StageStatus.COMPLETED
    assert report_pair_count(result) == 0
    assert any("primer3_design produced none" in w for w in result.warnings)


def report_pair_count(result) -> int:
    return json.loads(result.outputs["pairs"].read_text())["pair_count"]


def test_preserves_amplicon_interval_and_wraps_origin(tmp_path):
    wrapping_pair = base_raw_pair()
    wrapping_pair["wraps_origin"] = True
    wrapping_pair["amplicon_interval"] = {"type": "circular", "start": 980, "end": 20, "sequence_length": 1000}
    primer3_pairs = write_artifact(tmp_path, "primer3_pairs", {"pairs": [wrapping_pair]})
    evaluations = write_artifact(
        tmp_path,
        "candidate_evaluations",
        {"candidates": [make_eval("fwd1", 60.0), make_eval("rev1", 60.0)]},
    )
    context = make_context(tmp_path)

    result = PairingStage().run(
        context, {"primer3_pairs": primer3_pairs, "candidate_evaluations": evaluations}
    )

    report = json.loads(result.outputs["pairs"].read_text())
    pair = report["pairs"][0]
    assert pair["wraps_origin"] is True
    assert pair["amplicon_interval"]["type"] == "circular"
