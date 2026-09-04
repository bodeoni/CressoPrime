import json
import shutil

import pytest

from cress_primer.artifacts import Artifact, hash_file
from cress_primer.config import AnalysisConfig, PairingConfig
from cress_primer.manifest import StageStatus
from cress_primer.models.sequence import Topology
from cress_primer.pipeline import PipelineRunner, StageContext
from cress_primer.stages.alignment import AlignmentStage
from cress_primer.stages.anchor_rotation import AnchorRotationStage
from cress_primer.stages.candidate_evaluation import CandidateEvaluationStage
from cress_primer.stages.candidate_generation import CandidateGenerationStage
from cress_primer.stages.conservation import ConservationStage
from cress_primer.stages.coordinate_mapping import CoordinateMappingStage
from cress_primer.stages.pairing import PairingStage
from cress_primer.stages.product_prediction import ProductPredictionStage
from cress_primer.stages.validate import ValidateStage

mafft_available = shutil.which("mafft") is not None
requires_mafft = pytest.mark.skipif(not mafft_available, reason="mafft is not installed")

MOTIF = "TAATATTAC"


def make_binding(seq_id, binds, position=None, mismatch_count=None):
    return {
        "sequence_id": seq_id,
        "binds": binds,
        "coverage": 1.0 if binds else 0.0,
        "position": position,
        "mismatch_count": mismatch_count,
        "three_prime_mismatch": False if binds else None,
        "tm": 60.0 if binds else None,
        "gc": 50.0 if binds else None,
        "hairpin": False if binds else None,
        "homodimer": False if binds else None,
    }


def make_candidate_eval(candidate_id, strand, sequence, bindings):
    return {
        "candidate_id": candidate_id,
        "strand": strand,
        "sequence": sequence,
        "degeneracy": 1,
        "evaluations": bindings,
        "aggregate": {},
    }


def build_inputs(tmp_path, pairs, candidate_evals, rotated_lengths, exclusions):
    pairs_path = tmp_path / "pairs.json"
    pairs_path.write_text(json.dumps({"pairs": pairs}))
    evals_path = tmp_path / "candidate_evaluations.json"
    evals_path.write_text(json.dumps({"candidates": candidate_evals}))
    coord_path = tmp_path / "coordinate_maps.json"
    coord_path.write_text(
        json.dumps({"sequences": {sid: {"rotated_length": rl} for sid, rl in rotated_lengths.items()}})
    )
    excl_path = tmp_path / "exclusions.json"
    excl_path.write_text(json.dumps(exclusions))

    def art(name, path):
        return Artifact(name=name, path=path, content_hash=hash_file(path))

    return {
        "pairs": art("pairs", pairs_path),
        "candidate_evaluations": art("candidate_evaluations", evals_path),
        "coordinate_maps": art("coordinate_maps", coord_path),
        "exclusions": art("exclusions", excl_path),
    }


def make_context(tmp_path, config=None):
    config = config or AnalysisConfig()
    context = StageContext(run_dir=tmp_path / "run1", config=config)
    context.stage_dir(ProductPredictionStage.name).mkdir(parents=True, exist_ok=True)
    return context


def read_jsonl(path):
    return [json.loads(line) for line in path.read_text().splitlines() if line]


def get_pair(pairs, pair_id):
    return next(p for p in pairs if p["pair_id"] == pair_id)


def get_prediction(pair_report, seq_id):
    return next(p for p in pair_report["predictions"] if p["sequence_id"] == seq_id)


def test_predicted_status_for_clean_non_wrapping_product(tmp_path):
    pairs = [{"id": "pair_1", "forward_id": "fwd1", "reverse_id": "rev1"}]
    candidate_evals = [
        make_candidate_eval("fwd1", "forward", "A" * 18, [make_binding("s1", True, position=10, mismatch_count=0)]),
        make_candidate_eval("rev1", "reverse", "T" * 18, [make_binding("s1", True, position=100, mismatch_count=0)]),
    ]
    inputs = build_inputs(tmp_path, pairs, candidate_evals, {"s1": 1000}, exclusions=[])
    context = make_context(tmp_path)

    result = ProductPredictionStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    pairs = read_jsonl(result.outputs["product_predictions"])
    pair_report = get_pair(pairs, "pair_1")
    prediction = get_prediction(pair_report, "s1")
    assert prediction["status"] == "predicted"
    assert prediction["amplicon_length"] == (100 + 18) - 10
    assert prediction["wraps_origin"] is False
    assert pair_report["full_coverage"] is True


def test_mismatch_warning_when_either_primer_has_mismatches(tmp_path):
    pairs = [{"id": "pair_1", "forward_id": "fwd1", "reverse_id": "rev1"}]
    candidate_evals = [
        make_candidate_eval("fwd1", "forward", "A" * 18, [make_binding("s1", True, position=10, mismatch_count=1)]),
        make_candidate_eval("rev1", "reverse", "T" * 18, [make_binding("s1", True, position=100, mismatch_count=0)]),
    ]
    inputs = build_inputs(tmp_path, pairs, candidate_evals, {"s1": 1000}, exclusions=[])
    context = make_context(tmp_path)

    result = ProductPredictionStage().run(context, inputs)
    pairs = read_jsonl(result.outputs["product_predictions"])
    prediction = get_prediction(get_pair(pairs, "pair_1"), "s1")
    assert prediction["status"] == "mismatch_warning"


def test_primer_missing_when_a_primer_does_not_bind(tmp_path):
    pairs = [{"id": "pair_1", "forward_id": "fwd1", "reverse_id": "rev1"}]
    candidate_evals = [
        make_candidate_eval("fwd1", "forward", "A" * 18, [make_binding("s1", False)]),
        make_candidate_eval("rev1", "reverse", "T" * 18, [make_binding("s1", True, position=100, mismatch_count=0)]),
    ]
    inputs = build_inputs(tmp_path, pairs, candidate_evals, {"s1": 1000}, exclusions=[])
    context = make_context(tmp_path)

    result = ProductPredictionStage().run(context, inputs)
    pairs = read_jsonl(result.outputs["product_predictions"])
    pair_report = get_pair(pairs, "pair_1")
    prediction = get_prediction(pair_report, "s1")
    assert prediction["status"] == "primer_missing"
    assert prediction["amplicon_length"] is None
    assert pair_report["full_coverage"] is False


def test_orientation_invalid_when_primers_dont_form_a_sensible_product(tmp_path):
    # forward starts after reverse ends, and topology is linear -> no wrap allowed
    pairs = [{"id": "pair_1", "forward_id": "fwd1", "reverse_id": "rev1"}]
    candidate_evals = [
        make_candidate_eval("fwd1", "forward", "A" * 18, [make_binding("s1", True, position=500, mismatch_count=0)]),
        make_candidate_eval("rev1", "reverse", "T" * 18, [make_binding("s1", True, position=10, mismatch_count=0)]),
    ]
    inputs = build_inputs(tmp_path, pairs, candidate_evals, {"s1": 1000}, exclusions=[])
    context = make_context(tmp_path, AnalysisConfig(topology=Topology.LINEAR))

    result = ProductPredictionStage().run(context, inputs)
    pairs = read_jsonl(result.outputs["product_predictions"])
    prediction = get_prediction(get_pair(pairs, "pair_1"), "s1")
    assert prediction["status"] == "orientation_invalid"


def test_circular_wrap_uses_this_sequences_own_rotated_length(tmp_path):
    pairs = [{"id": "pair_1", "forward_id": "fwd1", "reverse_id": "rev1"}]
    candidate_evals = [
        make_candidate_eval("fwd1", "forward", "A" * 18, [make_binding("s1", True, position=990, mismatch_count=0)]),
        make_candidate_eval("rev1", "reverse", "T" * 18, [make_binding("s1", True, position=10, mismatch_count=0)]),
    ]
    inputs = build_inputs(tmp_path, pairs, candidate_evals, {"s1": 1000}, exclusions=[])
    context = make_context(tmp_path, AnalysisConfig(topology=Topology.CIRCULAR))

    result = ProductPredictionStage().run(context, inputs)
    pairs = read_jsonl(result.outputs["product_predictions"])
    prediction = get_prediction(get_pair(pairs, "pair_1"), "s1")
    assert prediction["status"] == "predicted"
    assert prediction["wraps_origin"] is True
    # (1000-990) + (10+18) = 10 + 28 = 38
    assert prediction["amplicon_length"] == 38


def test_partial_coverage_reflected_at_pair_and_report_level(tmp_path):
    pairs = [{"id": "pair_1", "forward_id": "fwd1", "reverse_id": "rev1"}]
    candidate_evals = [
        make_candidate_eval(
            "fwd1",
            "forward",
            "A" * 18,
            [
                make_binding("s1", True, position=10, mismatch_count=0),
                make_binding("s2", False),
            ],
        ),
        make_candidate_eval(
            "rev1",
            "reverse",
            "T" * 18,
            [
                make_binding("s1", True, position=100, mismatch_count=0),
                make_binding("s2", True, position=100, mismatch_count=0),
            ],
        ),
    ]
    inputs = build_inputs(tmp_path, pairs, candidate_evals, {"s1": 1000, "s2": 1000}, exclusions=[])
    context = make_context(tmp_path)

    result = ProductPredictionStage().run(context, inputs)
    pairs = read_jsonl(result.outputs["product_predictions"])
    pair_report = get_pair(pairs, "pair_1")
    assert pair_report["full_coverage"] is False
    assert pair_report["sequences_predicted"] == 1
    assert pair_report["sequences_total"] == 2
    summary = json.loads(result.outputs["product_predictions_summary"].read_text())
    assert summary["pairs_with_partial_coverage"] == 1
    assert any("do not produce a predicted product" in w for w in result.warnings)


def test_excluded_sequence_count_reported(tmp_path):
    pairs = []
    exclusions = [{"sequence_id": "x1", "stage": "01_anchor_and_rotation", "reason": "anchor_not_found", "detail": ""}]
    inputs = build_inputs(tmp_path, pairs, [], {"s1": 1000}, exclusions=exclusions)
    context = make_context(tmp_path)

    result = ProductPredictionStage().run(context, inputs)
    summary = json.loads(result.outputs["product_predictions_summary"].read_text())
    assert summary["excluded_sequence_count"] == 1
    assert summary["retained_sequence_count"] == 1


def test_detail_output_is_one_json_object_per_line(tmp_path):
    pairs = [
        {"id": "pair_1", "forward_id": "fwd1", "reverse_id": "rev1"},
        {"id": "pair_2", "forward_id": "fwd1", "reverse_id": "rev1"},
    ]
    candidate_evals = [
        make_candidate_eval("fwd1", "forward", "A" * 18, [make_binding("s1", True, position=10, mismatch_count=0)]),
        make_candidate_eval("rev1", "reverse", "T" * 18, [make_binding("s1", True, position=100, mismatch_count=0)]),
    ]
    inputs = build_inputs(tmp_path, pairs, candidate_evals, {"s1": 1000}, exclusions=[])
    context = make_context(tmp_path)

    result = ProductPredictionStage().run(context, inputs)

    detail_path = result.outputs["product_predictions"]
    assert detail_path.suffix == ".jsonl"
    lines = detail_path.read_text().splitlines()
    assert len(lines) == 2  # one line per pair, not one JSON document for the whole run
    parsed = [json.loads(line) for line in lines]
    assert {p["pair_id"] for p in parsed} == {"pair_1", "pair_2"}


def test_binding_records_are_trimmed_to_stage09_fields_only(tmp_path):
    # Stage 07 fields (tm, gc, hairpin, homodimer, coverage) belong to Stage
    # 07's own output and must not be duplicated into every one of
    # potentially tens of millions of per-pair-per-sequence records here.
    pairs = [{"id": "pair_1", "forward_id": "fwd1", "reverse_id": "rev1"}]
    candidate_evals = [
        make_candidate_eval("fwd1", "forward", "A" * 18, [make_binding("s1", True, position=10, mismatch_count=0)]),
        make_candidate_eval("rev1", "reverse", "T" * 18, [make_binding("s1", True, position=100, mismatch_count=0)]),
    ]
    inputs = build_inputs(tmp_path, pairs, candidate_evals, {"s1": 1000}, exclusions=[])
    context = make_context(tmp_path)

    result = ProductPredictionStage().run(context, inputs)

    parsed_pairs = read_jsonl(result.outputs["product_predictions"])
    prediction = get_prediction(get_pair(parsed_pairs, "pair_1"), "s1")
    expected_keys = {"sequence_id", "binds", "position", "mismatch_count", "three_prime_mismatch"}
    assert set(prediction["forward_binding"].keys()) == expected_keys
    assert set(prediction["reverse_binding"].keys()) == expected_keys


def test_missing_input_artifacts_fails_cleanly(tmp_path):
    context = make_context(tmp_path)
    result = ProductPredictionStage().run(context, {})
    assert result.status == StageStatus.FAILED


def test_no_pairs_completes_with_warning(tmp_path):
    inputs = build_inputs(tmp_path, [], [], {"s1": 1000}, exclusions=[])
    context = make_context(tmp_path)

    result = ProductPredictionStage().run(context, inputs)
    assert result.status == StageStatus.COMPLETED
    assert any("no pairs" in w for w in result.warnings)


@requires_mafft
def test_end_to_end_pipeline_through_product_prediction(tmp_path):
    def make_sequence(motif_position, total_length=300, motif=MOTIF):
        filler = "G" * total_length
        return filler[:motif_position] + motif + filler[motif_position + len(motif) :]

    fasta_path = tmp_path / "input.fasta"
    seqs = [make_sequence(20), make_sequence(20), make_sequence(20)]
    fasta_text = "".join(f">seq{i}\n{seq}\n" for i, seq in enumerate(seqs))
    fasta_path.write_text(fasta_text)

    run_dir = tmp_path / "run1"
    config = AnalysisConfig(pairing=PairingConfig(product_size_min=50, product_size_max=280))
    stages = [
        ValidateStage(fasta_path),
        AnchorRotationStage(),
        AlignmentStage(),
        CoordinateMappingStage(),
        ConservationStage(),
        CandidateGenerationStage(),
        CandidateEvaluationStage(),
        PairingStage(),
        ProductPredictionStage(),
    ]
    manifest = PipelineRunner(stages, run_dir, config).run()

    record = manifest.stages["09_product_prediction"]
    assert record.status == StageStatus.COMPLETED
    summary_path = run_dir / record.output_paths["product_predictions_summary"]
    summary = json.loads(summary_path.read_text())
    assert summary["retained_sequence_count"] == 3
    assert summary["excluded_sequence_count"] == 0
