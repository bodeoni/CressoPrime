import json
import shutil

import pytest

from cress_primer.artifacts import Artifact, hash_file
from cress_primer.config import AnalysisConfig, PairingConfig, RankingConfig
from cress_primer.manifest import StageStatus
from cress_primer.pipeline import PipelineRunner, StageContext
from cress_primer.stages.alignment import AlignmentStage
from cress_primer.stages.anchor_rotation import AnchorRotationStage
from cress_primer.stages.candidate_evaluation import CandidateEvaluationStage
from cress_primer.stages.candidate_generation import CandidateGenerationStage
from cress_primer.stages.conservation import ConservationStage
from cress_primer.stages.coordinate_mapping import CoordinateMappingStage
from cress_primer.stages.pairing import PairingStage
from cress_primer.stages.product_prediction import ProductPredictionStage
from cress_primer.stages.ranking import RankingStage
from cress_primer.stages.validate import ValidateStage

mafft_available = shutil.which("mafft") is not None
requires_mafft = pytest.mark.skipif(not mafft_available, reason="mafft is not installed")

MOTIF = "TAATATTAC"

# Defaults: tm_constraints optimal=60, min=55, max=65; gc_constraints 40-60.
PERFECT_TM = 60.0
PERFECT_GC = 50.0


def make_candidate(cid, sequence, strand, degeneracy=1, region_ids=("region_1",)):
    return {
        "id": cid,
        "sequence": sequence,
        "strand": strand,
        "length": len(sequence),
        "degeneracy": degeneracy,
        "source_region_ids": list(region_ids),
    }


def make_eval(
    candidate_id,
    strand,
    sequence,
    degeneracy,
    mismatch_count,
    hairpin,
    homodimer,
    tm,
    gc,
    seq_ids,
    three_prime_mismatch_count=0,
):
    evaluations = [
        {
            "sequence_id": sid,
            "binds": True,
            "mismatch_count": mismatch_count,
            "hairpin": hairpin,
            "homodimer": homodimer,
        }
        for sid in seq_ids
    ]
    return {
        "candidate_id": candidate_id,
        "strand": strand,
        "sequence": sequence,
        "degeneracy": degeneracy,
        "evaluations": evaluations,
        "aggregate": {
            "mean_tm": tm,
            "mean_gc": gc,
            "mean_mismatch_count": mismatch_count,
            "sequences_bound": len(seq_ids),
            "three_prime_mismatch_count": three_prime_mismatch_count,
        },
    }


def build_inputs(
    tmp_path,
    pair_product_length,
    f_degeneracy=1,
    r_degeneracy=1,
    f_mismatch=0,
    r_mismatch=0,
    f_hairpin=False,
    r_hairpin=False,
    region_similarity=1.0,
    coverage=(1, 1),
):
    fwd_seq = "ACGTACGTACGTACGTAC"  # 19nt
    rev_seq = "GCATGCATGCATGCATGC"
    pairs = [
        {
            "id": "pair_1",
            "forward_id": "fwd1",
            "reverse_id": "rev1",
            "product_length": pair_product_length,
        }
    ]
    candidates = [
        make_candidate("fwd1", fwd_seq, "forward", degeneracy=f_degeneracy),
        make_candidate("rev1", rev_seq, "reverse", degeneracy=r_degeneracy),
    ]
    evaluations = [
        make_eval("fwd1", "forward", fwd_seq, f_degeneracy, f_mismatch, f_hairpin, False, PERFECT_TM, PERFECT_GC, ["s1"]),
        make_eval("rev1", "reverse", rev_seq, r_degeneracy, r_mismatch, r_hairpin, False, PERFECT_TM, PERFECT_GC, ["s1"]),
    ]
    predictions = [
        {"pair_id": "pair_1", "sequences_predicted": coverage[0], "sequences_total": coverage[1]}
    ]
    regions = [{"id": "region_1", "similarity": region_similarity}]

    def write(name, data):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data))
        return Artifact(name=name, path=path, content_hash=hash_file(path))

    return {
        "pairs": write("pairs", {"pairs": pairs}),
        "candidates": write("candidates", {"candidates": candidates}),
        "candidate_evaluations": write("candidate_evaluations", {"candidates": evaluations}),
        "product_predictions_summary": write("product_predictions_summary", {"pairs": predictions}),
        "conserved_regions": write("conserved_regions", {"regions": regions}),
    }


def make_context(tmp_path, config=None):
    config = config or AnalysisConfig()
    context = StageContext(run_dir=tmp_path / "run1", config=config)
    context.stage_dir(RankingStage.name).mkdir(parents=True, exist_ok=True)
    return context


def get_ranking(report, pair_id):
    return next(r for r in report["rankings"] if r["pair_id"] == pair_id)


def test_perfect_pair_scores_sum_of_positive_weights(tmp_path):
    config = AnalysisConfig(pairing=PairingConfig(product_size_min=100, product_size_max=200))
    midpoint = 150
    inputs = build_inputs(tmp_path, pair_product_length=midpoint)
    context = make_context(tmp_path, config)

    result = RankingStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    report = json.loads(result.outputs["rankings"].read_text())
    ranking = get_ranking(report, "pair_1")
    c = ranking["components"]
    assert c["coverage_score"] == 1.0
    assert c["conservation_score"] == 1.0
    assert c["thermo_score"] == 1.0
    assert c["specificity_score"] == 1.0
    assert c["product_score"] == 1.0
    assert c["degeneracy_penalty"] == 0.0
    assert c["mismatch_penalty"] == 0.0
    default_weights = RankingConfig()
    expected = (
        default_weights.coverage_weight
        + default_weights.conservation_weight
        + default_weights.thermo_weight
        + default_weights.specificity_weight
        + default_weights.product_weight
    )
    assert ranking["final_score"] == pytest.approx(expected)


def test_degenerate_candidate_incurs_degeneracy_penalty(tmp_path):
    config = AnalysisConfig(pairing=PairingConfig(product_size_min=100, product_size_max=200))
    inputs = build_inputs(tmp_path, pair_product_length=150, f_degeneracy=4)
    context = make_context(tmp_path, config)

    result = RankingStage().run(context, inputs)
    report = json.loads(result.outputs["rankings"].read_text())
    c = get_ranking(report, "pair_1")["components"]
    assert c["degeneracy_penalty"] == pytest.approx(0.75)  # 1 - 1/4


def test_mismatches_incur_mismatch_penalty(tmp_path):
    config = AnalysisConfig(pairing=PairingConfig(product_size_min=100, product_size_max=200))
    inputs = build_inputs(tmp_path, pair_product_length=150, f_mismatch=2)  # fwd len 19
    context = make_context(tmp_path, config)

    result = RankingStage().run(context, inputs)
    report = json.loads(result.outputs["rankings"].read_text())
    c = get_ranking(report, "pair_1")["components"]
    assert c["mismatch_penalty"] > 0


def test_hairpin_reduces_specificity_score(tmp_path):
    config = AnalysisConfig(pairing=PairingConfig(product_size_min=100, product_size_max=200))
    inputs = build_inputs(tmp_path, pair_product_length=150, f_hairpin=True)
    context = make_context(tmp_path, config)

    result = RankingStage().run(context, inputs)
    report = json.loads(result.outputs["rankings"].read_text())
    c = get_ranking(report, "pair_1")["components"]
    assert c["specificity_score"] == 0.5


def test_partial_coverage_reduces_coverage_score(tmp_path):
    config = AnalysisConfig(pairing=PairingConfig(product_size_min=100, product_size_max=200))
    inputs = build_inputs(tmp_path, pair_product_length=150, coverage=(1, 2))
    context = make_context(tmp_path, config)

    result = RankingStage().run(context, inputs)
    report = json.loads(result.outputs["rankings"].read_text())
    c = get_ranking(report, "pair_1")["components"]
    assert c["coverage_score"] == 0.5


def test_three_prime_mismatch_incurs_three_prime_penalty(tmp_path):
    config = AnalysisConfig(pairing=PairingConfig(product_size_min=100, product_size_max=200))
    fwd_seq = "ACGTACGTACGTACGTAC"
    rev_seq = "GCATGCATGCATGCATGC"
    pairs = [{"id": "pair_1", "forward_id": "fwd1", "reverse_id": "rev1", "product_length": 150}]
    candidates = [make_candidate("fwd1", fwd_seq, "forward"), make_candidate("rev1", rev_seq, "reverse")]
    evaluations = [
        make_eval(
            "fwd1", "forward", fwd_seq, 1, 0, False, False, PERFECT_TM, PERFECT_GC, ["s1"],
            three_prime_mismatch_count=1,
        ),
        make_eval("rev1", "reverse", rev_seq, 1, 0, False, False, PERFECT_TM, PERFECT_GC, ["s1"]),
    ]
    predictions = [{"pair_id": "pair_1", "sequences_predicted": 1, "sequences_total": 1}]
    regions = [{"id": "region_1", "similarity": 1.0}]

    def write(name, data):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data))
        return Artifact(name=name, path=path, content_hash=hash_file(path))

    inputs = {
        "pairs": write("pairs", {"pairs": pairs}),
        "candidates": write("candidates", {"candidates": candidates}),
        "candidate_evaluations": write("candidate_evaluations", {"candidates": evaluations}),
        "product_predictions_summary": write("product_predictions_summary", {"pairs": predictions}),
        "conserved_regions": write("conserved_regions", {"regions": regions}),
    }
    context = make_context(tmp_path, config)

    result = RankingStage().run(context, inputs)
    report = json.loads(result.outputs["rankings"].read_text())
    c = get_ranking(report, "pair_1")["components"]
    assert c["three_prime_penalty"] == pytest.approx(0.5)  # 1 of 1 forward-bound isolate, /2 (avg w/ reverse=0)


def test_max_final_pairs_truncates_ranked_output(tmp_path):
    fwd_seq = "ACGTACGTACGTACGTAC"
    rev_seq = "GCATGCATGCATGCATGC"
    pairs = [
        {"id": f"pair_{i}", "forward_id": f"fwd{i}", "reverse_id": f"rev{i}", "product_length": 150}
        for i in range(5)
    ]
    candidates = []
    evaluations = []
    predictions = []
    for i in range(5):
        candidates.append(make_candidate(f"fwd{i}", fwd_seq, "forward"))
        candidates.append(make_candidate(f"rev{i}", rev_seq, "reverse"))
        evaluations.append(make_eval(f"fwd{i}", "forward", fwd_seq, 1, 0, False, False, PERFECT_TM, PERFECT_GC, ["s1"]))
        evaluations.append(make_eval(f"rev{i}", "reverse", rev_seq, 1, 0, False, False, PERFECT_TM, PERFECT_GC, ["s1"]))
        predictions.append({"pair_id": f"pair_{i}", "sequences_predicted": 1, "sequences_total": 1})
    regions = [{"id": "region_1", "similarity": 1.0}]

    def write(name, data):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data))
        return Artifact(name=name, path=path, content_hash=hash_file(path))

    inputs = {
        "pairs": write("pairs", {"pairs": pairs}),
        "candidates": write("candidates", {"candidates": candidates}),
        "candidate_evaluations": write("candidate_evaluations", {"candidates": evaluations}),
        "product_predictions_summary": write("product_predictions_summary", {"pairs": predictions}),
        "conserved_regions": write("conserved_regions", {"regions": regions}),
    }
    config = AnalysisConfig(
        pairing=PairingConfig(product_size_min=100, product_size_max=200),
        ranking=RankingConfig(max_final_pairs=2),
    )
    context = make_context(tmp_path, config)

    result = RankingStage().run(context, inputs)
    report = json.loads(result.outputs["rankings"].read_text())
    assert report["pair_count"] == 2
    assert report["pair_count_before_cap"] == 5
    assert len(report["rankings"]) == 2
    assert any("pair_count_before_cap" in w or "max_final_pairs" in w for w in result.warnings)


def test_max_final_pairs_none_means_unlimited(tmp_path):
    inputs = build_inputs(tmp_path, pair_product_length=150)
    config = AnalysisConfig(
        pairing=PairingConfig(product_size_min=100, product_size_max=200),
        ranking=RankingConfig(max_final_pairs=None),
    )
    context = make_context(tmp_path, config)

    result = RankingStage().run(context, inputs)
    report = json.loads(result.outputs["rankings"].read_text())
    assert report["pair_count"] == 1
    assert report["pair_count_before_cap"] == 1


def test_rankings_sorted_descending_by_final_score(tmp_path):
    # Build two pairs by writing a combined input set manually.
    fwd_seq = "ACGTACGTACGTACGTAC"
    rev_seq = "GCATGCATGCATGCATGC"
    pairs = [
        {"id": "pair_good", "forward_id": "fwd1", "reverse_id": "rev1", "product_length": 150},
        {"id": "pair_bad", "forward_id": "fwd2", "reverse_id": "rev2", "product_length": 150},
    ]
    candidates = [
        make_candidate("fwd1", fwd_seq, "forward"),
        make_candidate("rev1", rev_seq, "reverse"),
        make_candidate("fwd2", fwd_seq, "forward", degeneracy=4),
        make_candidate("rev2", rev_seq, "reverse", degeneracy=4),
    ]
    evaluations = [
        make_eval("fwd1", "forward", fwd_seq, 1, 0, False, False, PERFECT_TM, PERFECT_GC, ["s1"]),
        make_eval("rev1", "reverse", rev_seq, 1, 0, False, False, PERFECT_TM, PERFECT_GC, ["s1"]),
        make_eval("fwd2", "forward", fwd_seq, 4, 3, True, True, PERFECT_TM, PERFECT_GC, ["s1"]),
        make_eval("rev2", "reverse", rev_seq, 4, 3, True, True, PERFECT_TM, PERFECT_GC, ["s1"]),
    ]
    predictions = [
        {"pair_id": "pair_good", "sequences_predicted": 1, "sequences_total": 1},
        {"pair_id": "pair_bad", "sequences_predicted": 1, "sequences_total": 1},
    ]
    regions = [{"id": "region_1", "similarity": 1.0}]

    def write(name, data):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data))
        return Artifact(name=name, path=path, content_hash=hash_file(path))

    inputs = {
        "pairs": write("pairs", {"pairs": pairs}),
        "candidates": write("candidates", {"candidates": candidates}),
        "candidate_evaluations": write("candidate_evaluations", {"candidates": evaluations}),
        "product_predictions_summary": write("product_predictions_summary", {"pairs": predictions}),
        "conserved_regions": write("conserved_regions", {"regions": regions}),
    }
    config = AnalysisConfig(pairing=PairingConfig(product_size_min=100, product_size_max=200))
    context = make_context(tmp_path, config)

    result = RankingStage().run(context, inputs)
    report = json.loads(result.outputs["rankings"].read_text())
    assert [r["pair_id"] for r in report["rankings"]] == ["pair_good", "pair_bad"]
    assert report["rankings"][0]["final_score"] > report["rankings"][1]["final_score"]


def test_missing_input_artifacts_fails_cleanly(tmp_path):
    context = make_context(tmp_path)
    result = RankingStage().run(context, {})
    assert result.status == StageStatus.FAILED


def test_no_pairs_completes_with_warning(tmp_path):
    def write(name, data):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data))
        return Artifact(name=name, path=path, content_hash=hash_file(path))

    inputs = {
        "pairs": write("pairs", {"pairs": []}),
        "candidates": write("candidates", {"candidates": []}),
        "candidate_evaluations": write("candidate_evaluations", {"candidates": []}),
        "product_predictions_summary": write("product_predictions_summary", {"pairs": []}),
        "conserved_regions": write("conserved_regions", {"regions": []}),
    }
    context = make_context(tmp_path)

    result = RankingStage().run(context, inputs)
    assert result.status == StageStatus.COMPLETED
    assert any("no pairs" in w for w in result.warnings)


@requires_mafft
def test_end_to_end_pipeline_through_ranking(tmp_path):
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
        RankingStage(),
    ]
    manifest = PipelineRunner(stages, run_dir, config).run()

    record = manifest.stages["ranking"]
    assert record.status == StageStatus.COMPLETED
    report_path = run_dir / record.output_paths["rankings"]
    report = json.loads(report_path.read_text())
    if report["pair_count"] > 1:
        scores = [r["final_score"] for r in report["rankings"]]
        assert scores == sorted(scores, reverse=True)
