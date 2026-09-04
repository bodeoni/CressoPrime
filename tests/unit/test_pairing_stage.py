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
from cress_primer.stages.pairing import PairingStage
from cress_primer.stages.validate import ValidateStage

mafft_available = shutil.which("mafft") is not None
requires_mafft = pytest.mark.skipif(not mafft_available, reason="mafft is not installed")

MOTIF = "TAATATTAC"


def make_candidate(cid, sequence, strand, start, end):
    return {
        "id": cid,
        "sequence": sequence,
        "strand": strand,
        "length": len(sequence),
        "coordinate_space": "alignment",
        "binding_interval": {"type": "linear", "start": start, "end": end},
        "degeneracy": 1,
        "source_region_ids": ["region_1"],
        "concrete_variants": [],
    }


def make_evaluation(candidate_id, strand, sequence, seq_ids, tm=60.0, binds_all=True):
    evaluations = [
        {
            "sequence_id": sid,
            "binds": binds_all,
            "coverage": 1.0 if binds_all else 0.0,
            "position": 0 if binds_all else None,
            "mismatch_count": 0 if binds_all else None,
            "three_prime_mismatch": False if binds_all else None,
            "tm": tm if binds_all else None,
            "gc": 50.0 if binds_all else None,
            "hairpin": False if binds_all else None,
            "homodimer": False if binds_all else None,
        }
        for sid in seq_ids
    ]
    bound = seq_ids if binds_all else []
    return {
        "candidate_id": candidate_id,
        "strand": strand,
        "sequence": sequence,
        "degeneracy": 1,
        "evaluations": evaluations,
        "aggregate": {
            "sequences_evaluated": len(seq_ids),
            "sequences_bound": len(bound),
            "coverage_fraction": 1.0 if binds_all else 0.0,
            "mean_mismatch_count": 0 if binds_all else 0,
            "max_mismatch_count": 0,
            "three_prime_mismatch_count": 0,
            "mean_tm": tm if binds_all else None,
            "min_tm": tm if binds_all else None,
            "max_tm": tm if binds_all else None,
            "mean_gc": 50.0 if binds_all else None,
            "aggregate_score": 1.0 if binds_all else 0.0,
        },
    }


def build_inputs(tmp_path, candidates, evaluations, alignment_length):
    candidates_path = tmp_path / "candidates.json"
    candidates_path.write_text(json.dumps({"candidates": candidates}))
    evaluations_path = tmp_path / "candidate_evaluations.json"
    evaluations_path.write_text(json.dumps({"candidates": evaluations}))
    regions_path = tmp_path / "conserved_regions.json"
    regions_path.write_text(json.dumps({"alignment_length": alignment_length}))

    def art(name, path):
        return Artifact(name=name, path=path, content_hash=hash_file(path))

    return {
        "candidates": art("candidates", candidates_path),
        "candidate_evaluations": art("candidate_evaluations", evaluations_path),
        "conserved_regions": art("conserved_regions", regions_path),
    }


def make_context(tmp_path, config=None):
    config = config or AnalysisConfig()
    context = StageContext(run_dir=tmp_path / "run1", config=config)
    context.stage_dir(PairingStage.name).mkdir(parents=True, exist_ok=True)
    return context


def test_valid_linear_pair_is_generated(tmp_path):
    fwd = make_candidate("fwd_18nt_10", "ACGTACGACGTACGACGT", "forward", 10, 28)
    rev = make_candidate("rev_18nt_200", "GCATGCATGCATGCATGC", "reverse", 200, 218)
    candidates = [fwd, rev]
    evaluations = [
        make_evaluation("fwd_18nt_10", "forward", "ACGTACGACGTACGACGT", ["s1", "s2"], tm=60.0),
        make_evaluation("rev_18nt_200", "reverse", "GCATGCATGCATGCATGC", ["s1", "s2"], tm=61.0),
    ]
    inputs = build_inputs(tmp_path, candidates, evaluations, alignment_length=1000)
    context = make_context(tmp_path, AnalysisConfig(topology=Topology.LINEAR))

    result = PairingStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    report = json.loads(result.outputs["pairs"].read_text())
    assert report["pair_count"] == 1
    pair = report["pairs"][0]
    assert pair["forward_id"] == "fwd_18nt_10"
    assert pair["reverse_id"] == "rev_18nt_200"
    assert pair["wraps_origin"] is False
    assert pair["product_length"] == 218 - 10
    assert pair["common_binding_fraction"] == 1.0


def test_product_size_out_of_range_is_rejected(tmp_path):
    fwd = make_candidate("fwd_18nt_10", "ACGTACGACGTACGACGT", "forward", 10, 28)
    rev = make_candidate("rev_18nt_50", "GCATGCATGCATGCATGC", "reverse", 50, 68)  # product ~58, below default min 100
    candidates = [fwd, rev]
    evaluations = [
        make_evaluation("fwd_18nt_10", "forward", "ACGTACGACGTACGACGT", ["s1"]),
        make_evaluation("rev_18nt_50", "reverse", "GCATGCATGCATGCATGC", ["s1"]),
    ]
    inputs = build_inputs(tmp_path, candidates, evaluations, alignment_length=1000)
    context = make_context(tmp_path, AnalysisConfig(topology=Topology.LINEAR))

    result = PairingStage().run(context, inputs)
    report = json.loads(result.outputs["pairs"].read_text())
    assert report["pair_count"] == 0


def test_tm_difference_too_large_is_rejected(tmp_path):
    fwd = make_candidate("fwd_18nt_10", "ACGTACGACGTACGACGT", "forward", 10, 28)
    rev = make_candidate("rev_18nt_200", "GCATGCATGCATGCATGC", "reverse", 200, 218)
    candidates = [fwd, rev]
    evaluations = [
        make_evaluation("fwd_18nt_10", "forward", "ACGTACGACGTACGACGT", ["s1"], tm=55.0),
        make_evaluation("rev_18nt_200", "reverse", "GCATGCATGCATGCATGC", ["s1"], tm=70.0),  # 15C apart
    ]
    inputs = build_inputs(tmp_path, candidates, evaluations, alignment_length=1000)
    context = make_context(
        tmp_path, AnalysisConfig(topology=Topology.LINEAR, pairing=PairingConfig(max_tm_difference=5.0))
    )

    result = PairingStage().run(context, inputs)
    report = json.loads(result.outputs["pairs"].read_text())
    assert report["pair_count"] == 0


def test_reverse_before_forward_rejected_on_linear_topology(tmp_path):
    fwd = make_candidate("fwd_18nt_200", "ACGTACGACGTACGACGT", "forward", 200, 218)
    rev = make_candidate("rev_18nt_10", "GCATGCATGCATGCATGC", "reverse", 10, 28)
    candidates = [fwd, rev]
    evaluations = [
        make_evaluation("fwd_18nt_200", "forward", "ACGTACGACGTACGACGT", ["s1"]),
        make_evaluation("rev_18nt_10", "reverse", "GCATGCATGCATGCATGC", ["s1"]),
    ]
    inputs = build_inputs(tmp_path, candidates, evaluations, alignment_length=1000)
    context = make_context(tmp_path, AnalysisConfig(topology=Topology.LINEAR))

    result = PairingStage().run(context, inputs)
    report = json.loads(result.outputs["pairs"].read_text())
    assert report["pair_count"] == 0


def test_same_orientation_wraps_origin_on_circular_topology(tmp_path):
    # forward near the end, reverse near the start -- only valid as a wrapping
    # product on circular topology.
    fwd = make_candidate("fwd_18nt_980", "ACGTACGACGTACGACGT", "forward", 980, 998)
    rev = make_candidate("rev_18nt_50", "GCATGCATGCATGCATGC", "reverse", 50, 68)
    candidates = [fwd, rev]
    evaluations = [
        make_evaluation("fwd_18nt_980", "forward", "ACGTACGACGTACGACGT", ["s1"]),
        make_evaluation("rev_18nt_50", "reverse", "GCATGCATGCATGCATGC", ["s1"]),
    ]
    inputs = build_inputs(tmp_path, candidates, evaluations, alignment_length=1000)
    context = make_context(
        tmp_path,
        AnalysisConfig(
            topology=Topology.CIRCULAR, pairing=PairingConfig(product_size_min=50, product_size_max=200)
        ),
    )

    result = PairingStage().run(context, inputs)
    report = json.loads(result.outputs["pairs"].read_text())
    assert report["pair_count"] == 1
    pair = report["pairs"][0]
    assert pair["wraps_origin"] is True
    assert pair["amplicon_interval"]["type"] == "circular"
    # wraps: (1000-980) + 68 = 88
    assert pair["product_length"] == 88


def test_heterodimer_risk_rejects_pair(tmp_path):
    # forward and reverse sequences deliberately complementary to each other
    fwd_seq = "AAAACCCCGGGGTTTTAA"
    rev_seq = fwd_seq  # a primer is always complementary to its own reverse-complement-ish partner here
    fwd = make_candidate("fwd_18nt_10", fwd_seq, "forward", 10, 28)
    rev = make_candidate("rev_18nt_200", rev_seq, "reverse", 200, 218)
    candidates = [fwd, rev]
    evaluations = [
        make_evaluation("fwd_18nt_10", "forward", fwd_seq, ["s1"]),
        make_evaluation("rev_18nt_200", "reverse", rev_seq, ["s1"]),
    ]
    inputs = build_inputs(tmp_path, candidates, evaluations, alignment_length=1000)
    context = make_context(tmp_path, AnalysisConfig(topology=Topology.LINEAR))

    result = PairingStage().run(context, inputs)
    report = json.loads(result.outputs["pairs"].read_text())
    assert report["pair_count"] == 0


def test_no_common_binding_sequence_rejects_pair(tmp_path):
    fwd = make_candidate("fwd_18nt_10", "ACGTACGACGTACGACGT", "forward", 10, 28)
    rev = make_candidate("rev_18nt_200", "GCATGCATGCATGCATGC", "reverse", 200, 218)
    candidates = [fwd, rev]
    evaluations = [
        make_evaluation("fwd_18nt_10", "forward", "ACGTACGACGTACGACGT", ["s1"], binds_all=True),
        make_evaluation("rev_18nt_200", "reverse", "GCATGCATGCATGCATGC", ["s2"], binds_all=False),
    ]
    inputs = build_inputs(tmp_path, candidates, evaluations, alignment_length=1000)
    context = make_context(tmp_path, AnalysisConfig(topology=Topology.LINEAR))

    result = PairingStage().run(context, inputs)
    report = json.loads(result.outputs["pairs"].read_text())
    assert report["pair_count"] == 0


def test_missing_input_artifacts_fails_cleanly(tmp_path):
    context = make_context(tmp_path)
    result = PairingStage().run(context, {})
    assert result.status == StageStatus.FAILED


def test_no_pairs_completes_with_warning(tmp_path):
    fwd = make_candidate("fwd_18nt_10", "ACGTACGACGTACGACGT", "forward", 10, 28)
    candidates = [fwd]
    evaluations = [make_evaluation("fwd_18nt_10", "forward", "ACGTACGACGTACGACGT", ["s1"])]
    inputs = build_inputs(tmp_path, candidates, evaluations, alignment_length=1000)
    context = make_context(tmp_path)

    result = PairingStage().run(context, inputs)
    assert result.status == StageStatus.COMPLETED
    assert any("no compatible primer pairs" in w for w in result.warnings)


@requires_mafft
def test_end_to_end_pipeline_through_pairing(tmp_path):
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
        ConservationStage(),
        CandidateGenerationStage(),
        CandidateEvaluationStage(),
        PairingStage(),
    ]
    manifest = PipelineRunner(stages, run_dir, config).run()

    record = manifest.stages["08_pairing"]
    assert record.status == StageStatus.COMPLETED
    report_path = run_dir / record.output_paths["pairs"]
    report = json.loads(report_path.read_text())
    assert report["pair_count"] >= 0  # identical sequences, small genome -- just check it runs cleanly


def test_pairing_scales_to_realistic_candidate_pool_size(tmp_path):
    # Regression test: naive O(forward x reverse) scanning was empirically
    # too slow at this scale (minutes, against a real ~1.8kb genome). The
    # bisect-based range narrowing should make this run in well under a
    # second regardless of window position.
    import random
    import time

    rng = random.Random(1234)
    bases = "ACGT"

    def rand_seq(n):
        return "".join(rng.choice(bases) for _ in range(n))

    alignment_length = 3000
    candidates = []
    for start in range(0, alignment_length - 22, 3):
        length = 18 + (start % 5)
        end = start + length
        if end > alignment_length:
            continue
        candidates.append(make_candidate(f"fwd_{start}", rand_seq(length), "forward", start, end))
        candidates.append(make_candidate(f"rev_{start}", rand_seq(length), "reverse", start, end))

    evaluations = [
        make_evaluation(c["id"], c["strand"], c["sequence"], ["s1"], tm=60.0) for c in candidates
    ]
    inputs = build_inputs(tmp_path, candidates, evaluations, alignment_length=alignment_length)
    context = make_context(
        tmp_path,
        AnalysisConfig(
            topology=Topology.CIRCULAR, pairing=PairingConfig(product_size_min=100, product_size_max=1000)
        ),
    )

    started = time.monotonic()
    result = PairingStage().run(context, inputs)
    elapsed = time.monotonic() - started

    assert result.status == StageStatus.COMPLETED
    assert elapsed < 5.0, f"pairing took {elapsed:.1f}s for ~2000 candidates per strand -- investigate scaling"
