import json

from cress_primer.artifacts import Artifact, hash_file
from cress_primer.config import AnalysisConfig, RotationQCConfig
from cress_primer.io.fasta import write_fasta
from cress_primer.manifest import StageStatus
from cress_primer.pipeline import PipelineRunner, StageContext
from cress_primer.stages.anchor_rotation import AnchorRotationStage
from cress_primer.stages.rotation_qc import RotationQCStage
from cress_primer.stages.validate import ValidateStage

MOTIF = "TAATATTAC"


def make_sequence(motif_position: int, total_length: int = 100, motif: str = MOTIF) -> str:
    filler = "G" * total_length
    return filler[:motif_position] + motif + filler[motif_position + len(motif) :]


def stage01_artifacts(tmp_path, sequences, exclusions=None, decisions=None):
    fasta_path = tmp_path / "rotated.fasta"
    write_fasta([(sid, "", seq) for sid, seq in sequences], fasta_path)

    exclusions_path = tmp_path / "exclusions.json"
    exclusions_path.write_text(json.dumps(exclusions or []))

    report_path = tmp_path / "rotation_report.json"
    report_path.write_text(json.dumps({"decisions": decisions or []}))

    return {
        "rotated_fasta": Artifact(
            name="rotated_fasta", path=fasta_path, content_hash=hash_file(fasta_path)
        ),
        "exclusions": Artifact(
            name="exclusions", path=exclusions_path, content_hash=hash_file(exclusions_path)
        ),
        "rotation_report": Artifact(
            name="rotation_report", path=report_path, content_hash=hash_file(report_path)
        ),
    }


def make_context(tmp_path, config=None):
    config = config or AnalysisConfig()
    context = StageContext(run_dir=tmp_path / "run1", config=config)
    context.stage_dir(RotationQCStage.name).mkdir(parents=True, exist_ok=True)
    return context


def test_consistent_when_all_sequences_share_one_prefix(tmp_path):
    sequences = [(f"seq{i}", "A" * 20 + "G" * 30) for i in range(5)]
    inputs = stage01_artifacts(tmp_path, sequences)
    context = make_context(tmp_path)

    result = RotationQCStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    report = json.loads(result.outputs["variant_report"].read_text())
    assert report["status"] == "consistent"
    assert report["recommend_review"] is False
    assert report["unique_variants"] == 1


def test_minority_variant_when_one_variant_holds_strict_majority(tmp_path):
    # minority differs from majority in 3 of the first 20 bases -- past the
    # default max_variant_hamming_distance=2 tolerance, so still a real review case.
    majority = [(f"seq{i}", "A" * 20 + "G" * 30) for i in range(15)]
    minority = [("odd", "T" * 3 + "A" * 17 + "G" * 30)]
    inputs = stage01_artifacts(tmp_path, majority + minority)
    context = make_context(tmp_path)

    result = RotationQCStage().run(context, inputs)

    assert result.status == StageStatus.AWAITING_REVIEW
    report = json.loads(result.outputs["variant_report"].read_text())
    assert report["status"] == "minority_variant"
    assert report["recommend_review"] is True
    assert report["unique_variants"] == 2
    assert report["variants"][0]["count"] == 15
    assert report["variants"][1]["count"] == 1
    assert report["variants"][1]["hamming_distance_from_majority"] == 3


def test_minor_variant_within_hamming_tolerance_does_not_require_review(tmp_path):
    # minority differs from majority in exactly 2 of the first 20 bases --
    # within the default max_variant_hamming_distance=2 tolerance.
    majority = [(f"seq{i}", "A" * 20 + "G" * 30) for i in range(15)]
    minority = [("odd", "T" * 2 + "A" * 18 + "G" * 30)]
    inputs = stage01_artifacts(tmp_path, majority + minority)
    context = make_context(tmp_path)

    result = RotationQCStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    report = json.loads(result.outputs["variant_report"].read_text())
    assert report["status"] == "minor_variant"
    assert report["recommend_review"] is False
    assert report["variants"][1]["hamming_distance_from_majority"] == 2


def test_custom_hamming_tolerance_is_respected(tmp_path):
    majority = [(f"seq{i}", "A" * 20 + "G" * 30) for i in range(15)]
    minority = [("odd", "T" + "A" * 19 + "G" * 30)]  # 1 base off
    inputs = stage01_artifacts(tmp_path, majority + minority)
    config = AnalysisConfig(rotation_qc=RotationQCConfig(max_variant_hamming_distance=0))
    context = make_context(tmp_path, config=config)

    result = RotationQCStage().run(context, inputs)

    assert result.status == StageStatus.AWAITING_REVIEW
    report = json.loads(result.outputs["variant_report"].read_text())
    assert report["status"] == "minority_variant"


def test_multiple_major_variants_on_an_even_split(tmp_path):
    group_a = [(f"a{i}", "A" * 20 + "G" * 30) for i in range(8)]
    group_b = [(f"b{i}", "T" * 20 + "G" * 30) for i in range(8)]
    inputs = stage01_artifacts(tmp_path, group_a + group_b)
    context = make_context(tmp_path)

    result = RotationQCStage().run(context, inputs)

    assert result.status == StageStatus.AWAITING_REVIEW
    report = json.loads(result.outputs["variant_report"].read_text())
    assert report["status"] == "multiple_major_variants"


def test_ambiguous_when_every_sequence_has_a_distinct_prefix(tmp_path):
    sequences = [(f"seq{i}", base * 20 + "G" * 30) for i, base in enumerate("ACTG")]
    inputs = stage01_artifacts(tmp_path, sequences)
    context = make_context(tmp_path)

    result = RotationQCStage().run(context, inputs)

    assert result.status == StageStatus.AWAITING_REVIEW
    report = json.loads(result.outputs["variant_report"].read_text())
    assert report["status"] == "ambiguous"
    assert report["unique_variants"] == 4


def test_exclusions_summary_reflects_stage01_counts_by_reason(tmp_path):
    sequences = [(f"seq{i}", "A" * 20 + "G" * 30) for i in range(8)]
    exclusions = [
        {"sequence_id": "x1", "stage": "01_anchor_and_rotation", "reason": "anchor_not_found", "detail": ""},
        {"sequence_id": "x2", "stage": "01_anchor_and_rotation", "reason": "anchor_not_found", "detail": ""},
        {
            "sequence_id": "x3",
            "stage": "01_anchor_and_rotation",
            "reason": "anchor_multiple_candidates",
            "detail": "",
        },
    ]
    inputs = stage01_artifacts(tmp_path, sequences, exclusions=exclusions)
    context = make_context(tmp_path)

    result = RotationQCStage().run(context, inputs)

    report = json.loads(result.outputs["variant_report"].read_text())
    summary = report["exclusions_summary"]
    assert summary["total_excluded"] == 3
    assert summary["by_reason"] == {"anchor_not_found": 2, "anchor_multiple_candidates": 1}


def test_high_exclusion_fraction_warning_triggers_at_threshold_and_not_below(tmp_path):
    # threshold default 0.20; 2 excluded of 10 total examined = exactly 0.20 -> warns
    sequences = [(f"seq{i}", "A" * 20 + "G" * 30) for i in range(8)]
    exclusions = [
        {"sequence_id": "x1", "stage": "01_anchor_and_rotation", "reason": "anchor_not_found", "detail": ""},
        {"sequence_id": "x2", "stage": "01_anchor_and_rotation", "reason": "anchor_not_found", "detail": ""},
    ]
    inputs = stage01_artifacts(tmp_path, sequences, exclusions=exclusions)
    context = make_context(tmp_path)

    result = RotationQCStage().run(context, inputs)
    report = json.loads(result.outputs["variant_report"].read_text())
    assert report["exclusions_summary"]["high_exclusion_fraction_warning"] is True
    assert any("high exclusion fraction" in w for w in result.warnings)


def test_low_exclusion_fraction_does_not_warn(tmp_path):
    # 1 excluded of 10 total examined = 0.10, below the 0.20 threshold
    sequences = [(f"seq{i}", "A" * 20 + "G" * 30) for i in range(9)]
    exclusions = [
        {"sequence_id": "x1", "stage": "01_anchor_and_rotation", "reason": "anchor_not_found", "detail": ""}
    ]
    inputs = stage01_artifacts(tmp_path, sequences, exclusions=exclusions)
    context = make_context(tmp_path)

    result = RotationQCStage().run(context, inputs)
    report = json.loads(result.outputs["variant_report"].read_text())
    assert report["exclusions_summary"]["high_exclusion_fraction_warning"] is False
    assert not any("high exclusion fraction" in w for w in result.warnings)


def test_custom_threshold_is_respected(tmp_path):
    sequences = [(f"seq{i}", "A" * 20 + "G" * 30) for i in range(9)]
    exclusions = [
        {"sequence_id": "x1", "stage": "01_anchor_and_rotation", "reason": "anchor_not_found", "detail": ""}
    ]
    inputs = stage01_artifacts(tmp_path, sequences, exclusions=exclusions)
    config = AnalysisConfig(rotation_qc=RotationQCConfig(high_exclusion_fraction_threshold=0.05))
    context = make_context(tmp_path, config=config)

    result = RotationQCStage().run(context, inputs)
    report = json.loads(result.outputs["variant_report"].read_text())
    assert report["exclusions_summary"]["high_exclusion_fraction_warning"] is True


def test_nonanucleotide_position_corroboration(tmp_path):
    sequences = [("seq1", "A" * 20 + "G" * 30), ("seq2", "A" * 20 + "G" * 30)]
    decisions = [
        {
            "sequence_id": "seq1",
            "mode": "anchor",
            "retained": True,
            "offset": 30,
            "expected_position": 0,
            "evidence": {"anchor": {"position": 0, "status": "unique"}},
        },
        {
            "sequence_id": "seq2",
            "mode": "repeat-trim",
            "retained": True,
            "offset": 0,
            "expected_position": None,
            "evidence": {"repeat_length": 20, "overlap_identity": 1.0},
        },
    ]
    inputs = stage01_artifacts(tmp_path, sequences, decisions=decisions)
    context = make_context(tmp_path)

    result = RotationQCStage().run(context, inputs)
    report = json.loads(result.outputs["variant_report"].read_text())
    assert report["nonanucleotide_positions"] == {"seq1": 0}


def test_missing_input_artifacts_fails_cleanly(tmp_path):
    context = make_context(tmp_path)
    result = RotationQCStage().run(context, {})
    assert result.status == StageStatus.FAILED


def test_qc_summary_text_rendered(tmp_path):
    sequences = [(f"seq{i}", "A" * 20 + "G" * 30) for i in range(3)]
    inputs = stage01_artifacts(tmp_path, sequences)
    context = make_context(tmp_path)

    result = RotationQCStage().run(context, inputs)
    summary = result.outputs["qc_summary"].read_text()
    assert "3 sequences examined" in summary
    assert "Unique start variants: 1" in summary
    assert "Status: OK (consistent)" in summary


def test_changing_prefix_length_changes_the_stages_cache_relevant_parameters(tmp_path):
    stage = RotationQCStage()

    default_params = stage.relevant_parameters(AnalysisConfig())
    changed_params = stage.relevant_parameters(
        AnalysisConfig(rotation_qc=RotationQCConfig(prefix_length=10))
    )

    assert default_params != changed_params


def test_end_to_end_pipeline_through_rotation_qc(tmp_path):
    # Three sequences with the anchor at different original positions; after
    # anchor-mode rotation, every one starts with MOTIF followed by G filler,
    # so they should all share an identical rotated prefix -> consistent.
    fasta_path = tmp_path / "input.fasta"
    seqs = [make_sequence(10), make_sequence(30), make_sequence(50)]
    fasta_text = "".join(f">seq{i}\n{seq}\n" for i, seq in enumerate(seqs))
    fasta_path.write_text(fasta_text)

    run_dir = tmp_path / "run1"
    stages = [ValidateStage(fasta_path), AnchorRotationStage(), RotationQCStage()]
    manifest = PipelineRunner(stages, run_dir, AnalysisConfig()).run()

    qc_record = manifest.stages["02_rotation_qc"]
    assert qc_record.status == StageStatus.COMPLETED
    report_path = run_dir / qc_record.output_paths["variant_report"]
    report = json.loads(report_path.read_text())
    assert report["status"] == "consistent"
    assert report["sequence_count"] == 3
    # Positions are in Stage 01's original (pre-rotation) input frame — where
    # the motif was actually found in the FASTA, not the tautological
    # post-rotation position (which is always expected_position by construction).
    assert report["nonanucleotide_positions"] == {"seq0": 10, "seq1": 30, "seq2": 50}


def test_end_to_end_pipeline_halts_at_awaiting_review_for_minority_variant(tmp_path):
    fasta_path = tmp_path / "input.fasta"
    # 4 sequences rotate identically (anchor at same relative position each
    # time relative to filler), 1 has a mismatched trailing base near the
    # anchor causing a different rotated prefix once trimmed to N=20.
    filler_a = "G" * 100
    filler_b = "C" * 100  # different filler -> different rotated prefix
    majority = [filler_a[:10] + MOTIF + filler_a[19:] for _ in range(4)]
    minority = [filler_b[:10] + MOTIF + filler_b[19:]]
    seqs = majority + minority
    fasta_text = "".join(f">seq{i}\n{seq}\n" for i, seq in enumerate(seqs))
    fasta_path.write_text(fasta_text)

    run_dir = tmp_path / "run1"
    stages = [ValidateStage(fasta_path), AnchorRotationStage(), RotationQCStage()]
    manifest = PipelineRunner(stages, run_dir, AnalysisConfig()).run()

    qc_record = manifest.stages["02_rotation_qc"]
    assert qc_record.status == StageStatus.AWAITING_REVIEW
    report_path = run_dir / qc_record.output_paths["variant_report"]
    report = json.loads(report_path.read_text())
    assert report["status"] == "minority_variant"
