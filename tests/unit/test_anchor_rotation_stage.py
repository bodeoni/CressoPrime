import json

from cress_primer.config import (
    AnalysisConfig,
    AnchorConfig,
    RepeatTrimConfig,
    RotationConfig,
    RotationMode,
)
from cress_primer.io.fasta import parse_fasta, write_fasta
from cress_primer.manifest import StageStatus
from cress_primer.models.sequence import Topology
from cress_primer.pipeline import PipelineRunner, StageContext
from cress_primer.stages.anchor_rotation import AnchorRotationStage
from cress_primer.stages.validate import ValidateStage

MOTIF = "TAATATTAC"


def make_sequence(motif_position: int | None, total_length: int = 100, motif: str = MOTIF) -> str:
    filler = "G" * total_length
    if motif_position is None:
        return filler
    return filler[:motif_position] + motif + filler[motif_position + len(motif) :]


def normalized_fasta_artifact(tmp_path, records):
    """records: list of (id, sequence) already normalized (as Stage 00 would produce)."""
    path = tmp_path / "normalized.fasta"
    write_fasta([(rid, "", seq) for rid, seq in records], path)
    from cress_primer.artifacts import Artifact, hash_file

    return {"normalized_fasta": Artifact(name="normalized_fasta", path=path, content_hash=hash_file(path))}


def make_context(tmp_path, config=None):
    config = config or AnalysisConfig()
    context = StageContext(run_dir=tmp_path / "run1", config=config)
    context.stage_dir(AnchorRotationStage.name).mkdir(parents=True, exist_ok=True)
    return context


def test_unique_anchor_sequence_is_rotated_correctly(tmp_path):
    seq = make_sequence(30)
    inputs = normalized_fasta_artifact(tmp_path, [("seq1", seq)])
    context = make_context(tmp_path)

    result = AnchorRotationStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    rotated_text = result.outputs["rotated_fasta"].read_text()
    assert rotated_text.splitlines()[1].startswith(MOTIF)

    exclusions = json.loads(result.outputs["exclusions"].read_text())
    assert exclusions == []


def test_no_anchor_match_is_excluded_and_absent_from_rotated_fasta(tmp_path):
    seq = make_sequence(None)  # no motif anywhere
    inputs = normalized_fasta_artifact(tmp_path, [("seq1", seq), ("seq2", make_sequence(10))])
    context = make_context(tmp_path)

    result = AnchorRotationStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    exclusions = json.loads(result.outputs["exclusions"].read_text())
    assert len(exclusions) == 1
    assert exclusions[0]["sequence_id"] == "seq1"
    assert exclusions[0]["reason"] == "anchor_not_found"

    rotated_text = result.outputs["rotated_fasta"].read_text()
    assert "seq1" not in rotated_text
    assert "seq2" in rotated_text


def test_multiple_candidates_are_excluded(tmp_path):
    filler = "G" * 100
    seq = filler[:20] + MOTIF + filler[29:60] + MOTIF + filler[69:]
    inputs = normalized_fasta_artifact(tmp_path, [("seq1", seq), ("seq2", make_sequence(5))])
    context = make_context(tmp_path)

    result = AnchorRotationStage().run(context, inputs)

    exclusions = json.loads(result.outputs["exclusions"].read_text())
    assert len(exclusions) == 1
    assert exclusions[0]["sequence_id"] == "seq1"
    assert exclusions[0]["reason"] == "anchor_multiple_candidates"


def test_exclusions_json_always_written_even_when_empty(tmp_path):
    inputs = normalized_fasta_artifact(tmp_path, [("seq1", make_sequence(5))])
    context = make_context(tmp_path)

    result = AnchorRotationStage().run(context, inputs)

    assert "exclusions" in result.outputs
    exclusions = json.loads(result.outputs["exclusions"].read_text())
    assert exclusions == []


def test_rotated_input_never_excludes_regardless_of_anchor_status(tmp_path):
    inputs = normalized_fasta_artifact(
        tmp_path,
        [
            ("no_anchor", make_sequence(None)),
            ("dup_anchor", "G" * 20 + MOTIF + "G" * 31 + MOTIF + "G" * 31),
            ("good_anchor", make_sequence(5)),
        ],
    )
    context = make_context(tmp_path, config=AnalysisConfig(rotated_input=True))

    result = AnchorRotationStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    exclusions = json.loads(result.outputs["exclusions"].read_text())
    assert exclusions == []
    rotated_text = result.outputs["rotated_fasta"].read_text()
    assert "no_anchor" in rotated_text
    assert "dup_anchor" in rotated_text
    assert "good_anchor" in rotated_text

    report = json.loads(result.outputs["rotation_report"].read_text())
    assert all(d["mode"] == "rotated_passthrough" for d in report["decisions"])
    # sequence content must be byte-for-byte unchanged (no rotation applied)
    assert report["decisions"][0]["offset"] is None


def test_linear_topology_disables_rotation_entirely(tmp_path):
    seq = make_sequence(30)
    inputs = normalized_fasta_artifact(tmp_path, [("seq1", seq)])
    context = make_context(tmp_path, config=AnalysisConfig(topology=Topology.LINEAR))

    result = AnchorRotationStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    rotated_records = parse_fasta(result.outputs["rotated_fasta"])
    assert rotated_records[0].sequence == seq  # unchanged, not rotated
    report = json.loads(result.outputs["rotation_report"].read_text())
    assert report["decisions"][0]["mode"] == "not_applicable"


def test_all_sequences_excluded_fails_cleanly(tmp_path):
    inputs = normalized_fasta_artifact(
        tmp_path, [("seq1", make_sequence(None)), ("seq2", make_sequence(None))]
    )
    context = make_context(tmp_path)

    result = AnchorRotationStage().run(context, inputs)

    assert result.status == StageStatus.FAILED
    assert result.error is not None




def test_missing_input_artifact_fails_cleanly(tmp_path):
    context = make_context(tmp_path)
    result = AnchorRotationStage().run(context, {})
    assert result.status == StageStatus.FAILED


def test_repeat_trim_mode_trims_matching_overlap(tmp_path):
    n = 20
    core = "G" * 60
    repeat = "ACGTACGTACGTACGTACGT"
    assert len(repeat) == n
    seq = repeat + core + repeat  # length 100, first/last 20 bases match exactly
    inputs = normalized_fasta_artifact(tmp_path, [("seq1", seq)])
    config = AnalysisConfig(
        rotation=RotationConfig(
            mode=RotationMode.REPEAT_TRIM, repeat_trim=RepeatTrimConfig(repeat_length=n)
        )
    )
    context = make_context(tmp_path, config=config)

    result = AnchorRotationStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    rotated_records = parse_fasta(result.outputs["rotated_fasta"])
    assert len(rotated_records) == 1
    assert rotated_records[0].sequence == seq[:-n]
    assert len(rotated_records[0].sequence) == len(seq) - n

    report = json.loads(result.outputs["rotation_report"].read_text())
    decision = report["decisions"][0]
    assert decision["mode"] == "repeat-trim"
    assert decision["retained"] is True
    assert decision["offset"] == 0


def test_repeat_trim_mode_excludes_mismatched_overlap(tmp_path):
    n = 20
    seq = "A" * n + "G" * 60 + "T" * n  # head and tail don't match at all
    inputs = normalized_fasta_artifact(tmp_path, [("seq1", seq)])
    config = AnalysisConfig(
        rotation=RotationConfig(
            mode=RotationMode.REPEAT_TRIM, repeat_trim=RepeatTrimConfig(repeat_length=n)
        )
    )
    context = make_context(tmp_path, config=config)

    result = AnchorRotationStage().run(context, inputs)

    assert result.status == StageStatus.FAILED  # the only sequence gets excluded
    assert "excluded" in result.error


def test_repeat_trim_mode_excludes_but_does_not_hard_fail_with_other_retained_sequences(tmp_path):
    n = 20
    repeat = "ACGTACGTACGTACGTACGT"
    good_seq = repeat + "G" * 60 + repeat
    bad_seq = "A" * n + "G" * 60 + "T" * n
    inputs = normalized_fasta_artifact(tmp_path, [("good", good_seq), ("bad", bad_seq)])
    config = AnalysisConfig(
        rotation=RotationConfig(
            mode=RotationMode.REPEAT_TRIM, repeat_trim=RepeatTrimConfig(repeat_length=n)
        )
    )
    context = make_context(tmp_path, config=config)

    result = AnchorRotationStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    exclusions = json.loads(result.outputs["exclusions"].read_text())
    assert len(exclusions) == 1
    assert exclusions[0]["sequence_id"] == "bad"
    assert exclusions[0]["reason"] == "repeat_overlap_mismatch"
    rotated_text = result.outputs["rotated_fasta"].read_text()
    assert "bad" not in rotated_text
    assert "good" in rotated_text


def test_custom_nonanucleotide_is_respected(tmp_path):
    custom_motif = "ACTGACTGA"
    seq = make_sequence(15, motif=custom_motif)
    inputs = normalized_fasta_artifact(tmp_path, [("seq1", seq)])
    config = AnalysisConfig(rotation=RotationConfig(anchor=AnchorConfig(nonanucleotide=custom_motif)))
    context = make_context(tmp_path, config=config)

    result = AnchorRotationStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    rotated_text = result.outputs["rotated_fasta"].read_text()
    assert rotated_text.splitlines()[1].startswith(custom_motif)


def test_end_to_end_pipeline_from_validate_through_anchor_rotation(tmp_path):
    fasta_path = tmp_path / "input.fasta"
    seq1 = make_sequence(20)
    seq2 = make_sequence(None)  # will be excluded
    fasta_path.write_text(f">seq1\n{seq1}\n>seq2\n{seq2}\n")

    run_dir = tmp_path / "run1"
    stages = [ValidateStage(fasta_path), AnchorRotationStage()]
    manifest = PipelineRunner(stages, run_dir, AnalysisConfig()).run()

    rotation_record = manifest.stages["01_anchor_and_rotation"]
    assert rotation_record.status == StageStatus.COMPLETED
    exclusions_path = run_dir / rotation_record.output_paths["exclusions"]
    exclusions = json.loads(exclusions_path.read_text())
    assert len(exclusions) == 1
    assert exclusions[0]["sequence_id"] == "seq2"


def test_changing_nonanucleotide_reruns_stage01(tmp_path):
    fasta_path = tmp_path / "input.fasta"
    # Both motifs embedded (at different positions) so the sequence stays
    # anchor-resolvable under either config below.
    filler = "G" * 100
    seq1 = filler[:20] + MOTIF + filler[29:60] + "ACTGACTGA" + filler[69:]
    fasta_path.write_text(f">seq1\n{seq1}\n")
    run_dir = tmp_path / "run1"
    stages = [ValidateStage(fasta_path), AnchorRotationStage()]

    manifest1 = PipelineRunner(stages, run_dir, AnalysisConfig()).run()
    key1 = manifest1.stages["01_anchor_and_rotation"].cache_key

    changed_config = AnalysisConfig(
        rotation=RotationConfig(anchor=AnchorConfig(nonanucleotide="ACTGACTGA"))
    )
    manifest2 = PipelineRunner(stages, run_dir, changed_config).run()
    key2 = manifest2.stages["01_anchor_and_rotation"].cache_key

    assert key1 != key2
