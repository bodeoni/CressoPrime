import json
import shutil

import pytest

from cress_primer.artifacts import Artifact, hash_file
from cress_primer.config import AnalysisConfig
from cress_primer.io.fasta import write_fasta
from cress_primer.manifest import StageStatus
from cress_primer.pipeline import PipelineRunner, StageContext
from cress_primer.stages.alignment import AlignmentStage
from cress_primer.stages.anchor_rotation import AnchorRotationStage
from cress_primer.stages.coordinate_mapping import CoordinateMappingStage
from cress_primer.stages.validate import ValidateStage

mafft_available = shutil.which("mafft") is not None
requires_mafft = pytest.mark.skipif(not mafft_available, reason="mafft is not installed")

MOTIF = "TAATATTAC"


def make_sequence(motif_position: int, total_length: int = 100, motif: str = MOTIF) -> str:
    filler = "G" * total_length
    return filler[:motif_position] + motif + filler[motif_position + len(motif) :]


def stage_artifacts(tmp_path, entries):
    """entries: list of dicts with keys id, original_length, offset, rotated_sequence, aligned_sequence."""
    validation_report = {
        "sequences": [{"sequence_id": e["id"], "length": e["original_length"]} for e in entries]
    }
    rotation_report = {
        "decisions": [
            {"sequence_id": e["id"], "retained": True, "offset": e["offset"]} for e in entries
        ]
    }
    rotated_path = tmp_path / "rotated.fasta"
    write_fasta([(e["id"], "", e["rotated_sequence"]) for e in entries], rotated_path)
    alignment_path = tmp_path / "alignment.fasta"
    write_fasta([(e["id"], "", e["aligned_sequence"]) for e in entries], alignment_path)

    validation_path = tmp_path / "validation_report.json"
    validation_path.write_text(json.dumps(validation_report))
    rotation_path = tmp_path / "rotation_report.json"
    rotation_path.write_text(json.dumps(rotation_report))

    def art(name, path):
        return Artifact(name=name, path=path, content_hash=hash_file(path))

    return {
        "validation_report": art("validation_report", validation_path),
        "rotation_report": art("rotation_report", rotation_path),
        "rotated_fasta": art("rotated_fasta", rotated_path),
        "alignment_fasta": art("alignment_fasta", alignment_path),
    }


def make_context(tmp_path, config=None):
    config = config or AnalysisConfig()
    context = StageContext(run_dir=tmp_path / "run1", config=config)
    context.stage_dir(CoordinateMappingStage.name).mkdir(parents=True, exist_ok=True)
    return context


def test_valid_mapping_persisted_correctly(tmp_path):
    entries = [
        {
            "id": "seq1",
            "original_length": 20,
            "offset": 0,
            "rotated_sequence": "ACGTACGTACGTACGTACGT",
            "aligned_sequence": "ACGTACGTACGTACGTACGT",
        },
        {
            "id": "seq2",
            "original_length": 20,
            "offset": 0,
            "rotated_sequence": "ACGTACGTACGTACGTACGT",
            "aligned_sequence": "ACGTACGTACGTACGTACGT",
        },
    ]
    inputs = stage_artifacts(tmp_path, entries)
    context = make_context(tmp_path)

    result = CoordinateMappingStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    report = json.loads(result.outputs["coordinate_maps"].read_text())
    assert report["sequence_count"] == 2
    assert report["sequences"]["seq1"] == {
        "original_length": 20,
        "rotated_length": 20,
        "offset": 0,
    }


def test_nonzero_offset_correctly_recorded(tmp_path):
    entries = [
        {
            "id": "seq1",
            "original_length": 100,
            "offset": 30,
            "rotated_sequence": "A" * 100,
            "aligned_sequence": "A" * 100,
        }
    ]
    inputs = stage_artifacts(tmp_path, entries)
    context = make_context(tmp_path)

    result = CoordinateMappingStage().run(context, inputs)

    report = json.loads(result.outputs["coordinate_maps"].read_text())
    assert report["sequences"]["seq1"]["offset"] == 30


def test_missing_input_artifacts_fails_cleanly(tmp_path):
    context = make_context(tmp_path)
    result = CoordinateMappingStage().run(context, {})
    assert result.status == StageStatus.FAILED
    assert "missing required input artifact" in result.error


def test_sequence_missing_from_validation_report_fails(tmp_path):
    entries = [
        {
            "id": "seq1",
            "original_length": 10,
            "offset": 0,
            "rotated_sequence": "ACGTACGTAC",
            "aligned_sequence": "ACGTACGTAC",
        }
    ]
    inputs = stage_artifacts(tmp_path, entries)
    # corrupt the validation report so seq1 is missing from it
    inputs["validation_report"].path.write_text(json.dumps({"sequences": []}))
    context = make_context(tmp_path)

    result = CoordinateMappingStage().run(context, inputs)

    assert result.status == StageStatus.FAILED
    assert "no Stage 00 validation record found" in result.error


def test_sequence_missing_from_alignment_fails(tmp_path):
    entries = [
        {
            "id": "seq1",
            "original_length": 10,
            "offset": 0,
            "rotated_sequence": "ACGTACGTAC",
            "aligned_sequence": "ACGTACGTAC",
        }
    ]
    inputs = stage_artifacts(tmp_path, entries)
    inputs["alignment_fasta"].path.write_text("")
    context = make_context(tmp_path)

    result = CoordinateMappingStage().run(context, inputs)

    assert result.status == StageStatus.FAILED
    assert "missing from Stage 03 alignment" in result.error


def test_alignment_ungapped_length_mismatch_fails(tmp_path):
    entries = [
        {
            "id": "seq1",
            "original_length": 10,
            "offset": 0,
            "rotated_sequence": "ACGTACGTAC",  # length 10
            "aligned_sequence": "ACGTACGTA",  # length 9 -- inconsistent with rotated
        }
    ]
    inputs = stage_artifacts(tmp_path, entries)
    context = make_context(tmp_path)

    result = CoordinateMappingStage().run(context, inputs)

    assert result.status == StageStatus.FAILED
    assert "does not match Stage 01 rotated length" in result.error


def test_invalid_offset_fails_with_clear_error(tmp_path):
    entries = [
        {
            "id": "seq1",
            "original_length": 10,
            "offset": 999,  # out of range for original_length=10
            "rotated_sequence": "ACGTACGTAC",
            "aligned_sequence": "ACGTACGTAC",
        }
    ]
    inputs = stage_artifacts(tmp_path, entries)
    context = make_context(tmp_path)

    result = CoordinateMappingStage().run(context, inputs)

    assert result.status == StageStatus.FAILED
    assert "invalid rotation coordinate map" in result.error


@requires_mafft
def test_end_to_end_pipeline_through_coordinate_mapping(tmp_path):
    fasta_path = tmp_path / "input.fasta"
    seqs = [make_sequence(20), make_sequence(20), make_sequence(20)]
    fasta_text = "".join(f">seq{i}\n{seq}\n" for i, seq in enumerate(seqs))
    fasta_path.write_text(fasta_text)

    run_dir = tmp_path / "run1"
    stages = [
        ValidateStage(fasta_path),
        AnchorRotationStage(),
        AlignmentStage(),
        CoordinateMappingStage(),
    ]
    manifest = PipelineRunner(stages, run_dir, AnalysisConfig()).run()

    record = manifest.stages["04_coordinate_mapping"]
    assert record.status == StageStatus.COMPLETED
    report_path = run_dir / record.output_paths["coordinate_maps"]
    report = json.loads(report_path.read_text())
    assert report["sequence_count"] == 3
    for seq_id, entry in report["sequences"].items():
        assert entry["original_length"] == 100
        assert entry["rotated_length"] == 100
        assert entry["offset"] == 20  # anchor was at position 20 in every input sequence
