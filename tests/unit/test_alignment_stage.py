import json
import shutil

import pytest

from cress_primer.artifacts import Artifact, hash_file
from cress_primer.config import AnalysisConfig
from cress_primer.io.fasta import parse_fasta, write_fasta
from cress_primer.manifest import StageStatus
from cress_primer.pipeline import PipelineRunner, StageContext
from cress_primer.stages.alignment import AlignmentStage
from cress_primer.stages.anchor_rotation import AnchorRotationStage
from cress_primer.stages.validate import ValidateStage

mafft_available = shutil.which("mafft") is not None
requires_mafft = pytest.mark.skipif(not mafft_available, reason="mafft is not installed")

MOTIF = "TAATATTAC"


def make_sequence(motif_position: int, total_length: int = 100, motif: str = MOTIF) -> str:
    filler = "G" * total_length
    return filler[:motif_position] + motif + filler[motif_position + len(motif) :]


def rotated_fasta_artifact(tmp_path, sequences):
    path = tmp_path / "rotated.fasta"
    write_fasta([(sid, "", seq) for sid, seq in sequences], path)
    return {"rotated_fasta": Artifact(name="rotated_fasta", path=path, content_hash=hash_file(path))}


def make_context(tmp_path, config=None):
    config = config or AnalysisConfig()
    context = StageContext(run_dir=tmp_path / "run1", config=config)
    context.stage_dir(AlignmentStage.name).mkdir(parents=True, exist_ok=True)
    return context


def test_missing_input_artifact_fails_cleanly(tmp_path):
    context = make_context(tmp_path)
    result = AlignmentStage().run(context, {})
    assert result.status == StageStatus.FAILED


def test_relevant_parameters_falls_back_to_unavailable_when_mafft_missing(monkeypatch):
    import cress_primer.stages.alignment as alignment_module
    from cress_primer.alignment.mafft import MafftNotFoundError

    def fake_version(*args, **kwargs):
        raise MafftNotFoundError("not installed")

    monkeypatch.setattr(alignment_module, "mafft_version", fake_version)

    params = AlignmentStage().relevant_parameters(AnalysisConfig())
    assert params["mafft_version"] == "unavailable"


def test_missing_mafft_binary_fails_cleanly(tmp_path, monkeypatch):
    import cress_primer.stages.alignment as alignment_module

    def fake_run_mafft(*args, **kwargs):
        from cress_primer.alignment.mafft import MafftNotFoundError

        raise MafftNotFoundError("mafft not found on PATH")

    monkeypatch.setattr(alignment_module, "run_mafft", fake_run_mafft)

    inputs = rotated_fasta_artifact(tmp_path, [("a", "ACGTACGTACGT")])
    context = make_context(tmp_path)

    result = AlignmentStage().run(context, inputs)

    assert result.status == StageStatus.FAILED
    assert "mafft" in result.error.lower()


@requires_mafft
def test_alignment_stage_produces_equal_length_uppercase_alignment(tmp_path):
    sequences = [
        ("a", "ACGTACGTACGTACGT"),
        ("b", "ACGTACGTACGTACG"),
        ("c", "ACGTACGTACGTACGTAA"),
    ]
    inputs = rotated_fasta_artifact(tmp_path, sequences)
    context = make_context(tmp_path)

    result = AlignmentStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    records = parse_fasta(result.outputs["alignment_fasta"])
    assert {r.raw_id for r in records} == {"a", "b", "c"}
    lengths = {len(r.sequence) for r in records}
    assert len(lengths) == 1

    # MAFFT lowercases its output; the persisted alignment must be uppercase
    # to stay consistent with every other stage's convention.
    for record in records:
        letters = "".join(ch for ch in record.sequence if ch != "-")
        assert letters == letters.upper()

    metadata = json.loads(result.outputs["alignment_metadata"].read_text())
    assert metadata["tool"] == "mafft"
    assert metadata["tool_version"]
    assert metadata["exit_code"] == 0
    assert metadata["sequence_count"] == 3
    assert metadata["alignment_length"] == lengths.pop()
    assert metadata["command"][-1].endswith("rotated.fasta")


@requires_mafft
def test_end_to_end_pipeline_through_alignment(tmp_path):
    fasta_path = tmp_path / "input.fasta"
    seqs = [make_sequence(10), make_sequence(10), make_sequence(10)]
    fasta_text = "".join(f">seq{i}\n{seq}\n" for i, seq in enumerate(seqs))
    fasta_path.write_text(fasta_text)

    run_dir = tmp_path / "run1"
    stages = [ValidateStage(fasta_path), AnchorRotationStage(), AlignmentStage()]
    manifest = PipelineRunner(stages, run_dir, AnalysisConfig()).run()

    align_record = manifest.stages["03_alignment"]
    assert align_record.status == StageStatus.COMPLETED
    alignment_path = run_dir / align_record.output_paths["alignment_fasta"]
    records = parse_fasta(alignment_path)
    assert len(records) == 3
