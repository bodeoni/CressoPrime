import json
import shutil

import pytest

from cress_primer.artifacts import Artifact, hash_file
from cress_primer.config import AnalysisConfig, ConservationConfig
from cress_primer.io.fasta import write_fasta
from cress_primer.manifest import StageStatus
from cress_primer.pipeline import PipelineRunner, StageContext
from cress_primer.stages.alignment import AlignmentStage
from cress_primer.stages.anchor_rotation import AnchorRotationStage
from cress_primer.stages.conservation import ConservationStage
from cress_primer.stages.validate import ValidateStage

mafft_available = shutil.which("mafft") is not None
requires_mafft = pytest.mark.skipif(not mafft_available, reason="mafft is not installed")

MOTIF = "TAATATTAC"


def make_sequence(motif_position: int, total_length: int = 100, motif: str = MOTIF) -> str:
    filler = "G" * total_length
    return filler[:motif_position] + motif + filler[motif_position + len(motif) :]


def alignment_artifact(tmp_path, sequences):
    path = tmp_path / "alignment.fasta"
    write_fasta([(sid, "", seq) for sid, seq in sequences], path)
    return {"alignment_fasta": Artifact(name="alignment_fasta", path=path, content_hash=hash_file(path))}


def make_context(tmp_path, config=None):
    config = config or AnalysisConfig()
    context = StageContext(run_dir=tmp_path / "run1", config=config)
    context.stage_dir(ConservationStage.name).mkdir(parents=True, exist_ok=True)
    return context


def test_fully_conserved_alignment_yields_one_region(tmp_path):
    seq = "ACGTACGTACGTACGTACGT"  # length 20
    inputs = alignment_artifact(tmp_path, [("a", seq), ("b", seq), ("c", seq)])
    config = AnalysisConfig(conservation=ConservationConfig(similarity_threshold=0.95, min_region_length=10))
    context = make_context(tmp_path, config)

    result = ConservationStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    report = json.loads(result.outputs["conserved_regions"].read_text())
    assert report["region_count"] == 1
    region = report["regions"][0]
    assert region["alignment_start"] == 0
    assert region["alignment_end"] == 20
    assert region["length"] == 20
    assert region["similarity"] == 1.0
    assert region["coverage"] == 1.0
    assert region["gap_fraction"] == 0.0
    assert region["consensus"] == seq
    assert region["iupac_consensus"] == seq
    assert region["variable_positions"] == []
    assert region["suitability_score"] == 1.0
    assert report["full_consensus"] == seq


def test_minor_variation_within_threshold_is_flagged_as_variable_position(tmp_path):
    # 9 sequences agree at every column except one column where 1 of 10 differs
    # (9/10 = 0.9 conservation, still >= a 0.8 threshold).
    base = "ACGTACGTACGTACGTACGT"  # length 20
    sequences = [(f"s{i}", base) for i in range(9)]
    mutated = "A" + "C" + "G" + "A" + base[4:]  # differs at column 3
    sequences.append(("s9", mutated))
    inputs = alignment_artifact(tmp_path, sequences)
    config = AnalysisConfig(conservation=ConservationConfig(similarity_threshold=0.8, min_region_length=10))
    context = make_context(tmp_path, config)

    result = ConservationStage().run(context, inputs)

    report = json.loads(result.outputs["conserved_regions"].read_text())
    assert report["region_count"] == 1
    region = report["regions"][0]
    assert region["variable_positions"] == [3]
    assert region["similarity"] < 1.0


def test_column_below_threshold_splits_into_two_regions(tmp_path):
    # columns 0-9 conserved, column 10 is 50/50 split (below threshold), columns
    # 11-20 conserved -- two separate regions, each long enough to pass min_length.
    left = "A" * 10
    right = "C" * 10
    seq_a = left + "T" + right
    seq_b = left + "G" + right
    inputs = alignment_artifact(tmp_path, [("a", seq_a), ("b", seq_b)])
    config = AnalysisConfig(conservation=ConservationConfig(similarity_threshold=0.95, min_region_length=5))
    context = make_context(tmp_path, config)

    result = ConservationStage().run(context, inputs)

    report = json.loads(result.outputs["conserved_regions"].read_text())
    assert report["region_count"] == 2
    assert report["regions"][0]["alignment_start"] == 0
    assert report["regions"][0]["alignment_end"] == 10
    assert report["regions"][1]["alignment_start"] == 11
    assert report["regions"][1]["alignment_end"] == 21


def test_region_shorter_than_min_length_is_filtered_out(tmp_path):
    seq = "ACGTACGT"  # fully conserved, length 8
    inputs = alignment_artifact(tmp_path, [("a", seq), ("b", seq)])
    config = AnalysisConfig(conservation=ConservationConfig(similarity_threshold=0.95, min_region_length=10))
    context = make_context(tmp_path, config)

    result = ConservationStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    report = json.loads(result.outputs["conserved_regions"].read_text())
    assert report["region_count"] == 0
    assert any("no conserved regions" in w for w in result.warnings)


def test_gap_fraction_and_coverage_computed_correctly(tmp_path):
    # 2 of 4 sequences have a gap at every column
    inputs = alignment_artifact(
        tmp_path,
        [
            ("a", "AAAAAAAAAA"),
            ("b", "AAAAAAAAAA"),
            ("c", "----------"),
            ("d", "----------"),
        ],
    )
    config = AnalysisConfig(conservation=ConservationConfig(similarity_threshold=0.5, min_region_length=5))
    context = make_context(tmp_path, config)

    result = ConservationStage().run(context, inputs)

    report = json.loads(result.outputs["conserved_regions"].read_text())
    region = report["regions"][0]
    assert region["gap_fraction"] == 0.5
    assert region["coverage"] == 0.5
    assert region["similarity"] == 0.5  # 2 of 4 sequences agree on 'A'; gaps don't count toward majority


def test_iupac_consensus_reflects_ambiguity_at_each_level(tmp_path):
    inputs = alignment_artifact(
        tmp_path,
        [
            ("a", "AAAA"),
            ("b", "AGCT"),  # column1: A/G -> R; column2: A/C -> M; column3: A/T -> W
        ],
    )
    config = AnalysisConfig(conservation=ConservationConfig(similarity_threshold=0.5, min_region_length=4))
    context = make_context(tmp_path, config)

    result = ConservationStage().run(context, inputs)

    report = json.loads(result.outputs["conserved_regions"].read_text())
    region = report["regions"][0]
    assert region["iupac_consensus"] == "ARMW"
    assert report["full_iupac_consensus"] == "ARMW"


def test_custom_threshold_and_min_length_respected(tmp_path):
    seq = "AAAAAAAAAA"
    inputs = alignment_artifact(tmp_path, [("a", seq), ("b", seq)])
    context = make_context(
        tmp_path, AnalysisConfig(conservation=ConservationConfig(min_region_length=20))
    )

    result = ConservationStage().run(context, inputs)
    report = json.loads(result.outputs["conserved_regions"].read_text())
    assert report["region_count"] == 0  # region length 10 < min_region_length 20


def test_missing_input_artifact_fails_cleanly(tmp_path):
    context = make_context(tmp_path)
    result = ConservationStage().run(context, {})
    assert result.status == StageStatus.FAILED


def test_empty_alignment_fails_cleanly(tmp_path):
    path = tmp_path / "alignment.fasta"
    path.write_text("")
    inputs = {"alignment_fasta": Artifact(name="alignment_fasta", path=path, content_hash=hash_file(path))}
    context = make_context(tmp_path)

    result = ConservationStage().run(context, inputs)
    assert result.status == StageStatus.FAILED


@requires_mafft
def test_end_to_end_pipeline_through_conservation(tmp_path):
    fasta_path = tmp_path / "input.fasta"
    seqs = [make_sequence(20), make_sequence(20), make_sequence(20)]
    fasta_text = "".join(f">seq{i}\n{seq}\n" for i, seq in enumerate(seqs))
    fasta_path.write_text(fasta_text)

    run_dir = tmp_path / "run1"
    stages = [ValidateStage(fasta_path), AnchorRotationStage(), AlignmentStage(), ConservationStage()]
    manifest = PipelineRunner(stages, run_dir, AnalysisConfig()).run()

    record = manifest.stages["05_conservation"]
    assert record.status == StageStatus.COMPLETED
    report_path = run_dir / record.output_paths["conserved_regions"]
    report = json.loads(report_path.read_text())
    # Identical sequences -> the whole alignment should be one fully conserved region.
    assert report["region_count"] == 1
    assert report["regions"][0]["similarity"] == 1.0
