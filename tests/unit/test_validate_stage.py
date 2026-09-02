import json

from cress_primer.config import AnalysisConfig
from cress_primer.manifest import StageStatus
from cress_primer.models.sequence import Topology
from cress_primer.pipeline import PipelineRunner, StageContext
from cress_primer.stages.validate import ValidateStage


def make_context(tmp_path, config=None):
    config = config or AnalysisConfig()
    context = StageContext(run_dir=tmp_path / "run1", config=config)
    context.stage_dir(ValidateStage.name).mkdir(parents=True, exist_ok=True)
    return context


def write_fasta_file(tmp_path, text, name="input.fasta"):
    path = tmp_path / name
    path.write_text(text)
    return path


def test_valid_sequences_are_retained_with_correct_metadata(tmp_path):
    fasta = write_fasta_file(
        tmp_path,
        ">seq1 a virus\n" + "ACGTACGTAC" * 6 + "\n>seq2 another\n" + "GGGGCCCCAA" * 6 + "\n",
    )
    context = make_context(tmp_path)
    stage = ValidateStage(fasta)

    result = stage.run(context, {})

    assert result.status == StageStatus.COMPLETED
    report = json.loads(result.outputs["validation_report"].read_text())
    assert report["retained_count"] == 2
    assert report["skipped_count"] == 0
    ids = {row["sequence_id"] for row in report["sequences"]}
    assert ids == {"seq1", "seq2"}
    seq1 = next(row for row in report["sequences"] if row["sequence_id"] == "seq1")
    assert seq1["length"] == 60
    assert seq1["topology"] == "circular"
    assert seq1["representation"] == "genome"
    assert seq1["warnings"] == []


def test_gc_percent_calculation(tmp_path):
    fasta = write_fasta_file(tmp_path, ">seq1\n" + "GC" * 30 + "AT" * 20 + "\n")
    context = make_context(tmp_path)
    result = ValidateStage(fasta).run(context, {})
    report = json.loads(result.outputs["validation_report"].read_text())
    # 60 G/C bases out of 100 total = 60%
    assert report["sequences"][0]["gc_percent"] == 60.0


def test_duplicate_ids_are_disambiguated_and_warned(tmp_path):
    fasta = write_fasta_file(
        tmp_path,
        ">dup one\n" + "ACGT" * 20 + "\n>dup two\n" + "TTAA" * 20 + "\n",
    )
    context = make_context(tmp_path)
    result = ValidateStage(fasta).run(context, {})
    report = json.loads(result.outputs["validation_report"].read_text())
    ids = sorted(row["sequence_id"] for row in report["sequences"])
    assert ids == ["dup", "dup_2"]
    disambiguated = next(row for row in report["sequences"] if row["sequence_id"] == "dup_2")
    assert any("duplicate_id_disambiguated" in w for w in disambiguated["warnings"])


def test_empty_sequence_is_skipped_not_included(tmp_path):
    fasta = write_fasta_file(
        tmp_path,
        ">empty\n>seq2\n" + "ACGT" * 20 + "\n",
    )
    context = make_context(tmp_path)
    result = ValidateStage(fasta).run(context, {})
    report = json.loads(result.outputs["validation_report"].read_text())
    assert report["retained_count"] == 1
    assert report["skipped_count"] == 1
    assert report["skipped_records"][0]["reason"] == "empty_sequence"
    assert report["skipped_records"][0]["original_id"] == "empty"


def test_invalid_nucleotide_characters_produce_warning_but_are_retained(tmp_path):
    fasta = write_fasta_file(tmp_path, ">seq1\n" + "ACGT" * 15 + "XYZ" + "ACGT" * 5 + "\n")
    context = make_context(tmp_path)
    result = ValidateStage(fasta).run(context, {})
    assert result.status == StageStatus.COMPLETED
    report = json.loads(result.outputs["validation_report"].read_text())
    assert report["retained_count"] == 1
    warnings = report["sequences"][0]["warnings"]
    assert any("invalid_nucleotide_characters" in w for w in warnings)
    assert "X" in warnings[0] or any("X" in w for w in warnings)


def test_short_sequence_produces_warning(tmp_path):
    fasta = write_fasta_file(tmp_path, ">seq1\nACGTACGT\n")
    context = make_context(tmp_path)
    result = ValidateStage(fasta).run(context, {})
    report = json.loads(result.outputs["validation_report"].read_text())
    assert any("unusually_short_sequence" in w for w in report["sequences"][0]["warnings"])


def test_all_records_skipped_fails_cleanly(tmp_path):
    fasta = write_fasta_file(tmp_path, ">only_empty\n")
    context = make_context(tmp_path)
    result = ValidateStage(fasta).run(context, {})
    assert result.status == StageStatus.FAILED
    assert result.error is not None


def test_no_records_in_file_fails_cleanly(tmp_path):
    fasta = write_fasta_file(tmp_path, "")
    context = make_context(tmp_path)
    result = ValidateStage(fasta).run(context, {})
    assert result.status == StageStatus.FAILED


def test_topology_from_config_is_applied_to_each_record(tmp_path):
    fasta = write_fasta_file(tmp_path, ">seq1\n" + "ACGT" * 20 + "\n")
    context = make_context(tmp_path, config=AnalysisConfig(topology=Topology.LINEAR))
    result = ValidateStage(fasta).run(context, {})
    report = json.loads(result.outputs["validation_report"].read_text())
    assert report["sequences"][0]["topology"] == "linear"


def test_sequence_uppercased(tmp_path):
    fasta = write_fasta_file(tmp_path, ">seq1\n" + "acgt" * 20 + "\n")
    context = make_context(tmp_path)
    result = ValidateStage(fasta).run(context, {})
    normalized = result.outputs["normalized_fasta"].read_text()
    assert "acgt" not in normalized
    assert "ACGT" in normalized


def test_validate_stage_integrates_with_pipeline_runner(tmp_path):
    fasta = write_fasta_file(tmp_path, ">seq1\n" + "ACGTACGTAC" * 6 + "\n")
    run_dir = tmp_path / "run1"
    stage = ValidateStage(fasta)

    manifest = PipelineRunner([stage], run_dir, AnalysisConfig()).run()

    record = manifest.stages["00_validate"]
    assert record.status == StageStatus.COMPLETED
    normalized_path = run_dir / record.output_paths["normalized_fasta"]
    assert normalized_path.exists()
    report_path = run_dir / record.output_paths["validation_report"]
    assert json.loads(report_path.read_text())["retained_count"] == 1


def test_validate_stage_reruns_when_input_fasta_content_changes(tmp_path):
    fasta = write_fasta_file(tmp_path, ">seq1\n" + "ACGTACGTAC" * 6 + "\n")
    run_dir = tmp_path / "run1"
    stage = ValidateStage(fasta)

    PipelineRunner([stage], run_dir, AnalysisConfig()).run()
    first_hash = PipelineRunner([stage], run_dir, AnalysisConfig()).run().stages["00_validate"].cache_key

    fasta.write_text(">seq1\n" + "TTTTTTTTTT" * 6 + "\n")
    second_hash = PipelineRunner([stage], run_dir, AnalysisConfig()).run().stages["00_validate"].cache_key

    assert first_hash != second_hash
