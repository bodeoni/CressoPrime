import json
import shutil

import pytest

from cress_primer.cli import _build_config, build_arg_parser, cmd_inspect, cmd_run, cmd_specificity, main
from cress_primer.iupac import reverse_complement
from cress_primer.manifest import RunManifest, StageStatus
from cress_primer.models.sequence import Topology

mafft_available = shutil.which("mafft") is not None
requires_mafft = pytest.mark.skipif(not mafft_available, reason="mafft is not installed")

MOTIF = "TAATATTAC"


def make_sequence(motif_position, total_length=280, motif=MOTIF):
    filler = "G" * total_length
    return filler[:motif_position] + motif + filler[motif_position + len(motif) :]


def write_input_fasta(tmp_path, seqs):
    path = tmp_path / "input.fasta"
    text = "".join(f">seq{i}\n{seq}\n" for i, seq in enumerate(seqs))
    path.write_text(text)
    return path


# ---------- argument parsing / config building ----------


def test_run_requires_input_and_outdir():
    parser = build_arg_parser()
    with pytest.raises(SystemExit):
        parser.parse_args(["run"])


def test_build_config_defaults():
    parser = build_arg_parser()
    args = parser.parse_args(["run", "--input", "x.fasta", "--outdir", "out"])
    config = _build_config(args)
    assert config.topology == Topology.CIRCULAR
    assert config.rotated_input is False
    assert config.primer.fixed_length is None
    assert config.primer.gc_clamp == 0
    assert config.primer3.num_return_per_region_pair == 5


def test_build_config_applies_overrides():
    parser = build_arg_parser()
    args = parser.parse_args(
        [
            "run",
            "--input",
            "x.fasta",
            "--outdir",
            "out",
            "--topology",
            "linear",
            "--rotation-mode",
            "repeat-trim",
            "--repeat-length",
            "45",
            "--nonanucleotide",
            "ACTGACTGA",
            "--similarity-threshold",
            "0.9",
            "--primer-length",
            "20",
            "--max-degenerate-positions",
            "2",
            "--gc-clamp",
            "1",
            "--primer3-num-return",
            "3",
            "--max-final-pairs",
            "5",
        ]
    )
    config = _build_config(args)
    assert config.topology == Topology.LINEAR
    assert config.rotation.mode.value == "repeat-trim"
    assert config.rotation.repeat_trim.repeat_length == 45
    assert config.rotation.anchor.nonanucleotide == "ACTGACTGA"
    assert config.conservation.similarity_threshold == 0.9
    assert config.primer.fixed_length == 20
    assert config.primer.max_degenerate_positions == 2
    assert config.primer.gc_clamp == 1
    assert config.primer3.num_return_per_region_pair == 3
    assert config.ranking.max_final_pairs == 5


def test_build_config_max_final_pairs_zero_means_unlimited():
    parser = build_arg_parser()
    args = parser.parse_args(
        ["run", "--input", "x.fasta", "--outdir", "out", "--max-final-pairs", "0"]
    )
    config = _build_config(args)
    assert config.ranking.max_final_pairs is None


# ---------- cmd_run ----------


def test_run_missing_input_file_returns_error(tmp_path, capsys):
    parser = build_arg_parser()
    args = parser.parse_args(
        ["run", "--input", str(tmp_path / "missing.fasta"), "--outdir", str(tmp_path / "out")]
    )
    exit_code = cmd_run(args)
    assert exit_code == 1
    assert "not found" in capsys.readouterr().err


@requires_mafft
def test_run_end_to_end_produces_report(tmp_path, capsys):
    fasta_path = write_input_fasta(tmp_path, [make_sequence(20), make_sequence(20), make_sequence(20)])
    outdir = tmp_path / "run1"
    parser = build_arg_parser()
    args = parser.parse_args(["run", "--input", str(fasta_path), "--outdir", str(outdir)])

    exit_code = cmd_run(args)

    assert exit_code == 0
    out = capsys.readouterr().out
    assert "Run complete" in out
    manifest = RunManifest.load(outdir / "manifest.json")
    assert manifest.stages["10_visualization_and_report"].status == StageStatus.COMPLETED
    assert (outdir / "config.yaml").exists()


def test_run_refuses_to_overwrite_without_resume(tmp_path, capsys):
    fasta_path = write_input_fasta(tmp_path, [make_sequence(20)])
    outdir = tmp_path / "run1"
    outdir.mkdir()
    (outdir / "manifest.json").write_text(json.dumps({"run_id": "run1", "stages": {}}))

    parser = build_arg_parser()
    args = parser.parse_args(["run", "--input", str(fasta_path), "--outdir", str(outdir)])
    exit_code = cmd_run(args)

    assert exit_code == 1
    assert "--resume" in capsys.readouterr().err


@requires_mafft
def test_run_resume_continues_existing_run(tmp_path, capsys):
    fasta_path = write_input_fasta(tmp_path, [make_sequence(20), make_sequence(20)])
    outdir = tmp_path / "run1"
    parser = build_arg_parser()
    args = parser.parse_args(["run", "--input", str(fasta_path), "--outdir", str(outdir)])
    assert cmd_run(args) == 0

    args_resume = parser.parse_args(
        ["run", "--input", str(fasta_path), "--outdir", str(outdir), "--resume"]
    )
    exit_code = cmd_run(args_resume)
    assert exit_code == 0


def test_run_hard_failure_reports_clean_error(tmp_path, capsys):
    # every sequence lacks the anchor -> Stage 01 hard-fails
    fasta_path = write_input_fasta(tmp_path, [("G" * 200)])
    outdir = tmp_path / "run1"
    parser = build_arg_parser()
    args = parser.parse_args(["run", "--input", str(fasta_path), "--outdir", str(outdir)])

    exit_code = cmd_run(args)

    assert exit_code == 1
    assert "error:" in capsys.readouterr().err


# ---------- cmd_inspect ----------


def test_inspect_missing_manifest_returns_error(tmp_path, capsys):
    parser = build_arg_parser()
    args = parser.parse_args(["inspect", str(tmp_path)])
    exit_code = cmd_inspect(args)
    assert exit_code == 1
    assert "no manifest.json" in capsys.readouterr().err


@requires_mafft
def test_inspect_prints_stage_statuses(tmp_path, capsys):
    fasta_path = write_input_fasta(tmp_path, [make_sequence(20)])
    outdir = tmp_path / "run1"
    run_parser = build_arg_parser()
    run_args = run_parser.parse_args(["run", "--input", str(fasta_path), "--outdir", str(outdir)])
    cmd_run(run_args)
    capsys.readouterr()  # clear run output

    inspect_args = run_parser.parse_args(["inspect", str(outdir)])
    exit_code = cmd_inspect(inspect_args)

    assert exit_code == 0
    out = capsys.readouterr().out
    assert "00_validate" in out
    assert "completed" in out


# ---------- main() dispatch ----------


def test_main_dispatches_to_run(tmp_path, capsys):
    exit_code = main(["run", "--input", str(tmp_path / "missing.fasta"), "--outdir", str(tmp_path / "out")])
    assert exit_code == 1


def test_main_no_command_shows_help_and_errors():
    with pytest.raises(SystemExit):
        main([])


# ---------- awaiting_review pause/acknowledge flow ----------


@requires_mafft
def test_run_pauses_on_awaiting_review_and_acknowledge_review_continues(tmp_path, capsys):
    # 4 sequences share an identical post-motif prefix; 1 diverges right after
    # the motif -> Stage 02 rotation QC calls this a minority_variant and the
    # pipeline halts awaiting review.
    majority_tail = "G" * 260
    minority_tail = "C" * 11 + "G" * 249
    seqs = [make_sequence_with_tail(20, majority_tail) for _ in range(4)]
    seqs.append(make_sequence_with_tail(20, minority_tail))
    fasta_path = write_input_fasta(tmp_path, seqs)
    outdir = tmp_path / "run1"

    parser = build_arg_parser()
    args = parser.parse_args(["run", "--input", str(fasta_path), "--outdir", str(outdir)])
    exit_code = cmd_run(args)

    assert exit_code == 0
    out = capsys.readouterr().out
    assert "Run paused" in out
    assert "02_rotation_qc" in out
    manifest = RunManifest.load(outdir / "manifest.json")
    assert manifest.stages["02_rotation_qc"].status == StageStatus.AWAITING_REVIEW
    assert "03_alignment" not in manifest.stages  # never ran

    resume_args = parser.parse_args(
        ["run", "--input", str(fasta_path), "--outdir", str(outdir), "--resume", "--acknowledge-review"]
    )
    exit_code2 = cmd_run(resume_args)

    assert exit_code2 == 0
    out2 = capsys.readouterr().out
    assert "Run complete" in out2
    manifest2 = RunManifest.load(outdir / "manifest.json")
    assert manifest2.stages["02_rotation_qc"].status == StageStatus.COMPLETED
    assert manifest2.stages["10_visualization_and_report"].status == StageStatus.COMPLETED


def make_sequence_with_tail(motif_position, tail, motif=MOTIF):
    filler = "G" * motif_position
    return filler + motif + tail


# ---------- cmd_specificity ----------


def test_specificity_missing_input_file_returns_error(tmp_path, capsys):
    parser = build_arg_parser()
    args = parser.parse_args(
        [
            "specificity",
            "--forward", "ACGT",
            "--reverse", "ACGT",
            "--input", str(tmp_path / "missing.fasta"),
            "--outdir", str(tmp_path / "out"),
        ]
    )
    exit_code = cmd_specificity(args)
    assert exit_code == 1
    assert "not found" in capsys.readouterr().err


def test_specificity_rejects_both_pairs_and_single_pair_flags(tmp_path, capsys):
    fasta_path = write_input_fasta(tmp_path, ["ACGTACGT"])
    pairs_path = tmp_path / "pairs.csv"
    pairs_path.write_text("pair_id,forward_sequence,reverse_sequence\np1,ACGT,ACGT\n")

    parser = build_arg_parser()
    args = parser.parse_args(
        [
            "specificity",
            "--pairs", str(pairs_path),
            "--forward", "ACGT",
            "--reverse", "ACGT",
            "--input", str(fasta_path),
            "--outdir", str(tmp_path / "out"),
        ]
    )
    exit_code = cmd_specificity(args)
    assert exit_code == 1
    assert "either --pairs or" in capsys.readouterr().err


def test_specificity_requires_pairs_or_single_pair_flags(tmp_path, capsys):
    fasta_path = write_input_fasta(tmp_path, ["ACGTACGT"])
    parser = build_arg_parser()
    args = parser.parse_args(
        ["specificity", "--input", str(fasta_path), "--outdir", str(tmp_path / "out")]
    )
    exit_code = cmd_specificity(args)
    assert exit_code == 1
    assert "must pass --pairs" in capsys.readouterr().err


def test_specificity_single_pair_form_finds_product(tmp_path, capsys):
    forward = "AAAAACGTAC"
    reverse = "TTTTTGCATG"
    template_for_reverse = reverse_complement(reverse)
    sequence = forward + ("N" * 20) + template_for_reverse
    fasta_path = write_input_fasta(tmp_path, [sequence])

    parser = build_arg_parser()
    args = parser.parse_args(
        [
            "specificity",
            "--forward", forward,
            "--reverse", reverse,
            "--pair-id", "custom_pair",
            "--input", str(fasta_path),
            "--outdir", str(tmp_path / "out"),
            "--topology", "linear",
            "--max-mismatches", "0",
        ]
    )
    exit_code = cmd_specificity(args)

    assert exit_code == 0
    out = capsys.readouterr().out
    assert "custom_pair" in out
    assert "Specificity check complete" in out
    report_path = tmp_path / "out" / "specificity_report.json"
    assert report_path.exists()


def test_specificity_pairs_csv_form(tmp_path, capsys):
    forward = "AAAAACGTAC"
    reverse = "TTTTTGCATG"
    template_for_reverse = reverse_complement(reverse)
    sequence = forward + ("N" * 20) + template_for_reverse
    fasta_path = write_input_fasta(tmp_path, [sequence])
    pairs_path = tmp_path / "pairs.csv"
    pairs_path.write_text(f"pair_id,forward_sequence,reverse_sequence\np1,{forward},{reverse}\n")

    parser = build_arg_parser()
    args = parser.parse_args(
        [
            "specificity",
            "--pairs", str(pairs_path),
            "--input", str(fasta_path),
            "--outdir", str(tmp_path / "out"),
            "--topology", "linear",
            "--max-mismatches", "0",
        ]
    )
    exit_code = cmd_specificity(args)
    assert exit_code == 0


def test_main_dispatches_to_specificity(tmp_path, capsys):
    exit_code = main(
        [
            "specificity",
            "--forward", "ACGT",
            "--reverse", "ACGT",
            "--input", str(tmp_path / "missing.fasta"),
            "--outdir", str(tmp_path / "out"),
        ]
    )
    assert exit_code == 1
