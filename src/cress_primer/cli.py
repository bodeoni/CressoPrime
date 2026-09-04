from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Sequence

from cress_primer.config import (
    AnalysisConfig,
    AnchorConfig,
    ConservationConfig,
    PrimerConfig,
    RankingConfig,
    RepeatTrimConfig,
    RotationConfig,
    RotationMode,
    SelectionConfig,
)
from cress_primer.manifest import RunManifest, StageStatus
from cress_primer.models.sequence import Topology
from cress_primer.pipeline import PipelineRunner, Stage, StageFailedError
from cress_primer.stages.alignment import AlignmentStage
from cress_primer.stages.anchor_rotation import AnchorRotationStage
from cress_primer.stages.candidate_evaluation import CandidateEvaluationStage
from cress_primer.stages.candidate_generation import CandidateGenerationStage
from cress_primer.stages.candidate_selection import CandidateSelectionStage
from cress_primer.stages.conservation import ConservationStage
from cress_primer.stages.coordinate_mapping import CoordinateMappingStage
from cress_primer.stages.pairing import PairingStage
from cress_primer.stages.product_prediction import ProductPredictionStage
from cress_primer.stages.ranking import RankingStage
from cress_primer.stages.reporting import ReportingStage
from cress_primer.stages.rotation_qc import RotationQCStage
from cress_primer.stages.validate import ValidateStage

# cress-primer run/inspect only (IMPLEMENTATION_PLAN.md M17) -- validate,
# rotate, align, report as individual stage commands are a later convenience.


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="cress-primer")
    subparsers = parser.add_subparsers(dest="command", required=True)

    run_parser = subparsers.add_parser("run", help="Run the full primer-design pipeline")
    run_parser.add_argument("--input", required=True, type=Path, help="Input FASTA file")
    run_parser.add_argument("--outdir", required=True, type=Path, help="Run directory")
    run_parser.add_argument("--topology", choices=["circular", "linear"], default="circular")
    run_parser.add_argument(
        "--rotated", action="store_true", help="Assert the input is already rotated"
    )
    run_parser.add_argument("--rotation-mode", choices=["anchor", "repeat-trim"], default="anchor")
    run_parser.add_argument("--nonanucleotide", default=None)
    run_parser.add_argument("--repeat-length", type=int, default=None)
    run_parser.add_argument("--similarity-threshold", type=float, default=None)
    run_parser.add_argument("--primer-length", type=int, default=None)
    run_parser.add_argument("--allow-degenerate", action="store_true")
    run_parser.add_argument("--max-degeneracy", type=int, default=None)
    run_parser.add_argument(
        "--max-degenerate-positions",
        type=int,
        default=None,
        help="Max number of ambiguous IUPAC positions in a degenerate primer (default: 3)",
    )
    run_parser.add_argument(
        "--max-forward-candidates",
        type=int,
        default=None,
        help="Keep only the top-scoring N forward candidates before pairing (default: 50)",
    )
    run_parser.add_argument(
        "--max-reverse-candidates",
        type=int,
        default=None,
        help="Keep only the top-scoring N reverse candidates before pairing (default: 50)",
    )
    run_parser.add_argument(
        "--max-final-pairs",
        type=int,
        default=None,
        help="Cap the final ranked/reported pair count (default: 15; pass 0 for unlimited)",
    )
    run_parser.add_argument(
        "--resume", action="store_true", help="Continue an existing run directory"
    )
    run_parser.add_argument(
        "--acknowledge-review",
        action="store_true",
        help="Acknowledge any stage left awaiting_review by a prior run and proceed past it",
    )

    inspect_parser = subparsers.add_parser("inspect", help="Inspect a run directory's manifest")
    inspect_parser.add_argument("rundir", type=Path)

    return parser


def _build_config(args: argparse.Namespace) -> AnalysisConfig:
    anchor_kwargs = {}
    if args.nonanucleotide is not None:
        anchor_kwargs["nonanucleotide"] = args.nonanucleotide
    repeat_trim_kwargs = {}
    if args.repeat_length is not None:
        repeat_trim_kwargs["repeat_length"] = args.repeat_length
    rotation = RotationConfig(
        mode=RotationMode(args.rotation_mode),
        anchor=AnchorConfig(**anchor_kwargs),
        repeat_trim=RepeatTrimConfig(**repeat_trim_kwargs),
    )

    conservation_kwargs = {}
    if args.similarity_threshold is not None:
        conservation_kwargs["similarity_threshold"] = args.similarity_threshold
    conservation = ConservationConfig(**conservation_kwargs)

    primer_kwargs: dict = {}
    if args.primer_length is not None:
        primer_kwargs["fixed_length"] = args.primer_length
    if args.allow_degenerate:
        primer_kwargs["allow_degenerate"] = True
    if args.max_degeneracy is not None:
        primer_kwargs["max_degeneracy"] = args.max_degeneracy
    if args.max_degenerate_positions is not None:
        primer_kwargs["max_degenerate_positions"] = args.max_degenerate_positions
    primer = PrimerConfig(**primer_kwargs)

    selection_kwargs: dict = {}
    if args.max_forward_candidates is not None:
        selection_kwargs["max_forward_candidates"] = args.max_forward_candidates
    if args.max_reverse_candidates is not None:
        selection_kwargs["max_reverse_candidates"] = args.max_reverse_candidates
    selection = SelectionConfig(**selection_kwargs)

    ranking_kwargs: dict = {}
    if args.max_final_pairs is not None:
        # 0 is the CLI's spelling of "unlimited" (argparse has no clean way to
        # distinguish "flag omitted" from "user passed None" for an int type).
        ranking_kwargs["max_final_pairs"] = None if args.max_final_pairs == 0 else args.max_final_pairs
    ranking = RankingConfig(**ranking_kwargs)

    return AnalysisConfig(
        topology=Topology(args.topology),
        rotated_input=args.rotated,
        rotation=rotation,
        conservation=conservation,
        primer=primer,
        selection=selection,
        ranking=ranking,
    )


def _build_stages(input_path: Path) -> list[Stage]:
    return [
        ValidateStage(input_path),
        AnchorRotationStage(),
        RotationQCStage(),
        AlignmentStage(),
        CoordinateMappingStage(),
        ConservationStage(),
        CandidateGenerationStage(),
        CandidateSelectionStage(),
        CandidateEvaluationStage(),
        PairingStage(),
        ProductPredictionStage(),
        RankingStage(),
        ReportingStage(),
    ]


def _awaiting_review_stages(outdir: Path) -> frozenset[str]:
    manifest_path = outdir / "manifest.json"
    if not manifest_path.exists():
        return frozenset()
    manifest = RunManifest.load(manifest_path)
    return frozenset(
        name
        for name, record in manifest.stages.items()
        if record.status == StageStatus.AWAITING_REVIEW
    )


def cmd_run(args: argparse.Namespace) -> int:
    if not args.input.exists():
        print(f"error: input file not found: {args.input}", file=sys.stderr)
        return 1

    manifest_path = args.outdir / "manifest.json"
    if manifest_path.exists() and not args.resume:
        print(
            f"error: {args.outdir} already contains a run (manifest.json found). "
            "Pass --resume to continue it, or choose a different --outdir.",
            file=sys.stderr,
        )
        return 1

    config = _build_config(args)
    stages = _build_stages(args.input)
    acknowledge = _awaiting_review_stages(args.outdir) if args.acknowledge_review else frozenset()

    runner = PipelineRunner(stages, args.outdir, config)
    try:
        manifest = runner.run(acknowledge_reviews=acknowledge)
    except StageFailedError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1

    awaiting = [
        name for name, r in manifest.stages.items() if r.status == StageStatus.AWAITING_REVIEW
    ]
    if awaiting:
        print(f"Run paused: {', '.join(awaiting)} awaiting review.")
        print(
            f"Inspect {args.outdir}/stages/02_rotation_qc/qc_summary.txt, then rerun with "
            "--resume --acknowledge-review to continue."
        )
        return 0

    report_record = manifest.stages.get(ReportingStage.name)
    if report_record and report_record.status == StageStatus.COMPLETED:
        report_path = args.outdir / report_record.output_paths.get("report_html", "")
        print(f"Run complete. Report: {report_path}")
    else:
        print("Run complete.")
    return 0


def cmd_inspect(args: argparse.Namespace) -> int:
    manifest_path = args.rundir / "manifest.json"
    if not manifest_path.exists():
        print(f"error: no manifest.json found in {args.rundir}", file=sys.stderr)
        return 1

    manifest = RunManifest.load(manifest_path)
    for name, record in manifest.stages.items():
        print(f"{name:30s} {record.status.value:16s} {record.timestamp}")
        for warning in record.warnings:
            print(f"    warning: {warning}")
        if record.error:
            print(f"    error: {record.error}")
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    if args.command == "run":
        return cmd_run(args)
    if args.command == "inspect":
        return cmd_inspect(args)
    parser.print_help()
    return 1


if __name__ == "__main__":
    sys.exit(main())
