from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Sequence

from cress_primer.config import (
    AnalysisConfig,
    AnchorConfig,
    ConservationConfig,
    PairingConfig,
    Primer3Config,
    PrimerConfig,
    RankingConfig,
    RepeatTrimConfig,
    RotationConfig,
    RotationMode,
    TmConstraints,
)
from cress_primer.fasta_sniff import sniff_fasta
from cress_primer.manifest import RunManifest, StageStatus
from cress_primer.models.sequence import Topology
from cress_primer.pipeline import PipelineRunner, Stage, StageFailedError
from cress_primer.specificity import (
    DEFAULT_MAX_MISMATCHES,
    PrimerPairInput,
    load_primer_pairs,
    load_target_sequences,
    run_specificity_check,
)
from cress_primer.stages.alignment import AlignmentStage
from cress_primer.stages.anchor_rotation import AnchorRotationStage
from cress_primer.stages.candidate_evaluation import CandidateEvaluationStage
from cress_primer.stages.conservation import ConservationStage
from cress_primer.stages.coordinate_mapping import CoordinateMappingStage
from cress_primer.stages.pairing import PairingStage
from cress_primer.stages.primer3_design import Primer3DesignStage
from cress_primer.stages.product_prediction import ProductPredictionStage
from cress_primer.stages.ranking import RankingStage
from cress_primer.stages.reporting import ReportingStage
from cress_primer.stages.rotation_qc import RotationQCStage
from cress_primer.stages.validate import ValidateStage

# Individual pipeline stages (validate, rotate, align, report, ...) as their
# own subcommands would be a later convenience, not missing functionality.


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
    run_parser.add_argument("--primer-length", type=int, default=None, help="Fix primer length instead of scanning a range")
    run_parser.add_argument("--min-length", type=int, default=None, help="Minimum primer length when scanning a range (default: 18)")
    run_parser.add_argument("--max-length", type=int, default=None, help="Maximum primer length when scanning a range (default: 22)")
    run_parser.add_argument("--target-tm", type=float, default=None, help="Optimal primer melting temperature in degC (default: 60.0)")
    run_parser.add_argument("--min-tm", type=float, default=None, help="Minimum acceptable primer Tm in degC (default: 55.0)")
    run_parser.add_argument("--max-tm", type=float, default=None, help="Maximum acceptable primer Tm in degC (default: 65.0)")
    run_parser.add_argument("--product-size-min", type=int, default=None, help="Minimum amplicon size in bp (default: 100)")
    run_parser.add_argument("--product-size-max", type=int, default=None, help="Maximum amplicon size in bp (default: 1000)")
    run_parser.add_argument(
        "--max-tm-difference",
        type=float,
        default=None,
        help="Drop a pair if its primers' real per-isolate Tm differ by more than this (default: 5.0)",
    )
    run_parser.add_argument(
        "--max-degenerate-positions",
        type=int,
        default=None,
        help="Max ambiguous IUPAC positions in a reported suggested-degenerate-variant (default: 3)",
    )
    run_parser.add_argument(
        "--gc-clamp",
        type=int,
        default=None,
        help="Require this many G/C bases at each primer's 3' end (default: 0, off)",
    )
    run_parser.add_argument(
        "--primer3-num-return",
        type=int,
        default=None,
        help="Best pairs primer3 returns per conserved-region-pair call (default: 5)",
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

    specificity_parser = subparsers.add_parser(
        "specificity", help="Check primer pair(s) for specificity against a set of sequences"
    )
    specificity_parser.add_argument(
        "--pairs", type=Path, default=None,
        help="CSV with pair_id,forward_sequence,reverse_sequence columns (e.g. a run's own primers.csv)",
    )
    specificity_parser.add_argument("--forward", default=None, help="Forward primer sequence (single-pair form)")
    specificity_parser.add_argument("--reverse", default=None, help="Reverse primer sequence (single-pair form)")
    specificity_parser.add_argument("--pair-id", default="pair_1", help="ID for the single-pair form")
    specificity_parser.add_argument("--input", required=True, type=Path, help="FASTA of sequences to check against")
    specificity_parser.add_argument("--outdir", required=True, type=Path)
    specificity_parser.add_argument("--topology", choices=["circular", "linear"], default="circular")
    specificity_parser.add_argument(
        "--max-mismatches", type=int, default=DEFAULT_MAX_MISMATCHES,
        help=f"Report a binding site with up to this many mismatches (default: {DEFAULT_MAX_MISMATCHES})",
    )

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

    tm_kwargs: dict = {}
    if args.target_tm is not None:
        tm_kwargs["optimal_tm"] = args.target_tm
    if args.min_tm is not None:
        tm_kwargs["min_tm"] = args.min_tm
    if args.max_tm is not None:
        tm_kwargs["max_tm"] = args.max_tm
    tm_constraints = TmConstraints(**tm_kwargs)

    primer_kwargs: dict = {"tm_constraints": tm_constraints}
    if args.primer_length is not None:
        primer_kwargs["fixed_length"] = args.primer_length
    if args.min_length is not None:
        primer_kwargs["min_length"] = args.min_length
    if args.max_length is not None:
        primer_kwargs["max_length"] = args.max_length
    if args.max_degenerate_positions is not None:
        primer_kwargs["max_degenerate_positions"] = args.max_degenerate_positions
    if args.gc_clamp is not None:
        primer_kwargs["gc_clamp"] = args.gc_clamp
    primer = PrimerConfig(**primer_kwargs)

    primer3_kwargs: dict = {}
    if args.primer3_num_return is not None:
        primer3_kwargs["num_return_per_region_pair"] = args.primer3_num_return
    primer3 = Primer3Config(**primer3_kwargs)

    pairing_kwargs: dict = {}
    if args.product_size_min is not None:
        pairing_kwargs["product_size_min"] = args.product_size_min
    if args.product_size_max is not None:
        pairing_kwargs["product_size_max"] = args.product_size_max
    if args.max_tm_difference is not None:
        pairing_kwargs["max_tm_difference"] = args.max_tm_difference
    pairing = PairingConfig(**pairing_kwargs)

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
        primer3=primer3,
        pairing=pairing,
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
        Primer3DesignStage(),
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

    sniff = sniff_fasta(args.input)
    if not sniff.ok:
        print(f"error: {args.input} {sniff.reason}", file=sys.stderr)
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

    runner = PipelineRunner(stages, args.outdir, config, progress=print)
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
        for name in awaiting:
            qc_rel_path = manifest.stages[name].output_paths.get("qc_summary")
            if qc_rel_path is None:
                print(f"Inspect {args.outdir}/stages/{name}/ for details.")
                continue
            # Printed here, not just saved to qc_summary.txt, so a web deployment
            # (which only ever sees this process's stdout, not the filesystem) has
            # the full review detail available too, not just a path to inspect.
            print()
            print(f"--- {name} review ---")
            print((args.outdir / qc_rel_path).read_text().rstrip("\n"))
        print()
        print("Rerun with --resume --acknowledge-review to continue once reviewed.")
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


def cmd_specificity(args: argparse.Namespace) -> int:
    if not args.input.exists():
        print(f"error: input file not found: {args.input}", file=sys.stderr)
        return 1

    if args.pairs is not None and (args.forward or args.reverse):
        print("error: pass either --pairs or --forward/--reverse, not both", file=sys.stderr)
        return 1

    try:
        if args.pairs is not None:
            if not args.pairs.exists():
                print(f"error: pairs file not found: {args.pairs}", file=sys.stderr)
                return 1
            pairs = load_primer_pairs(args.pairs)
        elif args.forward and args.reverse:
            pairs = [
                PrimerPairInput(
                    pair_id=args.pair_id,
                    forward_sequence=args.forward.strip().upper(),
                    reverse_sequence=args.reverse.strip().upper(),
                )
            ]
        else:
            print("error: must pass --pairs, or both --forward and --reverse", file=sys.stderr)
            return 1

        sequences = load_target_sequences(args.input)
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1

    result = run_specificity_check(
        pairs=pairs,
        sequences=sequences,
        topology=Topology(args.topology),
        max_mismatches=args.max_mismatches,
        outdir=args.outdir,
        on_progress=print,
    )
    print(f"Specificity check complete. Report: {result['report_path']}")
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    if args.command == "run":
        return cmd_run(args)
    if args.command == "inspect":
        return cmd_inspect(args)
    if args.command == "specificity":
        return cmd_specificity(args)
    parser.print_help()
    return 1


if __name__ == "__main__":
    sys.exit(main())
