from __future__ import annotations

import json
from collections import Counter, defaultdict
from typing import Any

from cress_primer.artifacts import Artifact
from cress_primer.io.fasta import parse_fasta
from cress_primer.manifest import StageStatus
from cress_primer.pipeline import Stage, StageContext, StageResult


class RotationQCStage(Stage):
    """Stage 02: variant-count QC on Stage 01's retained working set, plus a
    re-surfaced exclusion summary (ARCHITECTURE.md Stage 02).

    Reads Stage 01's artifacts directly rather than re-deriving anything —
    the retained-sequence prefix grouping is computed here, but exclusion
    counts and per-sequence anchor evidence are pulled straight from Stage 01's
    `exclusions`/`rotation_report` artifacts.
    """

    name = "02_rotation_qc"
    version = "1"
    relevant_config_keys = ("rotation_qc",)

    def run(self, context: StageContext, inputs: dict[str, Artifact]) -> StageResult:
        rotated_artifact = inputs.get("rotated_fasta")
        exclusions_artifact = inputs.get("exclusions")
        rotation_report_artifact = inputs.get("rotation_report")
        if rotated_artifact is None or exclusions_artifact is None or rotation_report_artifact is None:
            return StageResult(
                status=StageStatus.FAILED,
                error=(
                    "missing required input artifact(s) from 01_anchor_and_rotation "
                    "(need 'rotated_fasta', 'exclusions', 'rotation_report')"
                ),
            )

        retained_records = parse_fasta(rotated_artifact.path)
        exclusions = json.loads(exclusions_artifact.path.read_text())
        rotation_report = json.loads(rotation_report_artifact.path.read_text())

        config = context.config
        prefix_length = config.rotation_qc.prefix_length

        groups: dict[str, list[str]] = defaultdict(list)
        for record in retained_records:
            groups[record.sequence[:prefix_length]].append(record.raw_id)

        # Stage 01 hard-fails when nothing is retained, so this is never empty.
        sequence_count = len(retained_records)
        variants = sorted(
            (
                {
                    "sequence": prefix,
                    "count": len(ids),
                    "fraction": len(ids) / sequence_count,
                    "sequence_ids": ids,
                }
                for prefix, ids in groups.items()
            ),
            key=lambda v: v["count"],
            reverse=True,
        )
        unique_variants = len(variants)
        status = _classify(unique_variants, sequence_count, variants)
        recommend_review = status != "consistent"

        excluded_count = len(exclusions)
        total_examined = sequence_count + excluded_count
        excluded_fraction = excluded_count / total_examined if total_examined else 0.0
        threshold = config.rotation_qc.high_exclusion_fraction_threshold
        high_exclusion_warning = excluded_fraction >= threshold

        nonanucleotide_positions = _corroborate_anchor_positions(rotation_report)

        report = {
            "prefix_length": prefix_length,
            "sequence_count": sequence_count,
            "excluded_count": excluded_count,
            "unique_variants": unique_variants,
            "variants": variants,
            "status": status,
            "recommend_review": recommend_review,
            "exclusions_summary": {
                "total_excluded": excluded_count,
                "by_reason": dict(Counter(e["reason"] for e in exclusions)),
                "excluded_fraction": excluded_fraction,
                "high_exclusion_fraction_threshold": threshold,
                "high_exclusion_fraction_warning": high_exclusion_warning,
            },
            "nonanucleotide_positions": nonanucleotide_positions,
        }

        stage_dir = context.stage_dir(self.name)
        report_path = stage_dir / "variant_report.json"
        report_path.write_text(json.dumps(report, indent=2))

        summary_path = stage_dir / "qc_summary.txt"
        summary_path.write_text(_render_summary(report))

        warnings: list[str] = []
        if high_exclusion_warning:
            warnings.append(
                f"high exclusion fraction: {excluded_fraction:.0%} of examined sequences were "
                "excluded in Stage 01 — consider whether the rotation mode or nonanucleotide "
                "is correct for this dataset"
            )
        if recommend_review:
            warnings.append(f"rotation QC status={status!r}: review recommended before proceeding")

        return StageResult(
            status=StageStatus.AWAITING_REVIEW if recommend_review else StageStatus.COMPLETED,
            outputs={"variant_report": report_path, "qc_summary": summary_path},
            warnings=warnings,
        )


def _classify(unique_variants: int, sequence_count: int, variants: list[dict[str, Any]]) -> str:
    """Deterministic classification given only a variant-size breakdown.

    - exactly one variant -> `consistent`.
    - every sequence has a distinct prefix (no grouping structure at all)
      -> `ambiguous`.
    - otherwise: a single variant holding a strict majority (> 50%) of
      retained sequences -> `minority_variant` (there's a dominant pattern;
      everything else is worth reviewing as a minority); no variant reaching
      a strict majority (including an exact 50/50 split) -> `multiple_major_variants`.

    `anchor_not_found` is deliberately not produced here — that's Stage 01's
    own per-sequence status for *excluded* sequences, surfaced via the
    exclusions summary, not something this retained-set classification emits.
    """
    if unique_variants == 1:
        return "consistent"
    if unique_variants == sequence_count:
        return "ambiguous"
    return "minority_variant" if variants[0]["fraction"] > 0.5 else "multiple_major_variants"


def _corroborate_anchor_positions(rotation_report: dict[str, Any]) -> dict[str, int | None]:
    """Pull each retained sequence's nonanucleotide position back out of Stage
    01's own recorded evidence (anchor mode and `--rotated` both record it;
    repeat-trim and linear-topology passthrough don't).

    This is Stage 01's original (pre-rotation) frame — where the motif was
    actually found in the input FASTA — not the post-rotation position, which
    for a successfully rotated sequence is always `expected_position` by
    construction and so wouldn't corroborate anything.
    """
    positions: dict[str, int | None] = {}
    for decision in rotation_report.get("decisions", []):
        if not decision.get("retained"):
            continue
        anchor = decision.get("evidence", {}).get("anchor")
        if anchor is not None:
            positions[decision["sequence_id"]] = anchor.get("position")
    return positions


def _render_summary(report: dict[str, Any]) -> str:
    total_examined = report["sequence_count"] + report["excluded_count"]
    lines = [
        f"{total_examined} sequences examined "
        f"({report['excluded_count']} excluded in Stage 01, see exclusions report)",
        f"N = {report['prefix_length']}",
        "",
        f"Unique start variants: {report['unique_variants']}",
        "",
    ]
    for i, variant in enumerate(report["variants"], start=1):
        plural = "" if variant["count"] == 1 else "s"
        lines.append(f"Variant {i}: {variant['count']} sequence{plural}")
    lines.append("")
    lines.append(
        f"Status: {'REVIEW' if report['recommend_review'] else 'OK'} ({report['status']})"
    )
    summary = report["exclusions_summary"]
    if summary["high_exclusion_fraction_warning"]:
        lines.append(
            f"WARNING: high exclusion fraction ({summary['excluded_fraction']:.0%}) — "
            "check rotation mode/nonanucleotide"
        )
    return "\n".join(lines) + "\n"
