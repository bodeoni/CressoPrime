from __future__ import annotations

import json
from collections import Counter, defaultdict
from typing import Any

from cress_primer.artifacts import Artifact
from cress_primer.io.fasta import parse_fasta
from cress_primer.manifest import StageStatus
from cress_primer.pipeline import Stage, StageContext, StageResult


class RotationQCStage(Stage):
    """Variant-count QC on the anchor/rotation stage's retained working set,
    plus a re-surfaced exclusion summary.

    Reads the anchor/rotation stage's artifacts directly rather than
    re-deriving anything — the retained-sequence prefix grouping is computed
    here, but exclusion counts and per-sequence anchor evidence are pulled
    straight from its `exclusions`/`rotation_report` artifacts.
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

        # Anchor/rotation hard-fails when nothing is retained, so this is never empty.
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
        max_hamming_distance = config.rotation_qc.max_variant_hamming_distance
        if unique_variants > 1:
            majority_sequence = variants[0]["sequence"]
            for variant in variants[1:]:
                variant["hamming_distance_from_majority"] = _hamming_distance(
                    majority_sequence, variant["sequence"]
                )
        status = _classify(unique_variants, sequence_count, variants, max_hamming_distance)
        recommend_review = status not in ("consistent", "minor_variant")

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
            "max_variant_hamming_distance": max_hamming_distance,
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
            summary=f"rotation QC status={status!r}, {unique_variants} start variant(s) among {sequence_count} sequence(s)",
        )


def _hamming_distance(a: str, b: str) -> int:
    """Mismatch count between two equal-length prefixes.

    Prefixes of different lengths (only possible if a retained sequence is
    shorter than `prefix_length`) are never within tolerance -- returning the
    longer length guarantees that regardless of how `max_hamming_distance` is
    configured.
    """
    if len(a) != len(b):
        return max(len(a), len(b))
    return sum(1 for x, y in zip(a, b) if x != y)


def _classify(
    unique_variants: int,
    sequence_count: int,
    variants: list[dict[str, Any]],
    max_hamming_distance: int,
) -> str:
    """Deterministic classification given only a variant-size breakdown.

    - exactly one variant -> `consistent`.
    - every sequence has a distinct prefix (no grouping structure at all)
      -> `ambiguous`.
    - a single variant holding a strict majority (> 50%) of retained
      sequences, where every other variant is within `max_hamming_distance`
      mismatched bases of that majority prefix -> `minor_variant` (the
      minority is plausibly the same biological start with a small real
      substitution/indel footprint, not a rotation-frame problem -- doesn't
      need a human review halt, but is still fully reported).
    - same majority-holder shape, but at least one other variant exceeds
      `max_hamming_distance` -> `minority_variant` (worth a human's judgment,
      not something to resolve automatically).
    - no variant reaching a strict majority (including an exact 50/50 split)
      -> `multiple_major_variants`.

    `anchor_not_found` is deliberately not produced here — that's the
    anchor/rotation stage's own per-sequence status for *excluded* sequences,
    surfaced via the exclusions summary, not something this retained-set
    classification emits.
    """
    if unique_variants == 1:
        return "consistent"
    if unique_variants == sequence_count:
        return "ambiguous"
    if variants[0]["fraction"] <= 0.5:
        return "multiple_major_variants"
    all_within_tolerance = all(
        variant["hamming_distance_from_majority"] <= max_hamming_distance for variant in variants[1:]
    )
    return "minor_variant" if all_within_tolerance else "minority_variant"


def _corroborate_anchor_positions(rotation_report: dict[str, Any]) -> dict[str, int | None]:
    """Pull each retained sequence's nonanucleotide position back out of the
    anchor/rotation stage's own recorded evidence (anchor mode and
    `--rotated` both record it; repeat-trim and linear-topology passthrough
    don't).

    This is the original (pre-rotation) frame — where the motif was actually
    found in the input FASTA — not the post-rotation position, which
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


_MAX_IDS_SHOWN = 20


def _render_summary(report: dict[str, Any]) -> str:
    total_examined = report["sequence_count"] + report["excluded_count"]
    prefix_length = report["prefix_length"]
    lines = [
        f"{total_examined} sequences examined "
        f"({report['excluded_count']} excluded in Stage 01, see exclusions report)",
        f"N = {prefix_length} (sequences are grouped by their first {prefix_length} base(s) after rotation)",
        "",
        f"Unique start variants: {report['unique_variants']}",
        "",
    ]
    for i, variant in enumerate(report["variants"], start=1):
        plural = "" if variant["count"] == 1 else "s"
        distance = variant.get("hamming_distance_from_majority")
        distance_note = f", {distance} base(s) from majority" if distance is not None else ""
        lines.append(f"Variant {i}: {variant['count']} sequence{plural}{distance_note}")
        lines.append(f"  prefix: {variant['sequence']}")
        # The majority variant's own sequence IDs aren't worth listing (that's
        # the "everything looks normal" baseline) -- reviewers need to know
        # which sequences make up the minority variant(s), so they can go
        # look at those specific records if the prefix diff alone isn't enough.
        if i > 1:
            ids = variant["sequence_ids"]
            shown = ", ".join(ids[:_MAX_IDS_SHOWN])
            if len(ids) > _MAX_IDS_SHOWN:
                shown += f", ... and {len(ids) - _MAX_IDS_SHOWN} more"
            lines.append(f"  sequence(s): {shown}")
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
