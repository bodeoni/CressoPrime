from __future__ import annotations

import json
import os
from typing import Any

from cress_primer.artifacts import Artifact
from cress_primer.manifest import StageStatus
from cress_primer.models.sequence import Topology
from cress_primer.pipeline import Stage, StageContext, StageResult

_REQUIRED_INPUTS = ("pairs", "candidate_evaluations", "coordinate_maps", "exclusions")


class ProductPredictionStage(Stage):
    """Stage 09: for every accepted pair, predicts the product independently
    for each individually retained sequence (ARCHITECTURE.md Stage 09) --
    reusing Stage 07's per-sequence binding/position/mismatch data rather than
    re-deriving it, and Stage 04's per-sequence rotated_length for correct
    circular wrap arithmetic in that sequence's own frame (which can differ
    slightly from another sequence's due to indels).

    A pair that only "works" on the alignment/consensus is not reported as
    working on a sequence unless that sequence's own primer positions
    actually support a valid product -- excluded (Stage 01) sequences never
    reach this stage at all, and the report says so explicitly, separately
    from per-pair coverage.

    Writes two artifacts. `product_predictions` is the complete per-pair,
    per-sequence detail JSON Lines mandated above (one compact JSON object
    per line, in Stage 08's pair order) -- streamed straight to disk as it's
    computed, never held in memory as one Python structure, and never loaded
    back that way either (nothing in this codebase parses it as a whole
    file). `product_predictions_summary` is a small, ordinary JSON object
    with only the pair-level rollup fields (`sequences_predicted`,
    `sequences_total`, `full_coverage` per pair) -- this is the artifact
    ranking.py, reporting.py, and scripts/summarize_run.py actually consume,
    since none of them ever touch the deep per-sequence detail. At real-data
    scale (hundreds of thousands of pairs x hundreds of sequences) the full
    detail is tens of millions of records; materializing it as one Python
    object graph and `json.dumps`-ing it in a single call is what caused an
    OOM during Milestone 18 real-data validation. See CLAUDE.md's
    "Performance-sensitive spots" for this and the analogous Stage 08 fix.
    """

    name = "09_product_prediction"
    version = "2"
    relevant_config_keys = ("topology",)

    def run(self, context: StageContext, inputs: dict[str, Artifact]) -> StageResult:
        missing = [name for name in _REQUIRED_INPUTS if name not in inputs]
        if missing:
            return StageResult(
                status=StageStatus.FAILED,
                error=f"missing required input artifact(s): {', '.join(missing)}",
            )

        pairs_report = json.loads(inputs["pairs"].path.read_text())
        evaluations_report = json.loads(inputs["candidate_evaluations"].path.read_text())
        coordinate_maps = json.loads(inputs["coordinate_maps"].path.read_text())
        exclusions = json.loads(inputs["exclusions"].path.read_text())

        rotated_lengths = {
            seq_id: data["rotated_length"] for seq_id, data in coordinate_maps["sequences"].items()
        }
        topology = context.config.topology

        # Precompute once per candidate rather than once per pair -- a
        # candidate commonly appears in many pairs, and rebuilding this
        # lookup from scratch on every pair (the original implementation)
        # is the same class of wasted, repeated work as Stage 08's
        # heterodimer k-mer precomputation fix.
        by_seq_by_candidate: dict[str, dict[str, dict[str, Any]]] = {
            c["candidate_id"]: {e["sequence_id"]: e for e in c["evaluations"]}
            for c in evaluations_report["candidates"]
        }
        length_by_candidate: dict[str, int] = {
            c["candidate_id"]: len(c["sequence"]) for c in evaluations_report["candidates"]
        }

        stage_dir = context.stage_dir(self.name)
        detail_path = stage_dir / "product_predictions.jsonl"
        detail_tmp_path = stage_dir / "product_predictions.jsonl.tmp"

        pair_count = 0
        full_coverage_count = 0
        summary_pairs: list[dict[str, Any]] = []

        with detail_tmp_path.open("w") as detail_file:
            for pair in pairs_report["pairs"]:
                forward_by_seq = by_seq_by_candidate[pair["forward_id"]]
                reverse_by_seq = by_seq_by_candidate[pair["reverse_id"]]
                forward_len = length_by_candidate[pair["forward_id"]]
                reverse_len = length_by_candidate[pair["reverse_id"]]

                predictions = [
                    _predict_one(
                        forward_by_seq[seq_id],
                        reverse_by_seq[seq_id],
                        forward_len,
                        reverse_len,
                        rotated_lengths[seq_id],
                        topology,
                    )
                    for seq_id in rotated_lengths
                ]
                predicted_count = sum(1 for p in predictions if p["status"] in ("predicted", "mismatch_warning"))
                full_coverage = predicted_count == len(predictions)

                record = {
                    "pair_id": pair["id"],
                    "forward_id": pair["forward_id"],
                    "reverse_id": pair["reverse_id"],
                    "sequences_predicted": predicted_count,
                    "sequences_total": len(predictions),
                    "full_coverage": full_coverage,
                    "predictions": predictions,
                }
                detail_file.write(json.dumps(record, separators=(",", ":")))
                detail_file.write("\n")

                pair_count += 1
                full_coverage_count += full_coverage
                summary_pairs.append(
                    {
                        "pair_id": pair["id"],
                        "sequences_predicted": predicted_count,
                        "sequences_total": len(predictions),
                        "full_coverage": full_coverage,
                    }
                )
        os.replace(detail_tmp_path, detail_path)

        summary = {
            "topology": topology.value,
            "retained_sequence_count": len(rotated_lengths),
            "excluded_sequence_count": len(exclusions),
            "pair_count": pair_count,
            "pairs_with_full_coverage": full_coverage_count,
            "pairs_with_partial_coverage": pair_count - full_coverage_count,
            "pairs": summary_pairs,
        }
        summary_path = stage_dir / "product_predictions_summary.json"
        summary_tmp_path = stage_dir / "product_predictions_summary.json.tmp"
        summary_tmp_path.write_text(json.dumps(summary, indent=2))
        os.replace(summary_tmp_path, summary_path)

        warnings: list[str] = []
        if pair_count and summary["pairs_with_partial_coverage"]:
            warnings.append(
                f"{summary['pairs_with_partial_coverage']} of {pair_count} pair(s) do not "
                "produce a predicted product on every retained sequence -- see full_coverage per pair"
            )
        if not pair_count:
            warnings.append("no pairs to predict products for (Stage 08 produced none)")

        return StageResult(
            status=StageStatus.COMPLETED,
            outputs={"product_predictions": detail_path, "product_predictions_summary": summary_path},
            warnings=warnings,
        )


def _compact_binding(evaluation: dict[str, Any]) -> dict[str, Any]:
    """Only the fields ARCHITECTURE.md's Stage 09 report actually asks for
    (binding, positions, mismatches) -- deliberately drops Stage 07's own
    fields (tm, gc, hairpin, homodimer, coverage) rather than copying them
    into every one of tens of millions of per-pair-per-sequence records; a
    reader who wants those already has them in Stage 07's own output, keyed
    by the same candidate_id/sequence_id pair.
    """
    return {
        "sequence_id": evaluation["sequence_id"],
        "binds": evaluation["binds"],
        "position": evaluation["position"],
        "mismatch_count": evaluation["mismatch_count"],
        "three_prime_mismatch": evaluation["three_prime_mismatch"],
    }


def _predict_one(
    forward_evaluation: dict[str, Any],
    reverse_evaluation: dict[str, Any],
    forward_len: int,
    reverse_len: int,
    rotated_length: int,
    topology: Topology,
) -> dict[str, Any]:
    forward_binding = _compact_binding(forward_evaluation)
    reverse_binding = _compact_binding(reverse_evaluation)

    if not forward_binding["binds"] or not reverse_binding["binds"]:
        return {
            "sequence_id": forward_binding["sequence_id"],
            "status": "primer_missing",
            "forward_binding": forward_binding,
            "reverse_binding": reverse_binding,
            "amplicon_length": None,
            "wraps_origin": None,
        }

    f_start = forward_binding["position"]
    f_end = f_start + forward_len
    r_start = reverse_binding["position"]
    r_end = r_start + reverse_len

    if f_end <= r_start:
        wraps = False
        amplicon_length = r_end - f_start
    elif topology == Topology.CIRCULAR and r_end <= f_start:
        wraps = True
        amplicon_length = (rotated_length - f_start) + r_end
    else:
        return {
            "sequence_id": forward_binding["sequence_id"],
            "status": "orientation_invalid",
            "forward_binding": forward_binding,
            "reverse_binding": reverse_binding,
            "amplicon_length": None,
            "wraps_origin": None,
        }

    status = "mismatch_warning" if (forward_binding["mismatch_count"] or reverse_binding["mismatch_count"]) else "predicted"
    return {
        "sequence_id": forward_binding["sequence_id"],
        "status": status,
        "forward_binding": forward_binding,
        "reverse_binding": reverse_binding,
        "amplicon_length": amplicon_length,
        "wraps_origin": wraps,
    }
