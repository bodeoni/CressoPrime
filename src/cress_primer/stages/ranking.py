from __future__ import annotations

import json
from typing import Any

from cress_primer.artifacts import Artifact
from cress_primer.manifest import StageStatus
from cress_primer.pipeline import Stage, StageContext, StageResult

_REQUIRED_INPUTS = (
    "pairs",
    "product_predictions_summary",
    "candidate_evaluations",
    "candidates",
    "conserved_regions",
)


class RankingStage(Stage):
    """Transparent, interpretable pair ranking. A cross-cutting enrichment on
    the pairing stage's output rather than a stage in its own right -- every
    component penalty is persisted alongside the final number, not just the
    total, and every weight lives in `AnalysisConfig.ranking` (documented
    there) rather than being hard-coded here.

    Follows primer3's own convention: a sum of penalties, lower is better --
    not a clamped weighted average. `primer3_pair_penalty` (captured
    verbatim from the design stage, real nearest-neighbor thermodynamics) is
    used as-is; the configured weights only scale CressoPrime's own
    multi-isolate-specific penalty terms on top of it, since primer3 never
    sees more than the one consensus template and has no equivalent of
    "coverage across every retained isolate" or "conservation of the source
    region" -- that judgment is this tool's own addition, not primer3's.

    Truncates to `ranking.max_final_pairs` after sorting -- the untruncated
    count is still recorded as `pair_count_before_cap`, so nothing is
    silently hidden.
    """

    name = "ranking"
    version = "4"
    relevant_config_keys = ("ranking",)

    def run(self, context: StageContext, inputs: dict[str, Artifact]) -> StageResult:
        missing = [name for name in _REQUIRED_INPUTS if name not in inputs]
        if missing:
            return StageResult(
                status=StageStatus.FAILED,
                error=f"missing required input artifact(s): {', '.join(missing)}",
            )

        pairs_report = json.loads(inputs["pairs"].path.read_text())
        predictions_report = json.loads(inputs["product_predictions_summary"].path.read_text())
        evaluations_report = json.loads(inputs["candidate_evaluations"].path.read_text())
        candidates_report = json.loads(inputs["candidates"].path.read_text())
        regions_report = json.loads(inputs["conserved_regions"].path.read_text())

        eval_by_id = {c["candidate_id"]: c for c in evaluations_report["candidates"]}
        candidate_by_id = {c["id"]: c for c in candidates_report["candidates"]}
        predictions_by_pair = {p["pair_id"]: p for p in predictions_report["pairs"]}
        region_by_id = {r["id"]: r for r in regions_report["regions"]}

        weights = context.config.ranking

        ranked: list[dict[str, Any]] = []
        for pair in pairs_report["pairs"]:
            f_eval = eval_by_id[pair["forward_id"]]
            r_eval = eval_by_id[pair["reverse_id"]]
            f_cand = candidate_by_id[pair["forward_id"]]
            r_cand = candidate_by_id[pair["reverse_id"]]
            prediction = predictions_by_pair[pair["id"]]

            components = _penalty_components(f_eval, r_eval, f_cand, r_cand, prediction, region_by_id)
            final_penalty = (
                pair["primer3_pair_penalty"]
                + weights.coverage_penalty_weight * components["coverage_penalty"]
                + weights.conservation_penalty_weight * components["conservation_penalty"]
                + weights.mismatch_penalty_weight * components["mismatch_penalty"]
                + weights.three_prime_penalty_weight * components["three_prime_penalty"]
            )
            components["primer3_pair_penalty"] = pair["primer3_pair_penalty"]

            ranked.append({"pair_id": pair["id"], "final_penalty": final_penalty, "components": components})

        ranked.sort(key=lambda r: r["final_penalty"])
        pair_count_before_cap = len(ranked)
        if weights.max_final_pairs is not None:
            ranked = ranked[: weights.max_final_pairs]

        stage_dir = context.stage_dir(self.name)
        report = {
            "weights": {
                "coverage_penalty_weight": weights.coverage_penalty_weight,
                "conservation_penalty_weight": weights.conservation_penalty_weight,
                "mismatch_penalty_weight": weights.mismatch_penalty_weight,
                "three_prime_penalty_weight": weights.three_prime_penalty_weight,
            },
            "max_final_pairs": weights.max_final_pairs,
            "pair_count_before_cap": pair_count_before_cap,
            "pair_count": len(ranked),
            "rankings": ranked,
        }
        report_path = stage_dir / "rankings.json"
        report_path.write_text(json.dumps(report, indent=2))

        warnings: list[str] = []
        if not ranked:
            warnings.append("no pairs to rank (pairing produced none)")
        elif pair_count_before_cap > len(ranked):
            warnings.append(
                f"{pair_count_before_cap} pair(s) passed pairing/ranking; showing the top "
                f"{len(ranked)} (max_final_pairs) -- see pair_count_before_cap for the full count"
            )

        return StageResult(
            status=StageStatus.COMPLETED,
            outputs={"rankings": report_path},
            warnings=warnings,
            summary=f"ranked and kept top {len(ranked)} of {pair_count_before_cap} pair(s)",
        )


def _penalty_components(
    f_eval: dict[str, Any],
    r_eval: dict[str, Any],
    f_cand: dict[str, Any],
    r_cand: dict[str, Any],
    prediction: dict[str, Any],
    region_by_id: dict[str, Any],
) -> dict[str, float]:
    # coverage: fraction of retained sequences with NO predicted product (0 = perfect coverage)
    total = prediction["sequences_total"]
    coverage_fraction = prediction["sequences_predicted"] / total if total else 0.0
    coverage_penalty = 1.0 - coverage_fraction

    # conservation: 1 - mean similarity of every conserved region either primer came from
    region_ids = set(f_cand["source_region_ids"]) | set(r_cand["source_region_ids"])
    similarities = [region_by_id[rid]["similarity"] for rid in region_ids if rid in region_by_id]
    mean_similarity = sum(similarities) / len(similarities) if similarities else 0.0
    conservation_penalty = 1.0 - mean_similarity

    # mismatch penalty: mean fraction of primer length that mismatches, per side
    f_len, r_len = len(f_eval["sequence"]), len(r_eval["sequence"])
    f_frac = (f_eval["aggregate"]["mean_mismatch_count"] or 0) / f_len if f_len else 0.0
    r_frac = (r_eval["aggregate"]["mean_mismatch_count"] or 0) / r_len if r_len else 0.0
    mismatch_penalty = max(0.0, min(1.0, (f_frac + r_frac) / 2))

    # 3' penalty: fraction of binding isolates where either primer has a
    # mismatch in its last 3 nt -- separate from mismatch_penalty above
    # because a 3' mismatch disproportionately blocks extension (PCR fails
    # outright) rather than just proportionally weakening binding affinity
    # like an internal mismatch.
    f_bound = f_eval["aggregate"]["sequences_bound"]
    r_bound = r_eval["aggregate"]["sequences_bound"]
    f_3p_frac = f_eval["aggregate"]["three_prime_mismatch_count"] / f_bound if f_bound else 0.0
    r_3p_frac = r_eval["aggregate"]["three_prime_mismatch_count"] / r_bound if r_bound else 0.0
    three_prime_penalty = max(0.0, min(1.0, (f_3p_frac + r_3p_frac) / 2))

    return {
        "coverage_penalty": coverage_penalty,
        "conservation_penalty": conservation_penalty,
        "mismatch_penalty": mismatch_penalty,
        "three_prime_penalty": three_prime_penalty,
    }
