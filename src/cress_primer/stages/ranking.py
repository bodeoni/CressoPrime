from __future__ import annotations

import json
from typing import Any

from cress_primer.artifacts import Artifact
from cress_primer.config import RankingConfig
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
    """Transparent, interpretable pair ranking (IMPLEMENTATION_PLAN.md M15).

    Not a numbered ARCHITECTURE.md pipeline stage on its own -- like
    degenerate primer support (M11), this is a cross-cutting enrichment (on
    Stage 08's pairs) rather than a new stage in the 00-10 sequence. Every
    component score/penalty is persisted alongside the final score, not just
    the final number, and every weight lives in `AnalysisConfig.ranking`
    (documented there) rather than being hard-coded here.

    Truncates to `ranking.max_final_pairs` after sorting (added after
    Milestone 18 real-data validation, where an unbounded final report was
    itself part of the "outrageous number of primers" problem) -- the
    untruncated count is still recorded as `pair_count_before_cap`, so
    nothing is silently hidden.
    """

    name = "ranking"
    version = "3"
    relevant_config_keys = (
        "ranking",
        "primer.tm_constraints",
        "primer.gc_constraints",
        "pairing.product_size_min",
        "pairing.product_size_max",
    )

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

        config = context.config
        weights = config.ranking
        pmin = config.pairing.product_size_min
        pmax = config.pairing.product_size_max
        tm_c = config.primer.tm_constraints
        gc_c = config.primer.gc_constraints

        ranked: list[dict[str, Any]] = []
        for pair in pairs_report["pairs"]:
            f_eval = eval_by_id[pair["forward_id"]]
            r_eval = eval_by_id[pair["reverse_id"]]
            f_cand = candidate_by_id[pair["forward_id"]]
            r_cand = candidate_by_id[pair["reverse_id"]]
            prediction = predictions_by_pair[pair["id"]]

            components = _score_components(
                pair, f_eval, r_eval, f_cand, r_cand, prediction, region_by_id, pmin, pmax, tm_c, gc_c
            )
            final_score = max(
                0.0,
                min(
                    1.0,
                    weights.coverage_weight * components["coverage_score"]
                    + weights.conservation_weight * components["conservation_score"]
                    + weights.thermo_weight * components["thermo_score"]
                    + weights.specificity_weight * components["specificity_score"]
                    + weights.product_weight * components["product_score"]
                    - weights.degeneracy_penalty_weight * components["degeneracy_penalty"]
                    - weights.mismatch_penalty_weight * components["mismatch_penalty"]
                    - weights.three_prime_penalty_weight * components["three_prime_penalty"],
                ),
            )

            ranked.append({"pair_id": pair["id"], "final_score": final_score, "components": components})

        ranked.sort(key=lambda r: r["final_score"], reverse=True)
        pair_count_before_cap = len(ranked)
        if weights.max_final_pairs is not None:
            ranked = ranked[: weights.max_final_pairs]

        stage_dir = context.stage_dir(self.name)
        report = {
            "weights": {
                "coverage_weight": weights.coverage_weight,
                "conservation_weight": weights.conservation_weight,
                "thermo_weight": weights.thermo_weight,
                "specificity_weight": weights.specificity_weight,
                "product_weight": weights.product_weight,
                "degeneracy_penalty_weight": weights.degeneracy_penalty_weight,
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
            warnings.append("no pairs to rank (Stage 08 produced none)")
        elif pair_count_before_cap > len(ranked):
            warnings.append(
                f"{pair_count_before_cap} pair(s) passed pairing/ranking; showing the top "
                f"{len(ranked)} (max_final_pairs) -- see pair_count_before_cap for the full count"
            )

        return StageResult(status=StageStatus.COMPLETED, outputs={"rankings": report_path}, warnings=warnings)


def _score_components(
    pair: dict[str, Any],
    f_eval: dict[str, Any],
    r_eval: dict[str, Any],
    f_cand: dict[str, Any],
    r_cand: dict[str, Any],
    prediction: dict[str, Any],
    region_by_id: dict[str, Any],
    pmin: int,
    pmax: int,
    tm_c: Any,
    gc_c: Any,
) -> dict[str, float]:
    # coverage: fraction of retained sequences that get a predicted product
    total = prediction["sequences_total"]
    coverage_score = prediction["sequences_predicted"] / total if total else 0.0

    # conservation: mean similarity of every conserved region either primer came from
    region_ids = set(f_cand["source_region_ids"]) | set(r_cand["source_region_ids"])
    similarities = [region_by_id[rid]["similarity"] for rid in region_ids if rid in region_by_id]
    conservation_score = sum(similarities) / len(similarities) if similarities else 0.0

    # thermo: how close each primer's Tm/GC is to the configured optimum/midpoint
    f_tm, r_tm = f_eval["aggregate"]["mean_tm"], r_eval["aggregate"]["mean_tm"]
    tm_range = max(tm_c.max_tm - tm_c.min_tm, 1e-9)
    tm_component = 1.0
    if f_tm is not None and r_tm is not None:
        tm_deviation = (abs(f_tm - tm_c.optimal_tm) + abs(r_tm - tm_c.optimal_tm)) / 2
        tm_component = max(0.0, 1.0 - min(1.0, tm_deviation / tm_range))

    f_gc, r_gc = f_eval["aggregate"]["mean_gc"], r_eval["aggregate"]["mean_gc"]
    gc_mid = (gc_c.min_gc_percent + gc_c.max_gc_percent) / 2
    gc_range = max(gc_c.max_gc_percent - gc_c.min_gc_percent, 1e-9)
    gc_component = 1.0
    if f_gc is not None and r_gc is not None:
        gc_deviation = (abs(f_gc - gc_mid) + abs(r_gc - gc_mid)) / 2
        gc_component = max(0.0, 1.0 - min(1.0, gc_deviation / gc_range))

    thermo_score = (tm_component + gc_component) / 2

    # specificity: penalize any observed self-structure risk (heterodimer risk
    # was already a hard filter in Stage 08, so every surviving pair passed it)
    any_hairpin = any(e["hairpin"] for e in f_eval["evaluations"] + r_eval["evaluations"] if e["binds"])
    any_homodimer = any(e["homodimer"] for e in f_eval["evaluations"] + r_eval["evaluations"] if e["binds"])
    specificity_score = max(0.0, 1.0 - 0.5 * any_hairpin - 0.5 * any_homodimer)

    # product: how close to the middle of the configured size window
    product_length = pair["product_length"]
    midpoint = (pmin + pmax) / 2
    half_range = max((pmax - pmin) / 2, 1e-9)
    product_score = max(0.0, 1.0 - min(1.0, abs(product_length - midpoint) / half_range))

    # degeneracy penalty: 0 for non-degenerate, approaching 1 as degeneracy grows
    max_degeneracy = max(f_eval["degeneracy"], r_eval["degeneracy"])
    degeneracy_penalty = 1.0 - 1.0 / max_degeneracy

    # mismatch penalty: mean fraction of primer length that mismatches, per side
    f_len, r_len = len(f_eval["sequence"]), len(r_eval["sequence"])
    f_frac = (f_eval["aggregate"]["mean_mismatch_count"] or 0) / f_len if f_len else 0.0
    r_frac = (r_eval["aggregate"]["mean_mismatch_count"] or 0) / r_len if r_len else 0.0
    mismatch_penalty = max(0.0, min(1.0, (f_frac + r_frac) / 2))

    # 3' penalty: fraction of binding isolates where either primer has a
    # mismatch in its last 3 nt -- separate from mismatch_penalty above
    # because a 3' mismatch disproportionately blocks extension (PCR fails
    # outright) rather than just proportionally weakening binding affinity
    # like an internal mismatch. Uses three_prime_mismatch_count, which Stage
    # 07 always computes but which went unused here until Milestone 18
    # real-data validation surfaced the gap.
    f_bound = f_eval["aggregate"]["sequences_bound"]
    r_bound = r_eval["aggregate"]["sequences_bound"]
    f_3p_frac = f_eval["aggregate"]["three_prime_mismatch_count"] / f_bound if f_bound else 0.0
    r_3p_frac = r_eval["aggregate"]["three_prime_mismatch_count"] / r_bound if r_bound else 0.0
    three_prime_penalty = max(0.0, min(1.0, (f_3p_frac + r_3p_frac) / 2))

    return {
        "coverage_score": coverage_score,
        "conservation_score": conservation_score,
        "thermo_score": thermo_score,
        "specificity_score": specificity_score,
        "product_score": product_score,
        "degeneracy_penalty": degeneracy_penalty,
        "mismatch_penalty": mismatch_penalty,
        "three_prime_penalty": three_prime_penalty,
    }
