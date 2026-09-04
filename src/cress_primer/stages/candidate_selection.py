from __future__ import annotations

import json
from typing import Any

from cress_primer.artifacts import Artifact
from cress_primer.manifest import StageStatus
from cress_primer.pipeline import Stage, StageContext, StageResult
from cress_primer.primers.thermodynamics import (
    calculate_gc_percent,
    calculate_tm,
    has_hairpin_risk,
    has_homodimer_risk,
)

_REQUIRED_INPUTS = ("candidates", "conserved_regions")


class CandidateSelectionStage(Stage):
    """Pre-pairing candidate filter (added after Milestone 18 real-data
    validation; not one of ARCHITECTURE.md's numbered 00-10 stages -- same
    "cross-cutting enrichment/filter" pattern as `ranking.py`, not renumbering
    the stages after it).

    Runs between Stage 06 (candidate generation) and Stage 07 (candidate
    evaluation). On real data (116 real genomes), Stage 06 alone produced
    2,128 candidates per strand, which Stage 08's exhaustive pairing turned
    into 204,737 pairs -- far more than anyone would actually review, and the
    root cause of Stage 09's OOM before that was separately fixed. Mirrors
    primer3's actual approach: score individual oligos on cheap, intrinsic
    properties first, keep only the best N per strand, and only pair (let
    alone specificity-test against every isolate) the survivors.

    Deliberately excludes any cross-isolate specificity signal from the score
    -- this stage runs *before* Stage 07's per-isolate evaluation, precisely
    so that expensive per-isolate work only ever runs on this stage's output,
    not on the full Stage 06 pool. The score is Tm + GC (closeness to the
    configured optimum), self-structure risk (hairpin/homodimer), and
    source-region conservation (Stage 05's similarity) -- all computable from
    the candidate and conserved-region data alone.

    Outputs its filtered candidate list under the artifact name `candidates`
    (shadowing Stage 06's registration in the pipeline's flat artifact
    namespace, per pipeline.py's `available_artifacts`) -- every downstream
    stage (07, 08, ranking, reporting) already reads a generically-named
    `candidates` input and requires no code change to transparently operate
    on the reduced set instead of Stage 06's full one.
    """

    name = "candidate_selection"
    version = "1"
    relevant_config_keys = (
        "selection.max_forward_candidates",
        "selection.max_reverse_candidates",
        "selection.thermo_weight",
        "selection.structure_weight",
        "selection.conservation_weight",
        "primer.tm_constraints",
        "primer.gc_constraints",
    )

    def run(self, context: StageContext, inputs: dict[str, Artifact]) -> StageResult:
        missing = [name for name in _REQUIRED_INPUTS if name not in inputs]
        if missing:
            return StageResult(
                status=StageStatus.FAILED,
                error=f"missing required input artifact(s): {', '.join(missing)}",
            )

        candidates_report = json.loads(inputs["candidates"].path.read_text())
        regions_report = json.loads(inputs["conserved_regions"].path.read_text())
        region_by_id = {r["id"]: r for r in regions_report["regions"]}

        config = context.config
        weights = config.selection
        tm_c = config.primer.tm_constraints
        gc_c = config.primer.gc_constraints

        scored = [
            {**candidate, "selection_score": _score(candidate, region_by_id, weights, tm_c, gc_c)}
            for candidate in candidates_report["candidates"]
        ]

        forward = sorted(
            (c for c in scored if c["strand"] == "forward"),
            key=lambda c: c["selection_score"],
            reverse=True,
        )
        reverse = sorted(
            (c for c in scored if c["strand"] == "reverse"),
            key=lambda c: c["selection_score"],
            reverse=True,
        )
        selected_forward = forward[: weights.max_forward_candidates]
        selected_reverse = reverse[: weights.max_reverse_candidates]
        selected = selected_forward + selected_reverse

        stage_dir = context.stage_dir(self.name)
        report = {
            "max_forward_candidates": weights.max_forward_candidates,
            "max_reverse_candidates": weights.max_reverse_candidates,
            "forward_candidate_count_before": len(forward),
            "reverse_candidate_count_before": len(reverse),
            "candidate_count": len(selected),
            "candidates": selected,
        }
        report_path = stage_dir / "selected_candidates.json"
        report_path.write_text(json.dumps(report, indent=2))

        warnings: list[str] = []
        if not selected:
            warnings.append("no candidates survived selection (Stage 06 produced none)")
        if forward and len(forward) < weights.max_forward_candidates:
            warnings.append(
                f"only {len(forward)} forward candidate(s) available, fewer than "
                f"max_forward_candidates={weights.max_forward_candidates} -- all were kept"
            )
        if reverse and len(reverse) < weights.max_reverse_candidates:
            warnings.append(
                f"only {len(reverse)} reverse candidate(s) available, fewer than "
                f"max_reverse_candidates={weights.max_reverse_candidates} -- all were kept"
            )

        return StageResult(
            status=StageStatus.COMPLETED, outputs={"candidates": report_path}, warnings=warnings
        )


def _score(
    candidate: dict[str, Any],
    region_by_id: dict[str, Any],
    weights: Any,
    tm_c: Any,
    gc_c: Any,
) -> float:
    representative = candidate["concrete_variants"][0] if candidate["concrete_variants"] else candidate["sequence"]

    tm = calculate_tm(representative)
    tm_range = max(tm_c.max_tm - tm_c.min_tm, 1e-9)
    tm_component = max(0.0, 1.0 - min(1.0, abs(tm - tm_c.optimal_tm) / tm_range))

    gc = calculate_gc_percent(representative)
    gc_mid = (gc_c.min_gc_percent + gc_c.max_gc_percent) / 2
    gc_range = max(gc_c.max_gc_percent - gc_c.min_gc_percent, 1e-9)
    gc_component = max(0.0, 1.0 - min(1.0, abs(gc - gc_mid) / gc_range))

    thermo_score = (tm_component + gc_component) / 2

    hairpin = has_hairpin_risk(representative)
    homodimer = has_homodimer_risk(representative)
    structure_score = max(0.0, 1.0 - 0.5 * hairpin - 0.5 * homodimer)

    similarities = [
        region_by_id[rid]["similarity"] for rid in candidate["source_region_ids"] if rid in region_by_id
    ]
    conservation_score = sum(similarities) / len(similarities) if similarities else 0.0

    score = (
        weights.thermo_weight * thermo_score
        + weights.structure_weight * structure_score
        + weights.conservation_weight * conservation_score
    )
    return max(0.0, min(1.0, score))
