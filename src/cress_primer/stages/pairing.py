from __future__ import annotations

import json
from typing import Any

from cress_primer.artifacts import Artifact
from cress_primer.manifest import StageStatus
from cress_primer.pipeline import Stage, StageContext, StageResult

_REQUIRED_INPUTS = ("primer3_pairs", "candidate_evaluations")


class PairingStage(Stage):
    """Finalizes primer3-proposed pairs into the `pairs` artifact every
    downstream stage reads.

    primer3_design already did the actual pairing (forward/reverse geometry,
    product size, heterodimer risk via COMPL_ANY/COMPL_END) using only the
    one consensus template it was designed against. This stage's only job is
    the one filter that genuinely needs per-isolate data that didn't exist
    yet at design time: dropping any pair whose forward/reverse primers'
    *real*, per-isolate-averaged Tm (from candidate_evaluation, computed
    against every individual retained sequence's actual content, not just
    the consensus) differ by more than `pairing.max_tm_difference`. That's
    why this stage runs after candidate_evaluation rather than being folded
    into primer3_design.
    """

    name = "08_pairing"
    version = "2"
    relevant_config_keys = ("pairing.max_tm_difference",)

    def run(self, context: StageContext, inputs: dict[str, Artifact]) -> StageResult:
        missing = [name for name in _REQUIRED_INPUTS if name not in inputs]
        if missing:
            return StageResult(
                status=StageStatus.FAILED,
                error=f"missing required input artifact(s): {', '.join(missing)}",
            )

        primer3_pairs_report = json.loads(inputs["primer3_pairs"].path.read_text())
        evaluations_report = json.loads(inputs["candidate_evaluations"].path.read_text())
        eval_by_candidate = {c["candidate_id"]: c for c in evaluations_report["candidates"]}

        max_tm_diff = context.config.pairing.max_tm_difference

        pairs: list[dict[str, Any]] = []
        skipped_tm = 0
        for raw_pair in primer3_pairs_report["pairs"]:
            f_eval = eval_by_candidate.get(raw_pair["forward_id"])
            r_eval = eval_by_candidate.get(raw_pair["reverse_id"])
            f_tm = f_eval["aggregate"]["mean_tm"] if f_eval else None
            r_tm = r_eval["aggregate"]["mean_tm"] if r_eval else None

            if f_tm is None or r_tm is None:
                continue  # neither primer binds any retained sequence -- nothing to report

            tm_difference = abs(f_tm - r_tm)
            if tm_difference > max_tm_diff:
                skipped_tm += 1
                continue

            pairs.append(
                {
                    "id": raw_pair["id"],
                    "forward_id": raw_pair["forward_id"],
                    "reverse_id": raw_pair["reverse_id"],
                    "amplicon_interval": raw_pair["amplicon_interval"],
                    "wraps_origin": raw_pair["wraps_origin"],
                    "product_length": raw_pair["product_length"],
                    "forward_tm": f_tm,
                    "reverse_tm": r_tm,
                    "tm_difference": tm_difference,
                    "primer3_pair_penalty": raw_pair["primer3_pair_penalty"],
                }
            )

        stage_dir = context.stage_dir(self.name)
        report = {
            "max_tm_difference": max_tm_diff,
            "raw_pair_count": len(primer3_pairs_report["pairs"]),
            "pair_count": len(pairs),
            "pairs": pairs,
        }
        report_path = stage_dir / "pairs.json"
        report_path.write_text(json.dumps(report, indent=2))

        warnings: list[str] = []
        if not primer3_pairs_report["pairs"]:
            warnings.append("no compatible primer pairs found (primer3_design produced none)")
        elif not pairs:
            warnings.append(
                f"all {len(primer3_pairs_report['pairs'])} primer3-designed pair(s) were dropped -- "
                f"{skipped_tm} exceeded max_tm_difference={max_tm_diff}; consider widening it"
            )
        elif skipped_tm:
            warnings.append(
                f"{skipped_tm} pair(s) dropped for exceeding max_tm_difference={max_tm_diff} "
                "(measured from real per-isolate Tm, not primer3's consensus-only estimate)"
            )

        return StageResult(
            status=StageStatus.COMPLETED,
            outputs={"pairs": report_path},
            warnings=warnings,
            summary=f"finalized {len(pairs)} of {len(primer3_pairs_report['pairs'])} primer3-designed pair(s)",
        )
