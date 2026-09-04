from __future__ import annotations

import bisect
import json
from typing import Any

from cress_primer.artifacts import Artifact
from cress_primer.iupac import reverse_complement
from cress_primer.manifest import StageStatus
from cress_primer.models.coordinates import CircularInterval, LinearInterval
from cress_primer.models.sequence import Topology
from cress_primer.pipeline import Stage, StageContext, StageResult
from cress_primer.primers.thermodynamics import DEFAULT_MIN_DIMER_RUN

_REQUIRED_INPUTS = ("candidates", "candidate_evaluations", "conserved_regions")


def _kmer_set(sequence: str, k: int = DEFAULT_MIN_DIMER_RUN) -> frozenset[str]:
    if len(sequence) < k:
        return frozenset()
    return frozenset(sequence[i : i + k] for i in range(len(sequence) - k + 1))


class PairingStage(Stage):
    """Stage 08: pairs compatible forward/reverse candidates into amplicons
    (ARCHITECTURE.md Stage 08).

    Scope note: only candidates whose *own* binding_interval doesn't itself
    wrap the origin are considered here (the rare case of an individual
    primer site straddling the origin, not the amplicon between two ordinary
    primers). The amplicon *between* two primers crossing the origin is fully
    supported and is the actual "circular" requirement this stage exists for.

    All product geometry goes through LinearInterval/CircularInterval — no
    separate circular arithmetic (IMPLEMENTATION_PLAN.md M13): the amplicon is
    literally constructed as `CircularInterval(forward_start, reverse_end,
    alignment_length)` when it wraps, letting the same interval type used
    everywhere else in the pipeline handle the length/containment math.

    Performance: naive O(forward x reverse) scanning is too slow at realistic
    candidate-pool sizes (empirically confirmed: ~3,300 candidates per strand
    from an ~1.8kb genome took minutes). Reverse candidates are pre-sorted by
    start position; for each forward candidate, `bisect` narrows the search to
    only the reverse candidates whose start position could *possibly* fall
    within the configured product-size window (both the non-wrapping and,
    for circular topology, the wrapping case), using deliberately loose
    (never-excluding) bounds -- the exact product-size/Tm/dimer/coverage
    checks still run on every candidate in that narrowed range, so this only
    changes which candidates get looked at, never which pairs get accepted.
    """

    name = "08_pairing"
    version = "1"
    relevant_config_keys = (
        "topology",
        "pairing.product_size_min",
        "pairing.product_size_max",
        "pairing.max_tm_difference",
    )

    def run(self, context: StageContext, inputs: dict[str, Artifact]) -> StageResult:
        missing = [name for name in _REQUIRED_INPUTS if name not in inputs]
        if missing:
            return StageResult(
                status=StageStatus.FAILED,
                error=f"missing required input artifact(s): {', '.join(missing)}",
            )

        candidates_report = json.loads(inputs["candidates"].path.read_text())
        evaluations_report = json.loads(inputs["candidate_evaluations"].path.read_text())
        conserved_regions_report = json.loads(inputs["conserved_regions"].path.read_text())
        alignment_length = conserved_regions_report["alignment_length"]

        eval_by_candidate = {c["candidate_id"]: c for c in evaluations_report["candidates"]}

        forward = [
            c
            for c in candidates_report["candidates"]
            if c["strand"] == "forward" and c["binding_interval"]["type"] == "linear"
        ]
        reverse = [
            c
            for c in candidates_report["candidates"]
            if c["strand"] == "reverse" and c["binding_interval"]["type"] == "linear"
        ]

        config = context.config
        topology = config.topology
        pmin = config.pairing.product_size_min
        pmax = config.pairing.product_size_max
        max_tm_diff = config.pairing.max_tm_difference
        max_reverse_len = max((r["length"] for r in reverse), default=0)

        reverse_sorted = sorted(reverse, key=lambda c: c["binding_interval"]["start"])
        reverse_starts = [c["binding_interval"]["start"] for c in reverse_sorted]
        # Precomputed once per candidate rather than per (forward, reverse) pair --
        # this was the dominant cost before optimization (reverse_complement +
        # k-mer set construction repeated on every single comparison).
        reverse_rc_kmers = {r["id"]: _kmer_set(reverse_complement(r["sequence"])) for r in reverse}

        pairs: list[dict[str, Any]] = []
        pair_count = 0
        for f in forward:
            f_start, f_end = f["binding_interval"]["start"], f["binding_interval"]["end"]
            f_eval = eval_by_candidate.get(f["id"])
            if f_eval is None or f_eval["aggregate"]["mean_tm"] is None:
                continue
            f_kmers = _kmer_set(f["sequence"])

            candidates_to_check = []
            # non-wrapping: r_start in [f_end, f_start + pmax] (loose upper bound)
            lo = bisect.bisect_left(reverse_starts, f_end)
            hi = bisect.bisect_right(reverse_starts, f_start + pmax)
            candidates_to_check.extend(reverse_sorted[lo:hi])

            if topology == Topology.CIRCULAR:
                # wrapping: r_start <= f_start (loose), and r_end >= pmin - (alignment_length -
                # f_start) at minimum, so r_start >= that minus max reverse length (loose)
                wrap_lo_bound = max(0, pmin - (alignment_length - f_start) - max_reverse_len)
                wrap_lo = bisect.bisect_left(reverse_starts, wrap_lo_bound)
                wrap_hi = bisect.bisect_right(reverse_starts, f_start)
                candidates_to_check.extend(reverse_sorted[wrap_lo:wrap_hi])

            for r in candidates_to_check:
                r_start, r_end = r["binding_interval"]["start"], r["binding_interval"]["end"]

                wraps = False
                if f_end <= r_start:
                    product_start, product_end = f_start, r_end
                elif topology == Topology.CIRCULAR and r_end <= f_start:
                    product_start, product_end = f_start, r_end
                    wraps = True
                else:
                    continue  # not a valid inward-facing orientation

                product_length = (
                    (alignment_length - product_start) + product_end if wraps else product_end - product_start
                )
                if not (pmin <= product_length <= pmax):
                    continue

                r_eval = eval_by_candidate.get(r["id"])
                if r_eval is None or r_eval["aggregate"]["mean_tm"] is None:
                    continue

                f_tm = f_eval["aggregate"]["mean_tm"]
                r_tm = r_eval["aggregate"]["mean_tm"]
                if abs(f_tm - r_tm) > max_tm_diff:
                    continue

                if f_kmers & reverse_rc_kmers[r["id"]]:
                    continue

                common_binding_fraction = _common_binding_fraction(f_eval, r_eval)
                if common_binding_fraction <= 0:
                    continue

                pair_count += 1
                interval: LinearInterval | CircularInterval
                if wraps:
                    interval = CircularInterval(
                        start=product_start, end=product_end, sequence_length=alignment_length
                    )
                else:
                    interval = LinearInterval(product_start, product_end)

                pairs.append(
                    {
                        "id": f"pair_{pair_count}",
                        "forward_id": f["id"],
                        "reverse_id": r["id"],
                        "amplicon_interval": _interval_to_dict(interval),
                        "wraps_origin": wraps,
                        "product_length": interval.length(),
                        "forward_tm": f_tm,
                        "reverse_tm": r_tm,
                        "tm_difference": abs(f_tm - r_tm),
                        "common_binding_fraction": common_binding_fraction,
                    }
                )

        stage_dir = context.stage_dir(self.name)
        report = {
            "topology": topology.value,
            "product_size_min": pmin,
            "product_size_max": pmax,
            "max_tm_difference": max_tm_diff,
            "forward_candidate_count": len(forward),
            "reverse_candidate_count": len(reverse),
            "pair_count": len(pairs),
            "pairs": pairs,
        }
        report_path = stage_dir / "pairs.json"
        report_path.write_text(json.dumps(report, indent=2))

        warnings: list[str] = []
        if not pairs:
            warnings.append(
                "no compatible primer pairs found -- consider widening product_size_min/max, "
                "max_tm_difference, or the primer length range"
            )

        return StageResult(status=StageStatus.COMPLETED, outputs={"pairs": report_path}, warnings=warnings)


def _common_binding_fraction(f_eval: dict[str, Any], r_eval: dict[str, Any]) -> float:
    f_bound = {e["sequence_id"] for e in f_eval["evaluations"] if e["binds"]}
    r_bound = {e["sequence_id"] for e in r_eval["evaluations"] if e["binds"]}
    total = f_eval["aggregate"]["sequences_evaluated"]
    if not total:
        return 0.0
    return len(f_bound & r_bound) / total


def _interval_to_dict(interval: LinearInterval | CircularInterval) -> dict[str, Any]:
    if isinstance(interval, CircularInterval):
        return {
            "type": "circular",
            "start": interval.start,
            "end": interval.end,
            "sequence_length": interval.sequence_length,
        }
    return {"type": "linear", "start": interval.start, "end": interval.end}
