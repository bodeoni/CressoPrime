from __future__ import annotations

import json
from typing import Any

from cress_primer.artifacts import Artifact
from cress_primer.io.fasta import parse_fasta
from cress_primer.iupac import reverse_complement
from cress_primer.manifest import StageStatus
from cress_primer.models.coordinates import (
    AlignmentCoordinateMap,
    CircularInterval,
    Coordinate,
    CoordinateSpace,
    LinearInterval,
)
from cress_primer.models.evaluation import PrimerEvaluation
from cress_primer.pipeline import Stage, StageContext, StageResult
from cress_primer.primers.thermodynamics import calculate_gc_percent, calculate_tm, has_hairpin_risk, has_homodimer_risk


class CandidateEvaluationStage(Stage):
    """Stage 07: evaluates every Stage 06 candidate against every individually
    retained sequence's actual (gap-aware) content, not just the consensus it
    was proposed from (ARCHITECTURE.md Stage 07).

    Works directly from Stage 03's alignment (each retained sequence's own
    aligned/gapped string) rather than needing Stage 01/04's artifacts: a
    candidate's binding_interval is already in alignment-column space, so the
    per-sequence content at that window is a direct (possibly wrapped) slice.

    Degenerate primers: thermodynamics for a given (candidate, sequence) pair
    are computed on whichever of the candidate's concrete_variants has the
    fewest mismatches against that sequence's actual content -- the single
    variant that would actually be relevant if this sequence were the
    template. This is an explicit, documented assumption, not a claim that
    degenerate-primer thermodynamics equal any one concrete sequence's in
    general (ARCHITECTURE.md Stage 07: "must not be falsely represented as
    equivalent to ordinary single-sequence primer thermodynamics").

    Runs on whatever's registered under the `candidates` artifact name -- as of
    the `candidate_selection` stage (IMPLEMENTATION_PLAN.md, added after
    Milestone 18 real-data validation), that's the intrinsic-score-filtered
    top-N-per-strand pool, not Stage 06's full candidate set, so this stage's
    O(candidates x sequences) per-isolate specificity work only ever runs on a
    small, already-promising pool -- this stage's own logic is unaware of that
    and unchanged either way.

    Per-position mismatch detail (not just a count) is captured per evaluation
    so Stage 10 can build a suggested degenerate primer version for isolates
    that don't perfectly match, without needing to redo the mismatch
    comparison itself.
    """

    name = "07_candidate_evaluation"
    version = "2"
    relevant_config_keys = ()

    def run(self, context: StageContext, inputs: dict[str, Artifact]) -> StageResult:
        candidates_artifact = inputs.get("candidates")
        alignment_artifact = inputs.get("alignment_fasta")
        missing = [
            name
            for name, artifact in (("candidates", candidates_artifact), ("alignment_fasta", alignment_artifact))
            if artifact is None
        ]
        if missing:
            return StageResult(
                status=StageStatus.FAILED,
                error=f"missing required input artifact(s): {', '.join(missing)}",
            )

        candidates_report = json.loads(candidates_artifact.path.read_text())
        candidates = candidates_report["candidates"]
        alignment_length_hint = None

        aligned_records = {r.raw_id: r.sequence for r in parse_fasta(alignment_artifact.path)}
        if not aligned_records:
            return StageResult(status=StageStatus.FAILED, error="alignment contains no sequences")
        alignment_length_hint = len(next(iter(aligned_records.values())))

        alignment_maps = {
            seq_id: AlignmentCoordinateMap(sequence_id=seq_id, aligned_sequence=seq)
            for seq_id, seq in aligned_records.items()
        }

        candidate_evaluations: list[dict[str, Any]] = []
        for candidate in candidates:
            interval = _dict_to_interval(candidate["binding_interval"])
            records: list[PrimerEvaluation] = []
            for seq_id, aligned_seq in aligned_records.items():
                records.append(
                    _evaluate_one(candidate, seq_id, aligned_seq, interval, alignment_maps[seq_id])
                )
            candidate_evaluations.append(
                {
                    "candidate_id": candidate["id"],
                    "strand": candidate["strand"],
                    "sequence": candidate["sequence"],
                    "degeneracy": candidate["degeneracy"],
                    "evaluations": [_evaluation_to_dict(r) for r in records],
                    "aggregate": _aggregate(records, candidate),
                }
            )

        stage_dir = context.stage_dir(self.name)
        report = {
            "sequence_count": len(aligned_records),
            "candidate_count": len(candidate_evaluations),
            "alignment_length": alignment_length_hint,
            "candidates": candidate_evaluations,
        }
        report_path = stage_dir / "candidate_evaluations.json"
        report_path.write_text(json.dumps(report, indent=2))

        warnings: list[str] = []
        if not candidate_evaluations:
            warnings.append("no candidates to evaluate (Stage 06 produced none)")

        return StageResult(
            status=StageStatus.COMPLETED,
            outputs={"candidate_evaluations": report_path},
            warnings=warnings,
        )


def _dict_to_interval(data: dict[str, Any]) -> LinearInterval | CircularInterval:
    if data["type"] == "circular":
        return CircularInterval(start=data["start"], end=data["end"], sequence_length=data["sequence_length"])
    return LinearInterval(data["start"], data["end"])


def _window_bases(aligned_seq: str, interval: LinearInterval | CircularInterval) -> str:
    if isinstance(interval, CircularInterval):
        return aligned_seq[interval.start :] + aligned_seq[: interval.end]
    return aligned_seq[interval.start : interval.end]


def _evaluate_one(
    candidate: dict[str, Any],
    sequence_id: str,
    aligned_seq: str,
    interval: LinearInterval | CircularInterval,
    alignment_map: AlignmentCoordinateMap,
) -> PrimerEvaluation:
    window = _window_bases(aligned_seq, interval)
    gap_count = window.count("-")
    coverage = (len(window) - gap_count) / len(window) if window else 0.0

    if gap_count > 0:
        return PrimerEvaluation(
            candidate_id=candidate["id"], sequence_id=sequence_id, binds=False, coverage=coverage
        )

    strand = candidate["strand"]
    template = window if strand == "forward" else reverse_complement(window)

    variants = candidate["concrete_variants"] or [candidate["sequence"]]
    best_variant, mismatches = _best_match(variants, template)

    position = alignment_map.to_rotated(
        Coordinate(CoordinateSpace.ALIGNMENT, sequence_id, interval.start)
    ).position

    three_prime_zone = range(max(0, len(template) - _THREE_PRIME_WINDOW), len(template))
    three_prime_mismatch = any(pos in three_prime_zone for pos, _, _ in mismatches)

    return PrimerEvaluation(
        candidate_id=candidate["id"],
        sequence_id=sequence_id,
        binds=True,
        coverage=coverage,
        position=position,
        mismatch_count=len(mismatches),
        three_prime_mismatch=three_prime_mismatch,
        tm=calculate_tm(best_variant),
        gc=calculate_gc_percent(best_variant),
        hairpin=has_hairpin_risk(best_variant),
        homodimer=has_homodimer_risk(best_variant),
        mismatches=tuple(mismatches),
    )


# How many nucleotides from the 3' end count as "the 3' end" for mismatch
# scoring -- a mismatch here disproportionately blocks polymerase extension,
# not just reduces binding affinity like an internal mismatch would.
_THREE_PRIME_WINDOW = 3


def _best_match(variants: list[str], template: str) -> tuple[str, list[tuple[int, str, str]]]:
    best_variant = variants[0]
    best_mismatches = _mismatch_details(best_variant, template)
    for variant in variants[1:]:
        mismatches = _mismatch_details(variant, template)
        if len(mismatches) < len(best_mismatches):
            best_variant, best_mismatches = variant, mismatches
    return best_variant, best_mismatches


def _mismatch_details(variant: str, template: str) -> list[tuple[int, str, str]]:
    return [(i, a, b) for i, (a, b) in enumerate(zip(variant, template)) if a != b]


def _aggregate(records: list[PrimerEvaluation], candidate: dict[str, Any]) -> dict[str, Any]:
    total = len(records)
    binding = [r for r in records if r.binds]
    coverage_fraction = len(binding) / total if total else 0.0

    if binding:
        mean_mismatch = sum(r.mismatch_count for r in binding) / len(binding)
        max_mismatch = max(r.mismatch_count for r in binding)
        three_prime_mismatch_count = sum(1 for r in binding if r.three_prime_mismatch)
        mean_tm = sum(r.tm for r in binding) / len(binding)
        min_tm = min(r.tm for r in binding)
        max_tm = max(r.tm for r in binding)
        mean_gc = sum(r.gc for r in binding) / len(binding)
        mean_mismatch_fraction = mean_mismatch / candidate["length"] if candidate["length"] else 0.0
    else:
        mean_mismatch = max_mismatch = three_prime_mismatch_count = 0
        mean_tm = min_tm = max_tm = mean_gc = None
        mean_mismatch_fraction = 1.0

    # Preliminary, local summary -- the full multi-component transparent
    # ranking (coverage/conservation/thermo/specificity/etc, configurable
    # weights) is Milestone 15's job, operating on pairs, not candidates.
    aggregate_score = coverage_fraction * (1 - mean_mismatch_fraction)

    return {
        "sequences_evaluated": total,
        "sequences_bound": len(binding),
        "coverage_fraction": coverage_fraction,
        "mean_mismatch_count": mean_mismatch,
        "max_mismatch_count": max_mismatch,
        "three_prime_mismatch_count": three_prime_mismatch_count,
        "mean_tm": mean_tm,
        "min_tm": min_tm,
        "max_tm": max_tm,
        "mean_gc": mean_gc,
        "aggregate_score": aggregate_score,
    }


def _evaluation_to_dict(record: PrimerEvaluation) -> dict[str, Any]:
    return {
        "sequence_id": record.sequence_id,
        "binds": record.binds,
        "coverage": record.coverage,
        "position": record.position,
        "mismatch_count": record.mismatch_count,
        "three_prime_mismatch": record.three_prime_mismatch,
        "tm": record.tm,
        "gc": record.gc,
        "hairpin": record.hairpin,
        "homodimer": record.homodimer,
        "mismatches": [
            {"position": pos, "primer_base": primer_base, "sequence_base": sequence_base}
            for pos, primer_base, sequence_base in record.mismatches
        ],
    }
