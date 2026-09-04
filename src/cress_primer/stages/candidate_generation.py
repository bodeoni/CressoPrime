from __future__ import annotations

import json
from typing import Any

from cress_primer.artifacts import Artifact
from cress_primer.iupac import (
    calculate_degeneracy,
    count_degenerate_positions,
    expand_degenerate_sequence,
    reverse_complement,
)
from cress_primer.manifest import StageStatus
from cress_primer.models.coordinates import CircularInterval, CoordinateSpace, LinearInterval
from cress_primer.models.primers import PrimerCandidate
from cress_primer.models.sequence import Topology
from cress_primer.pipeline import Stage, StageContext, StageResult


class CandidateGenerationStage(Stage):
    """Stage 06: generates forward/reverse primer candidates from Stage 05's
    conserved regions (ARCHITECTURE.md Stage 06). Candidates are proposed from
    the consensus only; evaluating them against each individual retained
    sequence is Stage 07's job, not this one.

    For circular topology, window scanning uses a doubled ("wrapped") view of
    the region membership and consensus so a candidate window can start near
    the end of the alignment and extend past it, landing back near the start —
    letting a primer be proposed even when the underlying conserved stretch
    was split into two separate ConservedRegion objects only because Stage 05
    scanned linearly across an arbitrary column 0. Windows are still rejected
    if the columns they'd wrap into aren't themselves part of a region (i.e.
    the split was real, not an artifact of the origin). Linear topology never
    wraps.

    When `primer.allow_degenerate` is set (IMPLEMENTATION_PLAN.md M11), every
    valid window additionally gets a degenerate candidate pair built from the
    IUPAC-ambiguity consensus, alongside (not instead of) the concrete one —
    only when that window is genuinely ambiguous (degeneracy > 1) and within
    both `primer.max_degeneracy` (combinatorial variant-count cap) AND
    `primer.max_degenerate_positions` (count of ambiguous IUPAC positions,
    added after Milestone 18 real-data validation -- a different metric: a
    single highly-ambiguous position and several mildly-ambiguous positions
    can have the same combinatorial degeneracy but very different numbers of
    actual ambiguous positions, and a primer with many ambiguous positions is
    hard to synthesize/interpret regardless of its combinatorial total).
    Concrete variants are only ever expanded for a window that already passed
    both bounds, so this never explodes a highly degenerate window into a huge
    string list.
    """

    name = "06_candidate_generation"
    version = "2"
    relevant_config_keys = (
        "topology",
        "primer.min_length",
        "primer.max_length",
        "primer.fixed_length",
        "primer.allow_degenerate",
        "primer.max_degeneracy",
        "primer.max_degenerate_positions",
    )

    def run(self, context: StageContext, inputs: dict[str, Artifact]) -> StageResult:
        conserved_regions_artifact = inputs.get("conserved_regions")
        if conserved_regions_artifact is None:
            return StageResult(
                status=StageStatus.FAILED,
                error="missing required input artifact 'conserved_regions' (from 05_conservation)",
            )

        report = json.loads(conserved_regions_artifact.path.read_text())
        alignment_length = report["alignment_length"]
        full_consensus = report["full_consensus"]
        full_iupac_consensus = report["full_iupac_consensus"]
        regions = report["regions"]

        config = context.config
        min_len, max_len = config.primer.effective_length_range
        topology = config.topology
        allow_degenerate = config.primer.allow_degenerate
        max_degeneracy = config.primer.max_degeneracy
        max_degenerate_positions = config.primer.max_degenerate_positions

        column_region_ids: list[str | None] = [None] * alignment_length
        for region in regions:
            for col in range(region["alignment_start"], region["alignment_end"]):
                column_region_ids[col] = region["id"]

        wrap_extra = (max_len - 1) if topology == Topology.CIRCULAR else 0
        extended_region_ids = column_region_ids + column_region_ids[:wrap_extra]
        extended_consensus = full_consensus + full_consensus[:wrap_extra]
        extended_iupac_consensus = full_iupac_consensus + full_iupac_consensus[:wrap_extra]

        candidates: list[PrimerCandidate] = []
        degenerate_rejected_max_degeneracy = 0
        degenerate_rejected_max_positions = 0

        for length in range(min_len, max_len + 1):
            for start in _scan_starts(topology, alignment_length, length):
                end = start + length
                window_region_ids = extended_region_ids[start:end]
                if any(rid is None for rid in window_region_ids):
                    continue

                source_region_ids = tuple(sorted(set(window_region_ids)))
                window_seq = extended_consensus[start:end]

                if end <= alignment_length:
                    interval: LinearInterval | CircularInterval = LinearInterval(start, end)
                else:
                    interval = CircularInterval(
                        start=start, end=end - alignment_length, sequence_length=alignment_length
                    )

                candidates.extend(
                    _build_pair(
                        f"fwd_{length}nt_{start}",
                        f"rev_{length}nt_{start}",
                        window_seq,
                        interval,
                        source_region_ids,
                    )
                )

                if allow_degenerate:
                    iupac_window_seq = extended_iupac_consensus[start:end]
                    degeneracy = calculate_degeneracy(iupac_window_seq)
                    if degeneracy > 1:
                        degenerate_position_count = count_degenerate_positions(iupac_window_seq)
                        if degeneracy > max_degeneracy:
                            degenerate_rejected_max_degeneracy += 1
                        elif degenerate_position_count > max_degenerate_positions:
                            degenerate_rejected_max_positions += 1
                        else:
                            variants = expand_degenerate_sequence(iupac_window_seq)
                            candidates.extend(
                                _build_pair(
                                    f"fwd_deg_{length}nt_{start}",
                                    f"rev_deg_{length}nt_{start}",
                                    iupac_window_seq,
                                    interval,
                                    source_region_ids,
                                    degeneracy=degeneracy,
                                    concrete_variants=variants,
                                )
                            )

        stage_dir = context.stage_dir(self.name)
        output_report = {
            "min_length": min_len,
            "max_length": max_len,
            "topology": topology.value,
            "allow_degenerate": allow_degenerate,
            "max_degeneracy": max_degeneracy,
            "max_degenerate_positions": max_degenerate_positions,
            "degenerate_windows_rejected_max_degeneracy": degenerate_rejected_max_degeneracy,
            "degenerate_windows_rejected_max_positions": degenerate_rejected_max_positions,
            "candidate_count": len(candidates),
            "candidates": [_candidate_to_dict(c) for c in candidates],
        }
        report_path = stage_dir / "candidates.json"
        report_path.write_text(json.dumps(output_report, indent=2))

        warnings: list[str] = []
        if not candidates:
            warnings.append(
                "no primer candidates generated -- no conserved region was long enough to fit "
                f"a window in [{min_len}, {max_len}] nt; consider lowering the similarity "
                "threshold, shortening min_region_length, or widening the primer length range"
            )
        if degenerate_rejected_max_degeneracy:
            warnings.append(
                f"{degenerate_rejected_max_degeneracy} degenerate window(s) exceeded max_degeneracy="
                f"{max_degeneracy} and were not generated as degenerate candidates "
                "(their concrete-consensus candidate was still generated)"
            )
        if degenerate_rejected_max_positions:
            warnings.append(
                f"{degenerate_rejected_max_positions} degenerate window(s) exceeded "
                f"max_degenerate_positions={max_degenerate_positions} and were not generated as "
                "degenerate candidates (their concrete-consensus candidate was still generated)"
            )

        return StageResult(
            status=StageStatus.COMPLETED, outputs={"candidates": report_path}, warnings=warnings
        )


def _scan_starts(topology: Topology, alignment_length: int, window_length: int) -> range:
    if topology == Topology.CIRCULAR:
        return range(alignment_length)
    return range(max(0, alignment_length - window_length + 1))


def _build_pair(
    forward_id: str,
    reverse_id: str,
    sequence: str,
    interval: LinearInterval | CircularInterval,
    source_region_ids: tuple[str, ...],
    degeneracy: int = 1,
    concrete_variants: tuple[str, ...] = (),
) -> tuple[PrimerCandidate, PrimerCandidate]:
    forward = PrimerCandidate(
        id=forward_id,
        sequence=sequence,
        strand="forward",
        binding_interval=interval,
        coordinate_space=CoordinateSpace.ALIGNMENT,
        degeneracy=degeneracy,
        source_region_ids=source_region_ids,
        concrete_variants=concrete_variants,
    )
    reverse_variants = tuple(reverse_complement(v) for v in concrete_variants)
    reverse = PrimerCandidate(
        id=reverse_id,
        sequence=reverse_complement(sequence),
        strand="reverse",
        binding_interval=interval,
        coordinate_space=CoordinateSpace.ALIGNMENT,
        degeneracy=degeneracy,
        source_region_ids=source_region_ids,
        concrete_variants=reverse_variants,
    )
    return (forward, reverse)


def _interval_to_dict(interval: LinearInterval | CircularInterval) -> dict[str, Any]:
    if isinstance(interval, CircularInterval):
        return {
            "type": "circular",
            "start": interval.start,
            "end": interval.end,
            "sequence_length": interval.sequence_length,
        }
    return {"type": "linear", "start": interval.start, "end": interval.end}


def _candidate_to_dict(candidate: PrimerCandidate) -> dict[str, Any]:
    return {
        "id": candidate.id,
        "sequence": candidate.sequence,
        "strand": candidate.strand,
        "length": candidate.length,
        "coordinate_space": candidate.coordinate_space.value,
        "binding_interval": _interval_to_dict(candidate.binding_interval),
        "degeneracy": candidate.degeneracy,
        "source_region_ids": list(candidate.source_region_ids),
        "concrete_variants": list(candidate.concrete_variants),
    }
