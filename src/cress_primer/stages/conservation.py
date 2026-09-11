from __future__ import annotations

import json
from collections import Counter
from dataclasses import dataclass
from typing import Any

from cress_primer.artifacts import Artifact
from cress_primer.io.fasta import parse_fasta
from cress_primer.iupac import iupac_code_for_bases
from cress_primer.manifest import StageStatus
from cress_primer.models.alignment import Alignment
from cress_primer.models.conservation import ConservedRegion
from cress_primer.pipeline import Stage, StageContext, StageResult

GAP_CHAR = "-"


@dataclass(frozen=True)
class _ColumnStats:
    conservation: float
    gap_fraction: float
    coverage: float
    majority_base: str
    bases_present: frozenset[str]


class ConservationStage(Stage):
    """Identifies candidate conserved regions from the multiple-sequence
    alignment. Does not generate primers.
    """

    name = "05_conservation"
    version = "1"
    relevant_config_keys = ("conservation",)

    def run(self, context: StageContext, inputs: dict[str, Artifact]) -> StageResult:
        alignment_artifact = inputs.get("alignment_fasta")
        if alignment_artifact is None:
            return StageResult(
                status=StageStatus.FAILED,
                error="missing required input artifact 'alignment_fasta' (from 03_alignment)",
            )

        records = parse_fasta(alignment_artifact.path)
        if not records:
            return StageResult(status=StageStatus.FAILED, error="alignment contains no sequences")

        try:
            alignment = Alignment(aligned_sequences={r.raw_id: r.sequence for r in records})
        except ValueError as exc:
            return StageResult(status=StageStatus.FAILED, error=f"invalid alignment: {exc}")

        config = context.config.conservation
        column_stats = [_column_stats(alignment, col) for col in range(alignment.length)]
        regions = _find_conserved_regions(column_stats, config.similarity_threshold, config.min_region_length)

        stage_dir = context.stage_dir(self.name)
        report = {
            "similarity_threshold": config.similarity_threshold,
            "min_region_length": config.min_region_length,
            "alignment_length": alignment.length,
            "sequence_count": len(alignment.sequence_ids),
            "region_count": len(regions),
            "regions": [_region_to_dict(r) for r in regions],
            # Full-alignment-width majority-base consensus (one char per column,
            # "N" where every sequence has a gap). Candidate generation needs
            # this beyond individual regions' own consensus substrings to
            # build candidate sequences that span two regions across the
            # circular origin.
            "full_consensus": "".join(s.majority_base for s in column_stats),
            # Same, but IUPAC-ambiguous where a column has genuine variation --
            # used for degenerate candidate generation.
            "full_iupac_consensus": "".join(iupac_code_for_bases(s.bases_present) for s in column_stats),
        }
        report_path = stage_dir / "conserved_regions.json"
        report_path.write_text(json.dumps(report, indent=2))

        warnings: list[str] = []
        if not regions:
            warnings.append(
                f"no conserved regions found at similarity_threshold={config.similarity_threshold} "
                f"and min_region_length={config.min_region_length}; consider lowering the threshold "
                "or shortening the minimum region length"
            )

        return StageResult(
            status=StageStatus.COMPLETED,
            outputs={"conserved_regions": report_path},
            warnings=warnings,
            summary=f"found {len(regions)} conserved region(s)",
        )


def _column_stats(alignment: Alignment, col: int) -> _ColumnStats:
    total = len(alignment.aligned_sequences)
    bases = [seq[col] for seq in alignment.aligned_sequences.values()]
    non_gap = [b for b in bases if b != GAP_CHAR]
    gap_fraction = (total - len(non_gap)) / total
    coverage = 1.0 - gap_fraction

    if non_gap:
        counts = Counter(non_gap)
        # ties broken alphabetically by base letter -- arbitrary but deterministic
        majority_base, majority_count = max(counts.items(), key=lambda kv: (kv[1], kv[0]))
        conservation = majority_count / total
        bases_present = frozenset(counts)
    else:
        majority_base = "N"
        conservation = 0.0
        bases_present = frozenset()

    return _ColumnStats(
        conservation=conservation,
        gap_fraction=gap_fraction,
        coverage=coverage,
        majority_base=majority_base,
        bases_present=bases_present,
    )


def _find_conserved_regions(
    column_stats: list[_ColumnStats], threshold: float, min_length: int
) -> list[ConservedRegion]:
    regions: list[ConservedRegion] = []
    start: int | None = None

    def close_region(end: int) -> None:
        nonlocal start
        if start is not None and end - start >= min_length:
            regions.append(_build_region(f"region_{len(regions) + 1}", column_stats, start, end))
        start = None

    for col, stats in enumerate(column_stats):
        if stats.conservation >= threshold:
            if start is None:
                start = col
        else:
            close_region(col)
    close_region(len(column_stats))

    return regions


def _build_region(
    region_id: str, column_stats: list[_ColumnStats], start: int, end: int
) -> ConservedRegion:
    segment = column_stats[start:end]
    length = end - start
    similarity = sum(s.conservation for s in segment) / length
    coverage = sum(s.coverage for s in segment) / length
    gap_fraction = sum(s.gap_fraction for s in segment) / length
    consensus = "".join(s.majority_base for s in segment)
    iupac_consensus = "".join(iupac_code_for_bases(s.bases_present) for s in segment)
    variable_positions = tuple(start + i for i, s in enumerate(segment) if s.conservation < 1.0)

    return ConservedRegion(
        id=region_id,
        alignment_start=start,
        alignment_end=end,
        length=length,
        similarity=min(1.0, similarity),
        coverage=min(1.0, coverage),
        gap_fraction=min(1.0, gap_fraction),
        consensus=consensus,
        iupac_consensus=iupac_consensus,
        variable_positions=variable_positions,
        # Simple heuristic combining conservation and coverage; not a formal
        # biological metric -- revisit once real usage shows what actually
        # predicts a usable binding site.
        suitability_score=min(1.0, similarity) * min(1.0, coverage),
    )


def _region_to_dict(region: ConservedRegion) -> dict[str, Any]:
    return {
        "id": region.id,
        "alignment_start": region.alignment_start,
        "alignment_end": region.alignment_end,
        "length": region.length,
        "similarity": region.similarity,
        "coverage": region.coverage,
        "gap_fraction": region.gap_fraction,
        "consensus": region.consensus,
        "iupac_consensus": region.iupac_consensus,
        "variable_positions": list(region.variable_positions),
        "suitability_score": region.suitability_score,
    }
