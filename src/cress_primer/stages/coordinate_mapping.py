from __future__ import annotations

import json
from typing import Any

from cress_primer.artifacts import Artifact
from cress_primer.io.fasta import parse_fasta
from cress_primer.manifest import StageStatus
from cress_primer.models.coordinates import (
    AlignmentCoordinateMap,
    Coordinate,
    CoordinateSpace,
    RotationCoordinateMap,
)
from cress_primer.pipeline import Stage, StageContext, StageResult

_REQUIRED_INPUTS = ("validation_report", "rotation_report", "rotated_fasta", "alignment_fasta")


class CoordinateMappingStage(Stage):
    """Consolidates original sequence lengths, rotation offsets, and the
    alignment into one coordinate-mapping record per retained sequence, and
    validates that every later biological coordinate is actually recoverable
    back to the original FASTA.

    This is the pipeline's coordinate-consistency checkpoint: it fails loudly
    on any cross-stage mismatch (e.g. an alignment whose ungapped length
    doesn't match the rotated length) rather than letting it silently corrupt
    everything downstream. This is an internal-consistency failure, not a
    biological judgment call, so it's a hard failure — not an exclusion.
    """

    name = "04_coordinate_mapping"
    version = "1"
    relevant_config_keys = ()

    def run(self, context: StageContext, inputs: dict[str, Artifact]) -> StageResult:
        missing = [name for name in _REQUIRED_INPUTS if name not in inputs]
        if missing:
            return StageResult(
                status=StageStatus.FAILED,
                error=f"missing required input artifact(s): {', '.join(missing)}",
            )

        validation_report = json.loads(inputs["validation_report"].path.read_text())
        rotation_report = json.loads(inputs["rotation_report"].path.read_text())
        rotated_records = {r.raw_id: r.sequence for r in parse_fasta(inputs["rotated_fasta"].path)}
        aligned_records = {r.raw_id: r.sequence for r in parse_fasta(inputs["alignment_fasta"].path)}

        original_lengths = {row["sequence_id"]: row["length"] for row in validation_report["sequences"]}
        offsets = {
            d["sequence_id"]: d.get("offset") or 0
            for d in rotation_report.get("decisions", [])
            if d.get("retained")
        }

        sequences: dict[str, dict[str, Any]] = {}
        errors: list[str] = []

        for sequence_id, rotated_sequence in rotated_records.items():
            if sequence_id not in original_lengths:
                errors.append(f"{sequence_id}: no Stage 00 validation record found")
                continue
            if sequence_id not in aligned_records:
                errors.append(f"{sequence_id}: missing from Stage 03 alignment")
                continue

            original_length = original_lengths[sequence_id]
            rotated_length = len(rotated_sequence)
            offset = offsets.get(sequence_id, 0)

            try:
                rotation_map = RotationCoordinateMap(
                    sequence_id=sequence_id,
                    original_length=original_length,
                    rotated_length=rotated_length,
                    offset=offset,
                )
            except ValueError as exc:
                errors.append(f"{sequence_id}: invalid rotation coordinate map: {exc}")
                continue

            aligned_sequence = aligned_records[sequence_id]
            alignment_map = AlignmentCoordinateMap(sequence_id=sequence_id, aligned_sequence=aligned_sequence)
            if alignment_map.ungapped_length != rotated_length:
                errors.append(
                    f"{sequence_id}: alignment ungapped length {alignment_map.ungapped_length} "
                    f"does not match Stage 01 rotated length {rotated_length}"
                )
                continue

            # Round-trip a few sample positions as a runtime regression guard on
            # the rotation math (bounded by rotated_length so trim-mode's
            # legitimately-unmapped tail isn't mistaken for a bug).
            sample_positions = sorted({0, rotated_length // 2, rotated_length - 1})
            for pos in sample_positions:
                original_coord = Coordinate(CoordinateSpace.ORIGINAL_FASTA, sequence_id, pos)
                round_tripped = rotation_map.to_original(rotation_map.to_rotated(original_coord))
                if round_tripped != original_coord:
                    errors.append(
                        f"{sequence_id}: rotation coordinate map failed to round-trip position {pos}"
                    )
                    break
            else:
                sequences[sequence_id] = {
                    "original_length": original_length,
                    "rotated_length": rotated_length,
                    "offset": offset,
                }

        if errors:
            return StageResult(
                status=StageStatus.FAILED,
                error=f"coordinate mapping inconsistencies found: {'; '.join(errors)}",
            )

        stage_dir = context.stage_dir(self.name)
        report_path = stage_dir / "coordinate_maps.json"
        report_path.write_text(
            json.dumps({"sequence_count": len(sequences), "sequences": sequences}, indent=2)
        )

        return StageResult(
            status=StageStatus.COMPLETED,
            outputs={"coordinate_maps": report_path},
            summary=f"mapped coordinates for {len(sequences)} sequence(s)",
        )
