from __future__ import annotations

import json
from typing import Any

from cress_primer.artifacts import Artifact
from cress_primer.config import AnalysisConfig, RotationMode
from cress_primer.io.fasta import FastaRecord, parse_fasta, write_fasta
from cress_primer.manifest import StageStatus
from cress_primer.models.anchors import Anchor, AnchorStatus, RotationDecision
from cress_primer.models.exclusions import ExclusionRecord
from cress_primer.models.sequence import Representation, SequenceCollection, SequenceRecord, Topology
from cress_primer.pipeline import Stage, StageContext, StageResult
from cress_primer.rotation.base import AnchorStrategy, RotationOutcome
from cress_primer.rotation.nonanucleotide import NonanucleotideAnchorStrategy
from cress_primer.rotation.repeat_trim import RepeatTrimStrategy

# Strategies implemented so far.
_IMPLEMENTED_MODES = {RotationMode.ANCHOR, RotationMode.REPEAT_TRIM}


class AnchorRotationStage(Stage):
    name = "01_anchor_and_rotation"
    version = "1"
    relevant_config_keys = ("topology", "rotated_input", "rotation")

    def run(self, context: StageContext, inputs: dict[str, Artifact]) -> StageResult:
        normalized_artifact = inputs.get("normalized_fasta")
        if normalized_artifact is None:
            return StageResult(
                status=StageStatus.FAILED,
                error="missing required input artifact 'normalized_fasta' (from 00_validate)",
            )

        raw_records = parse_fasta(normalized_artifact.path)
        config = context.config

        retained: list[SequenceRecord] = []
        exclusions: list[ExclusionRecord] = []
        decisions: list[RotationDecision] = []

        if config.topology == Topology.LINEAR:
            for raw in raw_records:
                retained.append(_build_record(raw, config.topology))
                anchor = Anchor(
                    sequence_id=raw.raw_id,
                    motif=config.rotation.anchor.nonanucleotide,
                    status=AnchorStatus.NOT_APPLICABLE,
                )
                decisions.append(
                    RotationDecision(
                        sequence_id=raw.raw_id,
                        mode="not_applicable",
                        retained=True,
                        evidence={"anchor": _anchor_to_dict(anchor)},
                    )
                )
        elif config.rotated_input:
            strategy = NonanucleotideAnchorStrategy(
                nonanucleotide=config.rotation.anchor.nonanucleotide,
                search_length=config.rotation.anchor.search_length,
                expected_position=config.rotation.anchor.expected_position,
            )
            for raw in raw_records:
                anchor = strategy.locate(raw.raw_id, raw.sequence)
                retained.append(_build_record(raw, config.topology))
                decisions.append(
                    RotationDecision(
                        sequence_id=raw.raw_id,
                        mode="rotated_passthrough",
                        retained=True,
                        evidence={"anchor": _anchor_to_dict(anchor)},
                    )
                )
        elif config.rotation.mode not in _IMPLEMENTED_MODES:
            return StageResult(
                status=StageStatus.FAILED,
                error=(
                    f"rotation.mode={config.rotation.mode.value!r} is not yet implemented; "
                    "only 'anchor' mode is available so far"
                ),
            )
        else:
            strategy = _build_strategy(config)
            for raw in raw_records:
                outcome = strategy.resolve(raw.raw_id, raw.sequence)
                if outcome.retained:
                    record = SequenceRecord(
                        id=raw.raw_id,
                        description=raw.description,
                        sequence=outcome.rotated_sequence,
                        topology=config.topology,
                        representation=Representation.GENOME,
                    )
                    retained.append(record)
                    decisions.append(
                        RotationDecision(
                            sequence_id=raw.raw_id,
                            mode=config.rotation.mode.value,
                            retained=True,
                            offset=outcome.offset,
                            expected_position=getattr(strategy, "expected_position", None),
                            evidence=_outcome_evidence(outcome),
                        )
                    )
                else:
                    exclusions.append(
                        ExclusionRecord(
                            sequence_id=raw.raw_id,
                            stage=self.name,
                            reason=outcome.exclusion_reason,
                            detail=outcome.exclusion_detail,
                        )
                    )
                    decisions.append(
                        RotationDecision(
                            sequence_id=raw.raw_id,
                            mode=config.rotation.mode.value,
                            retained=False,
                            evidence=_outcome_evidence(outcome),
                        )
                    )

        if not retained:
            return StageResult(
                status=StageStatus.FAILED,
                error=(
                    "every sequence was excluded in Stage 01 anchor/rotation "
                    f"({len(exclusions)} exclusion(s)); nothing to proceed with"
                ),
            )

        collection = SequenceCollection(tuple(retained))

        stage_dir = context.stage_dir(self.name)
        rotated_path = stage_dir / "rotated.fasta"
        write_fasta([(r.id, r.description, r.sequence) for r in collection], rotated_path)

        exclusions_path = stage_dir / "exclusions.json"
        exclusions_path.write_text(
            json.dumps([_exclusion_to_dict(e) for e in exclusions], indent=2)
        )

        report_path = stage_dir / "rotation_report.json"
        report_path.write_text(
            json.dumps(
                {
                    "total_input_sequences": len(raw_records),
                    "retained_count": len(retained),
                    "excluded_count": len(exclusions),
                    "topology": config.topology.value,
                    "rotated_input": config.rotated_input,
                    "rotation_mode": config.rotation.mode.value,
                    "nonanucleotide": config.rotation.anchor.nonanucleotide,
                    "repeat_length": config.rotation.repeat_trim.repeat_length,
                    "min_overlap_identity": config.rotation.repeat_trim.min_overlap_identity,
                    "decisions": [_decision_to_dict(d) for d in decisions],
                },
                indent=2,
            )
        )

        # The high-exclusion-fraction warning belongs to rotation QC, not
        # here -- it needs a user-configurable threshold, and rotation QC
        # already re-surfaces this exclusions summary alongside its own checks.
        warnings = [f"{e.sequence_id}: excluded ({e.reason})" for e in exclusions]

        return StageResult(
            status=StageStatus.COMPLETED,
            outputs={
                "rotated_fasta": rotated_path,
                "exclusions": exclusions_path,
                "rotation_report": report_path,
            },
            warnings=warnings,
            summary=f"retained {len(retained)}, excluded {len(exclusions)} sequence(s)",
        )


def _build_strategy(config: AnalysisConfig) -> AnchorStrategy:
    if config.rotation.mode == RotationMode.ANCHOR:
        return NonanucleotideAnchorStrategy(
            nonanucleotide=config.rotation.anchor.nonanucleotide,
            search_length=config.rotation.anchor.search_length,
            expected_position=config.rotation.anchor.expected_position,
        )
    if config.rotation.mode == RotationMode.REPEAT_TRIM:
        return RepeatTrimStrategy(
            repeat_length=config.rotation.repeat_trim.repeat_length,
            min_overlap_identity=config.rotation.repeat_trim.min_overlap_identity,
        )
    raise AssertionError(  # pragma: no cover - guarded by _IMPLEMENTED_MODES above
        f"no strategy wired up for rotation.mode={config.rotation.mode.value!r}"
    )


def _outcome_evidence(outcome: RotationOutcome) -> dict[str, Any]:
    if outcome.anchor is not None:
        return {"anchor": _anchor_to_dict(outcome.anchor), **outcome.evidence}
    return dict(outcome.evidence)


def _build_record(raw: FastaRecord, topology: Topology) -> SequenceRecord:
    return SequenceRecord(
        id=raw.raw_id,
        description=raw.description,
        sequence=raw.sequence,
        topology=topology,
        representation=Representation.GENOME,
    )


def _anchor_to_dict(anchor: Anchor) -> dict[str, Any]:
    return {
        "sequence_id": anchor.sequence_id,
        "motif": anchor.motif,
        "status": anchor.status.value,
        "position": anchor.position,
        "strand": anchor.strand,
        "candidate_positions": list(anchor.candidate_positions),
    }


def _decision_to_dict(decision: RotationDecision) -> dict[str, Any]:
    return {
        "sequence_id": decision.sequence_id,
        "mode": decision.mode,
        "retained": decision.retained,
        "offset": decision.offset,
        "expected_position": decision.expected_position,
        "evidence": decision.evidence,
    }


def _exclusion_to_dict(record: ExclusionRecord) -> dict[str, Any]:
    return {
        "sequence_id": record.sequence_id,
        "stage": record.stage,
        "reason": record.reason,
        "detail": record.detail,
    }
