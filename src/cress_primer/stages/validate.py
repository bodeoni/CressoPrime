from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

from cress_primer.artifacts import Artifact, hash_file
from cress_primer.config import AnalysisConfig
from cress_primer.io.fasta import parse_fasta, write_fasta
from cress_primer.iupac import IUPAC_NUCLEOTIDE_CHARS
from cress_primer.manifest import StageStatus
from cress_primer.models.sequence import Representation, SequenceCollection, SequenceRecord
from cress_primer.pipeline import Stage, StageContext, StageResult

# Extended IUPAC nucleotide alphabet (DNA + U for RNA input) plus gap.
VALID_NUCLEOTIDE_CHARS = IUPAC_NUCLEOTIDE_CHARS | {"-"}

# Below this length there isn't room for a 9-mer anchor plus a usable amplicon;
# flagged as a warning, not rejected -- genome length requirements shouldn't
# be hard-coded as hard failures.
MIN_USEFUL_LENGTH = 50

_ID_SAFE_RE = re.compile(r"[^A-Za-z0-9._-]")


def _normalize_id(raw_id: str, used_ids: set[str]) -> tuple[str, bool]:
    candidate = _ID_SAFE_RE.sub("_", raw_id) or "seq"
    base = candidate
    suffix = 1
    disambiguated = False
    while candidate in used_ids:
        suffix += 1
        candidate = f"{base}_{suffix}"
        disambiguated = True
    used_ids.add(candidate)
    return candidate, disambiguated


def _gc_percent(sequence: str) -> float:
    if not sequence:
        return 0.0
    gc = sum(1 for base in sequence if base in "GC")
    return round(gc / len(sequence) * 100, 2)


def _invalid_characters(sequence: str) -> set[str]:
    return {base for base in sequence if base not in VALID_NUCLEOTIDE_CHARS}


class ValidateStage(Stage):
    name = "00_validate"
    version = "1"
    relevant_config_keys = ("topology",)

    def __init__(self, input_fasta_path: Path):
        self.input_fasta_path = Path(input_fasta_path)

    def relevant_parameters(self, config: AnalysisConfig) -> dict[str, Any]:
        params = super().relevant_parameters(config)
        params["input_fasta_hash"] = hash_file(self.input_fasta_path)
        params["input_fasta_name"] = self.input_fasta_path.name
        return params

    def run(self, context: StageContext, inputs: dict[str, Artifact]) -> StageResult:
        try:
            raw_records = parse_fasta(self.input_fasta_path)
        except ValueError as exc:
            return StageResult(status=StageStatus.FAILED, error=str(exc))

        if not raw_records:
            return StageResult(
                status=StageStatus.FAILED,
                error=f"no FASTA records found in {self.input_fasta_path}",
            )

        used_ids: set[str] = set()
        retained: list[SequenceRecord] = []
        per_sequence: list[dict[str, Any]] = []
        skipped: list[dict[str, Any]] = []
        stage_warnings: list[str] = []

        for raw in raw_records:
            if not raw.raw_id:
                skipped.append({"original_header": raw.description, "reason": "missing_id"})
                continue

            sequence = raw.sequence.upper()
            if not sequence:
                skipped.append({"original_id": raw.raw_id, "reason": "empty_sequence"})
                continue

            normalized_id, disambiguated = _normalize_id(raw.raw_id, used_ids)

            warnings: list[str] = []
            if disambiguated:
                warnings.append(f"duplicate_id_disambiguated (original: {raw.raw_id!r})")

            invalid_chars = _invalid_characters(sequence)
            if invalid_chars:
                warnings.append(
                    "invalid_nucleotide_characters: " + ",".join(sorted(invalid_chars))
                )

            if len(sequence) < MIN_USEFUL_LENGTH:
                warnings.append(f"unusually_short_sequence (length={len(sequence)})")

            record = SequenceRecord(
                id=normalized_id,
                description=raw.description,
                sequence=sequence,
                topology=context.config.topology,
                representation=Representation.GENOME,
                metadata={"original_id": raw.raw_id},
            )
            retained.append(record)
            per_sequence.append(
                {
                    "sequence_id": normalized_id,
                    "original_id": raw.raw_id,
                    "length": record.length,
                    "gc_percent": _gc_percent(sequence),
                    "topology": context.config.topology.value,
                    "representation": Representation.GENOME.value,
                    "warnings": warnings,
                }
            )
            stage_warnings.extend(f"{normalized_id}: {w}" for w in warnings)

        if not retained:
            return StageResult(
                status=StageStatus.FAILED,
                error="all FASTA records were skipped during validation; nothing to proceed with",
            )

        collection = SequenceCollection(tuple(retained))

        stage_dir = context.stage_dir(self.name)
        fasta_path = stage_dir / "normalized.fasta"
        write_fasta([(r.id, r.description, r.sequence) for r in collection], fasta_path)

        report = {
            "input_path": str(self.input_fasta_path),
            "total_input_records": len(raw_records),
            "retained_count": len(retained),
            "skipped_count": len(skipped),
            "skipped_records": skipped,
            "sequences": per_sequence,
        }
        report_path = stage_dir / "validation_report.json"
        report_path.write_text(json.dumps(report, indent=2))

        return StageResult(
            status=StageStatus.COMPLETED,
            outputs={"normalized_fasta": fasta_path, "validation_report": report_path},
            warnings=stage_warnings,
            summary=f"validated {len(retained)} of {len(raw_records)} input sequence(s)",
        )
