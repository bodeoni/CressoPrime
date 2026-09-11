from __future__ import annotations

import json
from typing import Any

from cress_primer.alignment.mafft import MafftNotFoundError, mafft_version, run_mafft
from cress_primer.artifacts import Artifact
from cress_primer.config import AnalysisConfig
from cress_primer.io.fasta import parse_fasta_text, write_fasta
from cress_primer.manifest import StageStatus
from cress_primer.models.alignment import Alignment
from cress_primer.pipeline import Stage, StageContext, StageResult


class AlignmentStage(Stage):
    name = "03_alignment"
    version = "1"
    relevant_config_keys = ()  # no alignment-specific config exists yet

    def relevant_parameters(self, config: AnalysisConfig) -> dict[str, Any]:
        params = super().relevant_parameters(config)
        try:
            params["mafft_version"] = mafft_version()
        except Exception:
            # Best-effort: if mafft isn't available, still let the cache key
            # be well-defined so the real error surfaces from run() instead.
            params["mafft_version"] = "unavailable"
        return params

    def run(self, context: StageContext, inputs: dict[str, Artifact]) -> StageResult:
        rotated_artifact = inputs.get("rotated_fasta")
        if rotated_artifact is None:
            return StageResult(
                status=StageStatus.FAILED,
                error="missing required input artifact 'rotated_fasta' (from 01_anchor_and_rotation)",
            )

        try:
            result = run_mafft(rotated_artifact.path)
        except MafftNotFoundError as exc:
            return StageResult(status=StageStatus.FAILED, error=str(exc))

        if result.exit_code != 0:
            return StageResult(
                status=StageStatus.FAILED,
                error=f"mafft exited with code {result.exit_code}: {result.stderr.strip()[:500]}",
            )

        # MAFFT lowercases its output regardless of input case; re-normalize to
        # uppercase (matching the convention set at validation) without
        # touching headers, by round-tripping through our own parser.
        aligned_records = parse_fasta_text(result.alignment_fasta)
        if not aligned_records:
            return StageResult(status=StageStatus.FAILED, error="mafft produced no aligned records")

        normalized = [(r.raw_id, r.description, r.sequence.upper()) for r in aligned_records]

        try:
            Alignment(aligned_sequences={rid: seq for rid, _desc, seq in normalized})
        except ValueError as exc:
            return StageResult(
                status=StageStatus.FAILED,
                error=f"mafft output is not a valid alignment: {exc}",
            )

        stage_dir = context.stage_dir(self.name)
        alignment_path = stage_dir / "alignment.fasta"
        write_fasta(normalized, alignment_path)

        metadata = {
            "command": list(result.command),
            "tool": "mafft",
            "tool_version": result.version,
            "exit_code": result.exit_code,
            "sequence_count": len(normalized),
            "alignment_length": len(normalized[0][2]),
            "stderr": result.stderr,
        }
        metadata_path = stage_dir / "alignment_metadata.json"
        metadata_path.write_text(json.dumps(metadata, indent=2))

        return StageResult(
            status=StageStatus.COMPLETED,
            outputs={"alignment_fasta": alignment_path, "alignment_metadata": metadata_path},
            summary=f"aligned {len(normalized)} sequence(s), {len(normalized[0][2])} columns",
        )
