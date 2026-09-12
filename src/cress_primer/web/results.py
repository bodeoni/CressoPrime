from __future__ import annotations

import json
from pathlib import Path
from typing import Any

_REPORT_STAGE = "10_visualization_and_report"
_PAIRING_STAGE = "08_pairing"
_DESIGN_STAGE = "primer3_design"

# primer3-sourced per-candidate fields worth showing in the web UI's
# thermodynamics detail -- real nearest-neighbor numbers, not this
# codebase's own per-isolate heuristic (see candidate_evaluation.py).
_THERMO_FIELDS = (
    "primer3_tm",
    "primer3_gc_percent",
    "primer3_hairpin_th",
    "primer3_self_any_th",
    "primer3_end_stability",
)


_ANCHOR_ROTATION_STAGE = "01_anchor_and_rotation"


def build_exclusions_view(pipeline_dir: Path) -> list[dict[str, Any]]:
    """Reads Stage 01's exclusions.json directly, rather than waiting on
    Stage 10's report.json -- exclusions are decided (and the file written)
    long before the report exists, including during an awaiting_review
    pause, so a run stuck there can still show the user why sequences were
    dropped instead of only telling them to "see the exclusions report".
    """
    path = pipeline_dir / "stages" / _ANCHOR_ROTATION_STAGE / "exclusions.json"
    if not path.exists():
        return []
    return json.loads(path.read_text())


def build_pairs_view(pipeline_dir: Path) -> list[dict[str, Any]]:
    """Joins the CLI's own report.json (rank, sequences, positions,
    coverage, penalty, suggested variants -- already computed by
    reporting.py) with primer3's real per-candidate thermodynamic fields
    from primer3_design/candidates.json, via 08_pairing/pairs.json's
    forward_id/reverse_id. Nothing here recomputes ranking or coverage --
    it only enriches the existing, tested report output for a native
    (non-iframe) web view.
    """
    report_path = pipeline_dir / "stages" / _REPORT_STAGE / "report.json"
    pairs_path = pipeline_dir / "stages" / _PAIRING_STAGE / "pairs.json"
    candidates_path = pipeline_dir / "stages" / _DESIGN_STAGE / "candidates.json"
    if not report_path.exists():
        return []

    report = json.loads(report_path.read_text())
    pair_by_id = {}
    candidate_by_id = {}
    if pairs_path.exists():
        pair_by_id = {p["id"]: p for p in json.loads(pairs_path.read_text())["pairs"]}
    if candidates_path.exists():
        candidate_by_id = {c["id"]: c for c in json.loads(candidates_path.read_text())["candidates"]}

    rows: list[dict[str, Any]] = []
    for row in report["pairs"]:
        pair = pair_by_id.get(row["pair_id"], {})
        forward = candidate_by_id.get(pair.get("forward_id"), {})
        reverse = candidate_by_id.get(pair.get("reverse_id"), {})
        enriched = dict(row)
        for field in _THERMO_FIELDS:
            enriched[f"forward_{field}"] = forward.get(field)
            enriched[f"reverse_{field}"] = reverse.get(field)
        rows.append(enriched)
    return rows
