#!/usr/bin/env python3
"""Summarize (and optionally diff) a cress-primer run directory.

Not part of the installed `cress_primer` package -- a standalone dev tool for
Milestone 18 (real-data validation / golden runs). See tests/golden/README.md.

Usage:
    python scripts/summarize_run.py <rundir> [--save summary.json] [--diff previous_summary.json]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any


def _read_stage_json(rundir: Path, stages: dict, stage_name: str, artifact_name: str) -> Any:
    record = stages.get(stage_name)
    if not record or artifact_name not in record.get("output_paths", {}):
        return None
    path = rundir / record["output_paths"][artifact_name]
    if not path.exists():
        return None
    return json.loads(path.read_text())


def summarize(rundir: Path) -> dict[str, Any]:
    manifest = json.loads((rundir / "manifest.json").read_text())
    stages = manifest["stages"]

    summary: dict[str, Any] = {"stage_statuses": {name: rec["status"] for name, rec in stages.items()}}

    validation = _read_stage_json(rundir, stages, "00_validate", "validation_report")
    if validation:
        summary["input_sequence_count"] = validation["total_input_records"]
        summary["validation_retained_count"] = validation["retained_count"]

    rotation = _read_stage_json(rundir, stages, "01_anchor_and_rotation", "rotation_report")
    if rotation:
        summary["rotation_retained_count"] = rotation["retained_count"]
        summary["rotation_excluded_count"] = rotation["excluded_count"]

    exclusions = _read_stage_json(rundir, stages, "01_anchor_and_rotation", "exclusions")
    if exclusions is not None:
        by_reason: dict[str, int] = {}
        for e in exclusions:
            by_reason[e["reason"]] = by_reason.get(e["reason"], 0) + 1
        summary["exclusion_reasons"] = by_reason

    qc = _read_stage_json(rundir, stages, "02_rotation_qc", "variant_report")
    if qc:
        summary["rotation_qc_status"] = qc["status"]
        summary["rotation_qc_unique_variants"] = qc["unique_variants"]

    regions = _read_stage_json(rundir, stages, "05_conservation", "conserved_regions")
    if regions:
        summary["conserved_region_count"] = regions["region_count"]

    candidates = _read_stage_json(rundir, stages, "06_candidate_generation", "candidates")
    if candidates:
        summary["candidate_count"] = candidates["candidate_count"]

    pairs = _read_stage_json(rundir, stages, "08_pairing", "pairs")
    if pairs:
        summary["pair_count"] = pairs["pair_count"]

    predictions = _read_stage_json(rundir, stages, "09_product_prediction", "product_predictions_summary")
    if predictions:
        summary["pairs_with_full_coverage"] = predictions["pairs_with_full_coverage"]
        summary["pairs_with_partial_coverage"] = predictions["pairs_with_partial_coverage"]

    rankings = _read_stage_json(rundir, stages, "ranking", "rankings")
    if rankings and rankings["rankings"]:
        summary["top_pair_score"] = rankings["rankings"][0]["final_score"]

    return summary


def diff_summaries(old: dict[str, Any], new: dict[str, Any]) -> list[str]:
    changes = []
    for key in sorted(set(old) | set(new)):
        if key == "stage_statuses":
            continue
        old_val, new_val = old.get(key), new.get(key)
        if old_val != new_val:
            changes.append(f"{key}: {old_val!r} -> {new_val!r}")
    return changes


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rundir", type=Path)
    parser.add_argument("--save", type=Path, help="Write the summary as JSON to this path")
    parser.add_argument("--diff", type=Path, help="Compare against a previously saved summary JSON")
    args = parser.parse_args(argv)

    summary = summarize(args.rundir)
    print(json.dumps(summary, indent=2))

    if args.save:
        args.save.write_text(json.dumps(summary, indent=2))

    if args.diff:
        previous = json.loads(args.diff.read_text())
        changes = diff_summaries(previous, summary)
        if changes:
            print("\nDifferences from previous summary:", file=sys.stderr)
            for change in changes:
                print(f"  {change}", file=sys.stderr)
            return 1
        print("\nNo differences from previous summary.", file=sys.stderr)

    return 0


if __name__ == "__main__":
    sys.exit(main())
