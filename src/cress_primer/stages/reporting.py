from __future__ import annotations

import json
import shutil
import subprocess
from html import escape
from pathlib import Path
from typing import Any

from cress_primer.artifacts import Artifact
from cress_primer.io.fasta import parse_fasta, write_fasta
from cress_primer.io.tables import write_csv
from cress_primer.iupac import iupac_code_for_bases
from cress_primer.manifest import StageStatus
from cress_primer.models.sequence import Topology
from cress_primer.pipeline import Stage, StageContext, StageResult
from cress_primer.visualization.circular import render_circular_map
from cress_primer.visualization.linear import render_linear_map

_REQUIRED_INPUTS = (
    "exclusions",
    "conserved_regions",
    "candidates",
    "candidate_evaluations",
    "pairs",
    "product_predictions_summary",
    "rankings",
    "rotated_fasta",
)
_TOP_N_FOR_MAP = 10


class ReportingStage(Stage):
    """Final human/machine-readable report and visualization. The exclusions
    section is placed first in the HTML report, with equal visual prominence
    to the primer results -- a run that silently dropped a large fraction of
    input is not a clean success even if it produced pairs.
    """

    name = "10_visualization_and_report"
    version = "5"
    relevant_config_keys = ("primer.max_degenerate_positions",)

    def run(self, context: StageContext, inputs: dict[str, Artifact]) -> StageResult:
        missing = [name for name in _REQUIRED_INPUTS if name not in inputs]
        if missing:
            return StageResult(
                status=StageStatus.FAILED,
                error=f"missing required input artifact(s): {', '.join(missing)}",
            )

        exclusions = json.loads(inputs["exclusions"].path.read_text())
        regions_report = json.loads(inputs["conserved_regions"].path.read_text())
        candidates_report = json.loads(inputs["candidates"].path.read_text())
        evaluations_report = json.loads(inputs["candidate_evaluations"].path.read_text())
        pairs_report = json.loads(inputs["pairs"].path.read_text())
        predictions_report = json.loads(inputs["product_predictions_summary"].path.read_text())
        rankings_report = json.loads(inputs["rankings"].path.read_text())
        retained_records = parse_fasta(inputs["rotated_fasta"].path)

        topology = context.config.topology
        sequence_length = regions_report["alignment_length"]
        candidate_by_id = {c["id"]: c for c in candidates_report["candidates"]}
        eval_by_candidate = {c["candidate_id"]: c for c in evaluations_report["candidates"]}
        pair_by_id = {p["id"]: p for p in pairs_report["pairs"]}
        prediction_by_pair = {p["pair_id"]: p for p in predictions_report["pairs"]}
        max_degenerate_positions = context.config.primer.max_degenerate_positions

        pair_rows: list[dict[str, Any]] = []
        isolate_match_rows: list[dict[str, Any]] = []
        map_pairs: list[dict[str, Any]] = []
        for rank, ranking in enumerate(rankings_report["rankings"], start=1):
            pair = pair_by_id[ranking["pair_id"]]
            forward = candidate_by_id[pair["forward_id"]]
            reverse = candidate_by_id[pair["reverse_id"]]
            forward_eval = eval_by_candidate[pair["forward_id"]]
            reverse_eval = eval_by_candidate[pair["reverse_id"]]
            prediction = prediction_by_pair[pair["id"]]

            forward_suggestion = _suggest_degenerate_variant(forward, forward_eval, max_degenerate_positions)
            reverse_suggestion = _suggest_degenerate_variant(reverse, reverse_eval, max_degenerate_positions)

            row = {
                "rank": rank,
                "pair_id": pair["id"],
                "forward_sequence": forward["sequence"],
                "forward_start": forward["binding_interval"]["start"],
                "forward_end": forward["binding_interval"]["end"],
                "reverse_sequence": reverse["sequence"],
                "reverse_start": reverse["binding_interval"]["start"],
                "reverse_end": reverse["binding_interval"]["end"],
                "product_length": pair["product_length"],
                "wraps_origin": pair["wraps_origin"],
                "final_penalty": round(ranking["final_penalty"], 4),
                "full_coverage": prediction["full_coverage"],
                "sequences_predicted": prediction["sequences_predicted"],
                "sequences_total": prediction["sequences_total"],
                "forward_suggested_variant": forward_suggestion,
                "reverse_suggested_variant": reverse_suggestion,
            }
            pair_rows.append(row)
            isolate_match_rows.extend(_isolate_match_rows(pair["id"], forward_eval, reverse_eval))
            if rank <= _TOP_N_FOR_MAP:
                map_pairs.append(
                    {
                        "rank": rank,
                        "pair_id": pair["id"],
                        "forward_start": row["forward_start"],
                        "forward_end": row["forward_end"],
                        "reverse_start": row["reverse_start"],
                        "reverse_end": row["reverse_end"],
                        "wraps_origin": row["wraps_origin"],
                        "product_length": row["product_length"],
                    }
                )

        map_regions = [
            {"id": r["id"], "start": r["alignment_start"], "end": r["alignment_end"]}
            for r in regions_report["regions"]
        ]

        if topology == Topology.CIRCULAR:
            svg = render_circular_map(sequence_length, map_regions, map_pairs)
        else:
            svg = render_linear_map(sequence_length, map_regions, map_pairs)

        stage_dir = context.stage_dir(self.name)

        svg_path = stage_dir / "map.svg"
        svg_path.write_text(svg)

        png_path = stage_dir / "map.png"
        png_generated = _render_png(svg_path, png_path)

        csv_path = stage_dir / "primers.csv"
        write_csv(
            [
                {
                    **{k: v for k, v in row.items() if k not in ("forward_suggested_variant", "reverse_suggested_variant")},
                    "forward_suggested_variant": (row["forward_suggested_variant"] or {}).get("sequence", ""),
                    "reverse_suggested_variant": (row["reverse_suggested_variant"] or {}).get("sequence", ""),
                }
                for row in pair_rows
            ],
            csv_path,
            fieldnames=[
                "rank",
                "pair_id",
                "forward_sequence",
                "forward_start",
                "forward_end",
                "reverse_sequence",
                "reverse_start",
                "reverse_end",
                "product_length",
                "wraps_origin",
                "final_penalty",
                "full_coverage",
                "sequences_predicted",
                "sequences_total",
                "forward_suggested_variant",
                "reverse_suggested_variant",
            ],
        )

        isolate_matches_path = stage_dir / "isolate_matches.csv"
        write_csv(
            isolate_match_rows,
            isolate_matches_path,
            fieldnames=[
                "pair_id",
                "sequence_id",
                "forward_binds",
                "forward_mismatch_count",
                "forward_three_prime_mismatch",
                "reverse_binds",
                "reverse_mismatch_count",
                "reverse_three_prime_mismatch",
            ],
        )

        fasta_path = stage_dir / "primers.fasta"
        fasta_records = []
        for row in pair_rows:
            fasta_records.append((f"{row['pair_id']}_forward", "", row["forward_sequence"]))
            fasta_records.append((f"{row['pair_id']}_reverse", "", row["reverse_sequence"]))
        write_fasta(fasta_records, fasta_path)

        exclusion_summary = _exclusion_summary(exclusions)
        json_summary = {
            "topology": topology.value,
            "retained_sequence_count": len(retained_records),
            "exclusions": exclusion_summary,
            "conserved_region_count": len(regions_report["regions"]),
            "candidate_count": candidates_report["candidate_count"],
            "pair_count": len(pair_rows),
            "pairs": pair_rows,
            "isolate_matches": isolate_match_rows,
        }
        json_path = stage_dir / "report.json"
        json_path.write_text(json.dumps(json_summary, indent=2))

        html_path = stage_dir / "report.html"
        html_path.write_text(_render_html(json_summary, svg, exclusion_summary, top_n=_TOP_N_FOR_MAP))

        warnings: list[str] = []
        if not png_generated:
            warnings.append(
                "PNG map not generated (ImageMagick 'convert' not found on PATH or conversion "
                "failed) -- the SVG map is still available"
            )
        if not pair_rows:
            warnings.append("no primer pairs to report")
        if exclusion_summary["total_excluded"] > 0:
            warnings.append(
                f"{exclusion_summary['total_excluded']} input sequence(s) were excluded before "
                "this run completed -- see the exclusions section of the report"
            )

        outputs = {
            "report_json": json_path,
            "report_html": html_path,
            "primers_csv": csv_path,
            "isolate_matches_csv": isolate_matches_path,
            "primers_fasta": fasta_path,
            "map_svg": svg_path,
        }
        if png_generated:
            outputs["map_png"] = png_path

        return StageResult(
            status=StageStatus.COMPLETED,
            outputs=outputs,
            warnings=warnings,
            summary=f"wrote report with {len(pair_rows)} pair(s) to {html_path}",
        )


def _isolate_match_rows(
    pair_id: str, forward_eval: dict[str, Any], reverse_eval: dict[str, Any]
) -> list[dict[str, Any]]:
    """One row per retained isolate for this pair, showing how well each
    primer matches it. Both candidates were evaluated against the same
    universe of retained sequences, so their evaluation lists share the same
    sequence_ids.
    """
    reverse_by_seq = {e["sequence_id"]: e for e in reverse_eval["evaluations"]}
    rows = []
    for f in forward_eval["evaluations"]:
        r = reverse_by_seq[f["sequence_id"]]
        rows.append(
            {
                "pair_id": pair_id,
                "sequence_id": f["sequence_id"],
                "forward_binds": f["binds"],
                "forward_mismatch_count": f["mismatch_count"],
                "forward_three_prime_mismatch": f["three_prime_mismatch"],
                "reverse_binds": r["binds"],
                "reverse_mismatch_count": r["mismatch_count"],
                "reverse_three_prime_mismatch": r["three_prime_mismatch"],
            }
        )
    return rows


def _suggest_degenerate_variant(
    candidate: dict[str, Any], candidate_eval: dict[str, Any], max_degenerate_positions: int
) -> dict[str, Any] | None:
    """A degenerate (IUPAC-ambiguous) version of this primer that would also
    cover isolates it currently mismatches -- only generated when doing so
    needs at most `max_degenerate_positions` ambiguous positions; otherwise
    None (a suggestion nobody could reasonably synthesize/interpret isn't
    useful). Only meaningful for an already-concrete primer -- a candidate
    that's already degenerate (has its own concrete_variants) was built to
    cover multiple isolates by construction, so a further suggestion doesn't
    apply.
    """
    if candidate["concrete_variants"]:
        return None

    original = candidate["sequence"]
    positions: dict[int, set[str]] = {}
    covers: set[str] = set()
    for record in candidate_eval["evaluations"]:
        if not record["binds"] or not record["mismatches"]:
            continue
        for m in record["mismatches"]:
            positions.setdefault(m["position"], set()).add(m["sequence_base"])
        covers.add(record["sequence_id"])

    if not positions or len(positions) > max_degenerate_positions:
        return None

    chars = list(original)
    for pos, bases in positions.items():
        chars[pos] = iupac_code_for_bases(frozenset(bases | {original[pos]}))

    return {
        "sequence": "".join(chars),
        "degenerate_position_count": len(positions),
        "additionally_covers_sequence_ids": sorted(covers),
    }


def _exclusion_summary(exclusions: list[dict[str, Any]]) -> dict[str, Any]:
    by_reason: dict[str, int] = {}
    for e in exclusions:
        by_reason[e["reason"]] = by_reason.get(e["reason"], 0) + 1
    return {"total_excluded": len(exclusions), "by_reason": by_reason, "records": exclusions}


def _render_png(svg_path: Path, png_path: Path) -> bool:
    if shutil.which("convert") is None:
        return False
    try:
        proc = subprocess.run(
            ["convert", str(svg_path), str(png_path)], capture_output=True, timeout=30
        )
    except (OSError, subprocess.TimeoutExpired):
        return False
    return proc.returncode == 0 and png_path.exists()


def _render_html(summary: dict[str, Any], svg: str, exclusion_summary: dict[str, Any], top_n: int) -> str:
    exclusion_rows = "".join(
        f"<tr><td>{escape(e['sequence_id'])}</td><td>{escape(e['stage'])}</td>"
        f"<td>{escape(e['reason'])}</td><td>{escape(e['detail'])}</td></tr>"
        for e in exclusion_summary["records"]
    )
    exclusions_html = f"""
    <section style="border:2px solid {'#d1495b' if exclusion_summary['total_excluded'] else '#2e9e5b'};
                     border-radius:6px;padding:1em;margin-bottom:1.5em;">
      <h2>Exclusions</h2>
      <p><strong>{exclusion_summary['total_excluded']}</strong> sequence(s) excluded before this
      report was generated.</p>
      {"<table border='1' cellpadding='4' cellspacing='0'><tr><th>Sequence</th><th>Stage</th>"
       "<th>Reason</th><th>Detail</th></tr>" + exclusion_rows + "</table>" if exclusion_summary['records'] else ""}
    </section>
    """

    all_pairs = summary["pairs"]
    shown_pairs = all_pairs[:top_n]

    def _variant_cell(suggestion: dict[str, Any] | None) -> str:
        if not suggestion:
            return "&mdash;"
        return f"<code>{escape(suggestion['sequence'])}</code>"

    pair_rows = "".join(
        f"<tr><td>{p['rank']}</td><td>{escape(p['pair_id'])}</td>"
        f"<td><code>{escape(p['forward_sequence'])}</code></td>"
        f"<td><code>{escape(p['reverse_sequence'])}</code></td>"
        f"<td>{p['forward_start']}–{p['forward_end']}</td>"
        f"<td>{p['reverse_start']}–{p['reverse_end']}</td>"
        f"<td>{p['product_length']}</td><td>{p['wraps_origin']}</td>"
        f"<td>{p['final_penalty']}</td><td>{p['sequences_predicted']}/{p['sequences_total']}</td>"
        f"<td>{_variant_cell(p['forward_suggested_variant'])}</td>"
        f"<td>{_variant_cell(p['reverse_suggested_variant'])}</td></tr>"
        for p in shown_pairs
    )
    pairs_note = (
        f"<p>Showing top {len(shown_pairs)} of {len(all_pairs)} pairs by rank &mdash; "
        "see <code>primers.csv</code> for the full list.</p>"
        if len(all_pairs) > len(shown_pairs)
        else ""
    )
    isolate_note = (
        f"<p>{len(summary['isolate_matches'])} per-isolate match record(s) for these pairs are in "
        "<code>isolate_matches.csv</code> (one row per pair per retained isolate).</p>"
    )

    return f"""<!doctype html>
<html>
<head>
<meta charset="utf-8">
<title>CRESS Primer Report</title>
<style>
body {{ font-family: sans-serif; max-width: 1000px; margin: 2em auto; padding: 0 1em; }}
table {{ border-collapse: collapse; width: 100%; margin: 1em 0; }}
th, td {{ text-align: left; padding: 4px 8px; }}
code {{ font-size: 0.9em; }}
svg {{ max-width: 100%; height: auto; }}
</style>
</head>
<body>
<h1>CRESS Primer Report</h1>
{exclusions_html}
<section>
  <h2>Summary</h2>
  <ul>
    <li>Topology: {escape(summary['topology'])}</li>
    <li>Retained sequences: {summary['retained_sequence_count']}</li>
    <li>Conserved regions: {summary['conserved_region_count']}</li>
    <li>Candidates generated: {summary['candidate_count']}</li>
    <li>Accepted pairs: {summary['pair_count']}</li>
  </ul>
</section>
<section>
  <h2>Map</h2>
  {svg}
</section>
<section>
  <h2>Top primer pairs</h2>
  {pairs_note}
  {isolate_note}
  <p><small>Position columns are alignment-column coordinates (0-based, half-open), not original
  FASTA positions &mdash; see <code>coordinate_maps.json</code> to map back to a specific input
  sequence. Penalty follows primer3's own convention: lower is better (it's a sum of penalties,
  not a 0-1 score) -- it starts from primer3's own real-thermodynamics pair penalty and adds this
  tool's own multi-isolate coverage/conservation/mismatch penalties on top.</small></p>
  <table border="1" cellpadding="4" cellspacing="0">
    <tr><th>Rank</th><th>Pair</th><th>Forward</th><th>Reverse</th>
        <th>Forward position</th><th>Reverse position</th><th>Product (bp)</th>
        <th>Wraps origin</th><th>Penalty</th><th>Coverage</th>
        <th>Forward suggested variant</th><th>Reverse suggested variant</th></tr>
    {pair_rows}
  </table>
</section>
</body>
</html>
"""
