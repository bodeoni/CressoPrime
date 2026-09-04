from __future__ import annotations

import math
from typing import Any

_BACKBONE_RADIUS = 260
_REGION_RADIUS = 260
_REGION_WIDTH = 14
_PRIMER_RADIUS_OUTER = 280
_PRIMER_RADIUS_INNER = 245
_AMPLICON_RADIUS = 210

_REGION_COLOR = "#5b8def"
_FORWARD_COLOR = "#2e9e5b"
_REVERSE_COLOR = "#d1495b"
_AMPLICON_COLOR = "#9b59b6"
_ORIGIN_COLOR = "#333333"


def _point(cx: float, cy: float, radius: float, angle_deg: float) -> tuple[float, float]:
    angle_rad = math.radians(angle_deg)
    return (cx + radius * math.sin(angle_rad), cy - radius * math.cos(angle_rad))


def _angle(position: int, sequence_length: int) -> float:
    """Position 0 sits at the top (12 o'clock); increases clockwise."""
    return (position / sequence_length) * 360.0


def _arc_path(cx: float, cy: float, radius: float, start_pos: int, end_pos: int, sequence_length: int) -> str:
    """SVG path `d` for an arc from start_pos to end_pos going clockwise,
    correctly handling wraparound (end_pos < start_pos)."""
    span = (end_pos - start_pos) % sequence_length
    if span == 0:
        span = sequence_length
    start_angle = _angle(start_pos, sequence_length)
    end_angle = start_angle + (span / sequence_length) * 360.0
    x1, y1 = _point(cx, cy, radius, start_angle)
    x2, y2 = _point(cx, cy, radius, end_angle)
    large_arc = 1 if span / sequence_length > 0.5 else 0
    return f"M {x1:.2f} {y1:.2f} A {radius:.2f} {radius:.2f} 0 {large_arc} 1 {x2:.2f} {y2:.2f}"


def render_circular_map(
    sequence_length: int,
    regions: list[dict[str, Any]],
    pairs: list[dict[str, Any]],
    width: int = 700,
    height: int = 700,
) -> str:
    """Renders a circular genome map: backbone, conserved regions as arcs,
    the origin marker, and (a small number of) ranked primer pairs as
    forward/reverse tick marks with a connecting amplicon arc.
    """
    cx, cy = width / 2, height / 2
    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="sans-serif">',
        f'<circle cx="{cx}" cy="{cy}" r="{_BACKBONE_RADIUS}" fill="none" stroke="#999" stroke-width="2"/>',
    ]

    for region in regions:
        d = _arc_path(cx, cy, _REGION_RADIUS, region["start"], region["end"], sequence_length)
        parts.append(
            f'<path d="{d}" fill="none" stroke="{_REGION_COLOR}" stroke-width="{_REGION_WIDTH}" '
            f'opacity="0.7"><title>{region["id"]}</title></path>'
        )

    ox, oy = _point(cx, cy, _BACKBONE_RADIUS, 0)
    parts.append(f'<line x1="{cx}" y1="{cy - _BACKBONE_RADIUS - 10}" x2="{ox:.2f}" y2="{oy:.2f}" '
                 f'stroke="{_ORIGIN_COLOR}" stroke-width="2"/>')
    parts.append(f'<text x="{cx}" y="{cy - _BACKBONE_RADIUS - 15}" text-anchor="middle" font-size="12">origin</text>')

    for pair in pairs:
        rank = pair["rank"]
        f_start, f_end = pair["forward_start"], pair["forward_end"]
        r_start, r_end = pair["reverse_start"], pair["reverse_end"]

        fx1, fy1 = _point(cx, cy, _PRIMER_RADIUS_INNER, _angle(f_start, sequence_length))
        fx2, fy2 = _point(cx, cy, _PRIMER_RADIUS_OUTER, _angle(f_start, sequence_length))
        parts.append(
            f'<line x1="{fx1:.2f}" y1="{fy1:.2f}" x2="{fx2:.2f}" y2="{fy2:.2f}" '
            f'stroke="{_FORWARD_COLOR}" stroke-width="3"><title>pair {rank} forward</title></line>'
        )

        rx1, ry1 = _point(cx, cy, _PRIMER_RADIUS_INNER, _angle(r_end, sequence_length))
        rx2, ry2 = _point(cx, cy, _PRIMER_RADIUS_OUTER, _angle(r_end, sequence_length))
        parts.append(
            f'<line x1="{rx1:.2f}" y1="{ry1:.2f}" x2="{rx2:.2f}" y2="{ry2:.2f}" '
            f'stroke="{_REVERSE_COLOR}" stroke-width="3"><title>pair {rank} reverse</title></line>'
        )

        amplicon_d = _arc_path(cx, cy, _AMPLICON_RADIUS, f_start, r_end, sequence_length)
        parts.append(
            f'<path d="{amplicon_d}" fill="none" stroke="{_AMPLICON_COLOR}" stroke-width="4">'
            f'<title>pair {rank}: {pair["product_length"]} bp'
            f'{" (wraps origin)" if pair["wraps_origin"] else ""}</title></path>'
        )

        label_x, label_y = _point(cx, cy, _PRIMER_RADIUS_OUTER + 14, _angle(f_start, sequence_length))
        parts.append(f'<text x="{label_x:.2f}" y="{label_y:.2f}" font-size="11" text-anchor="middle">{rank}</text>')

    parts.append("</svg>")
    return "\n".join(parts)
