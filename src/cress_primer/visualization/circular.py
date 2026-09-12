from __future__ import annotations

import math
from typing import Any

from cress_primer.visualization.legend import (
    AMPLICON_COLOR as _AMPLICON_COLOR,
    FORWARD_COLOR as _FORWARD_COLOR,
    ORIGIN_COLOR as _ORIGIN_COLOR,
    REGION_COLOR as _REGION_COLOR,
    REVERSE_COLOR as _REVERSE_COLOR,
    render_legend,
)

_BACKBONE_RADIUS = 260
_REGION_RADIUS = 260
_REGION_WIDTH = 14
_PRIMER_RADIUS_OUTER = 280
_PRIMER_RADIUS_INNER = 245
# Amplicons are drawn as concentric rings, one radius per pair, rather than
# all at one fixed radius -- pairs sharing or bordering the same conserved
# region (common: primer3 often returns several candidates from the same
# region) would otherwise sit end-to-end at the same radius and visually
# fuse into what looks like a single large arc, hiding that there were
# several distinct, mostly-small products.
_AMPLICON_RADIUS_OUTER = 205
_AMPLICON_RADIUS_INNER = 55

# Extra width reserved on the right for the legend, so it never overlaps the
# plot itself regardless of how the primer ticks/labels happen to fall.
_LEGEND_PANEL_WIDTH = 220


def _point(cx: float, cy: float, radius: float, angle_deg: float) -> tuple[float, float]:
    angle_rad = math.radians(angle_deg)
    return (cx + radius * math.sin(angle_rad), cy - radius * math.cos(angle_rad))


def _angle(position: int, sequence_length: int) -> float:
    """Position 0 sits at the top (12 o'clock); increases clockwise."""
    return (position / sequence_length) * 360.0


def _arc_span(start_pos: int, end_pos: int, sequence_length: int) -> tuple[float, float]:
    """(start_angle, end_angle) for a clockwise arc from start_pos to
    end_pos, correctly handling wraparound (end_pos < start_pos)."""
    span = (end_pos - start_pos) % sequence_length
    if span == 0:
        span = sequence_length
    start_angle = _angle(start_pos, sequence_length)
    end_angle = start_angle + (span / sequence_length) * 360.0
    return start_angle, end_angle


def _arc_path(cx: float, cy: float, radius: float, start_pos: int, end_pos: int, sequence_length: int) -> str:
    """SVG path `d` for an arc from start_pos to end_pos going clockwise,
    correctly handling wraparound (end_pos < start_pos)."""
    start_angle, end_angle = _arc_span(start_pos, end_pos, sequence_length)
    x1, y1 = _point(cx, cy, radius, start_angle)
    x2, y2 = _point(cx, cy, radius, end_angle)
    large_arc = 1 if (end_angle - start_angle) / 360.0 > 0.5 else 0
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
    forward/reverse tick marks with a connecting amplicon arc. Each pair's
    amplicon arc gets its own concentric radius (outermost = rank 1) rather
    than one shared radius, so pairs whose regions border or overlap each
    other (common -- primer3 often returns several candidates from the same
    conserved region) stay visually distinguishable instead of fusing into
    what looks like a single large arc. A color-key legend is drawn in a
    dedicated panel to the right of the plot itself.
    """
    total_width = width + _LEGEND_PANEL_WIDTH
    cx, cy = width / 2, height / 2
    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{total_width}" height="{height}" '
        f'viewBox="0 0 {total_width} {height}" font-family="sans-serif">',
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

    ring_count = max(len(pairs) - 1, 1)
    ring_step = (_AMPLICON_RADIUS_OUTER - _AMPLICON_RADIUS_INNER) / ring_count

    for i, pair in enumerate(pairs):
        rank = pair["rank"]
        f_start, f_end = pair["forward_start"], pair["forward_end"]
        r_start, r_end = pair["reverse_start"], pair["reverse_end"]
        amplicon_radius = _AMPLICON_RADIUS_OUTER - i * ring_step

        # <title> as a direct child of <line> renders fine in a browser but
        # is silently dropped (the whole line disappears, not just the
        # tooltip) by ImageMagick's SVG rasterizer -- wrapping in <g> keeps
        # the tooltip and fixes map.png without changing what's on screen in
        # an SVG viewer.
        fx1, fy1 = _point(cx, cy, _PRIMER_RADIUS_INNER, _angle(f_start, sequence_length))
        fx2, fy2 = _point(cx, cy, _PRIMER_RADIUS_OUTER, _angle(f_start, sequence_length))
        parts.append(
            f'<g><title>pair {rank} forward</title>'
            f'<line x1="{fx1:.2f}" y1="{fy1:.2f}" x2="{fx2:.2f}" y2="{fy2:.2f}" '
            f'stroke="{_FORWARD_COLOR}" stroke-width="3"/></g>'
        )

        rx1, ry1 = _point(cx, cy, _PRIMER_RADIUS_INNER, _angle(r_end, sequence_length))
        rx2, ry2 = _point(cx, cy, _PRIMER_RADIUS_OUTER, _angle(r_end, sequence_length))
        parts.append(
            f'<g><title>pair {rank} reverse</title>'
            f'<line x1="{rx1:.2f}" y1="{ry1:.2f}" x2="{rx2:.2f}" y2="{ry2:.2f}" '
            f'stroke="{_REVERSE_COLOR}" stroke-width="3"/></g>'
        )

        amplicon_d = _arc_path(cx, cy, amplicon_radius, f_start, r_end, sequence_length)
        parts.append(
            f'<path d="{amplicon_d}" fill="none" stroke="{_AMPLICON_COLOR}" stroke-width="4">'
            f'<title>pair {rank}: {pair["product_length"]} bp'
            f'{" (wraps origin)" if pair["wraps_origin"] else ""}</title></path>'
        )

        start_angle, end_angle = _arc_span(f_start, r_end, sequence_length)
        label_x, label_y = _point(cx, cy, amplicon_radius, (start_angle + end_angle) / 2)
        parts.append(
            f'<text x="{label_x:.2f}" y="{label_y:.2f}" font-size="9" text-anchor="middle" '
            f'dy="-3">{rank}: {pair["product_length"]} bp</text>'
        )

    parts.append(render_legend(x=width + 20, y=cy - 50))
    parts.append("</svg>")
    return "\n".join(parts)
