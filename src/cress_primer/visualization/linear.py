from __future__ import annotations

from typing import Any

from cress_primer.visualization.legend import (
    AMPLICON_COLOR as _AMPLICON_COLOR,
    FORWARD_COLOR as _FORWARD_COLOR,
    LINEAR_ITEMS,
    REGION_COLOR as _REGION_COLOR,
    REVERSE_COLOR as _REVERSE_COLOR,
    legend_height,
    render_legend,
)

_MARGIN = 40
_BACKBONE_Y = 100
_REGION_HEIGHT = 12
_PRIMER_HEIGHT = 14


def render_linear_map(
    sequence_length: int,
    regions: list[dict[str, Any]],
    pairs: list[dict[str, Any]],
    width: int = 900,
    height: int = 400,
) -> str:
    """Renders a linear 5'->3' map: backbone, conserved regions as blocks,
    inward-facing primer arrows, and amplicon spans beneath, followed by a
    color-key legend. Canvas height grows to fit however many pair rows and
    the legend actually need, rather than a fixed height that could clip a
    longer pair list.
    """
    plot_width = width - 2 * _MARGIN

    def x(position: int) -> float:
        return _MARGIN + (position / sequence_length) * plot_width

    amplicon_y = _BACKBONE_Y + 40
    legend_y = amplicon_y + max(len(pairs), 1) * 30 + 20
    height = max(height, legend_y + legend_height(LINEAR_ITEMS) + 20)

    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="sans-serif">',
        f'<line x1="{_MARGIN}" y1="{_BACKBONE_Y}" x2="{width - _MARGIN}" y2="{_BACKBONE_Y}" '
        f'stroke="#999" stroke-width="2"/>',
        f'<text x="{_MARGIN}" y="{_BACKBONE_Y - 15}" font-size="12">5\'</text>',
        f'<text x="{width - _MARGIN}" y="{_BACKBONE_Y - 15}" font-size="12" text-anchor="end">3\'</text>',
    ]

    for region in regions:
        x1, x2 = x(region["start"]), x(region["end"])
        parts.append(
            f'<rect x="{x1:.2f}" y="{_BACKBONE_Y - _REGION_HEIGHT / 2:.2f}" '
            f'width="{(x2 - x1):.2f}" height="{_REGION_HEIGHT}" fill="{_REGION_COLOR}" opacity="0.7">'
            f'<title>{region["id"]}</title></rect>'
        )

    for i, pair in enumerate(pairs):
        rank = pair["rank"]
        f_start, f_end = pair["forward_start"], pair["forward_end"]
        r_start, r_end = pair["reverse_start"], pair["reverse_end"]
        row_y = amplicon_y + i * 30

        # forward primer: right-pointing triangle at its start
        fx = x(f_start)
        parts.append(
            f'<polygon points="{fx:.2f},{_BACKBONE_Y - _PRIMER_HEIGHT} {fx:.2f},{_BACKBONE_Y} '
            f'{fx + 10:.2f},{_BACKBONE_Y - _PRIMER_HEIGHT / 2}" fill="{_FORWARD_COLOR}">'
            f'<title>pair {rank} forward</title></polygon>'
        )
        # reverse primer: left-pointing triangle at its end
        rx = x(r_end)
        parts.append(
            f'<polygon points="{rx:.2f},{_BACKBONE_Y} {rx:.2f},{_BACKBONE_Y + _PRIMER_HEIGHT} '
            f'{rx - 10:.2f},{_BACKBONE_Y + _PRIMER_HEIGHT / 2}" fill="{_REVERSE_COLOR}">'
            f'<title>pair {rank} reverse</title></polygon>'
        )

        # amplicon span
        ax1, ax2 = x(f_start), x(r_end)
        parts.append(
            f'<line x1="{ax1:.2f}" y1="{row_y}" x2="{ax2:.2f}" y2="{row_y}" '
            f'stroke="{_AMPLICON_COLOR}" stroke-width="3"/>'
        )
        parts.append(
            f'<text x="{(ax1 + ax2) / 2:.2f}" y="{row_y - 6}" font-size="11" text-anchor="middle">'
            f'{rank}: {pair["product_length"]} bp</text>'
        )

    parts.append(render_legend(x=_MARGIN, y=legend_y, items=LINEAR_ITEMS))
    parts.append("</svg>")
    return "\n".join(parts)
