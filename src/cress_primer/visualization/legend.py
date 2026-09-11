from __future__ import annotations

# Shared between the circular and linear map renderers so their color
# choices can't drift out of sync with each other.
REGION_COLOR = "#5b8def"
FORWARD_COLOR = "#2e9e5b"
REVERSE_COLOR = "#d1495b"
AMPLICON_COLOR = "#9b59b6"
ORIGIN_COLOR = "#333333"

CIRCULAR_ITEMS: tuple[tuple[str, str], ...] = (
    ("Conserved region", REGION_COLOR),
    ("Forward primer", FORWARD_COLOR),
    ("Reverse primer", REVERSE_COLOR),
    ("Predicted amplicon", AMPLICON_COLOR),
    ("Origin", ORIGIN_COLOR),
)

# A linear map has no origin marker (only circular topology wraps), so its
# legend drops that entry rather than referencing something that isn't drawn.
LINEAR_ITEMS: tuple[tuple[str, str], ...] = CIRCULAR_ITEMS[:-1]

ITEM_SIZE = 14
LINE_HEIGHT = 20


def legend_height(items: tuple[tuple[str, str], ...] = CIRCULAR_ITEMS) -> float:
    return len(items) * LINE_HEIGHT


def render_legend(x: float, y: float, items: tuple[tuple[str, str], ...] = CIRCULAR_ITEMS, font_size: int = 12) -> str:
    """SVG snippet for a color-key legend, top-left swatch corner at (x, y)."""
    parts: list[str] = []
    for i, (label, color) in enumerate(items):
        row_y = y + i * LINE_HEIGHT
        parts.append(
            f'<rect x="{x:.2f}" y="{row_y:.2f}" width="{ITEM_SIZE}" height="{ITEM_SIZE}" fill="{color}"/>'
        )
        parts.append(
            f'<text x="{x + ITEM_SIZE + 6:.2f}" y="{row_y + ITEM_SIZE - 2:.2f}" '
            f'font-size="{font_size}">{label}</text>'
        )
    return "\n".join(parts)
