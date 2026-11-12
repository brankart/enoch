"""Colours and chart chrome (reference palette of the data-viz guidelines, light mode).

Categorical hues are assigned in this fixed order and never cycled; sequential
magnitude uses one hue (blue), light to dark. Values are used unchanged from the
documented, validated reference palette.
"""
from matplotlib.colors import LinearSegmentedColormap

CATEGORICAL = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100",
               "#e87ba4", "#008300", "#6250d6", "#e34948"]

# Blue ramp, steps 250 -> 700 (lightest step kept visible on the light surface).
SEQUENTIAL_BLUE = ["#86b6ef", "#6da7ec", "#5598e7", "#3987e5", "#2a78d6",
                   "#256abf", "#1c5cab", "#184f95", "#104281", "#0d366b"]
SEQUENTIAL_CMAP = LinearSegmentedColormap.from_list("enoch_blue", SEQUENTIAL_BLUE)
# Wider blue ramp for maps spanning several decades (log scale): the same
# hue, from a light tint (#2a78d6 mixed with the surface) to a darker step, so
# that lightness separates more levels. Lightest step distinct from SURFACE.
SEQUENTIAL_BLUE_WIDE = ["#dbe8f8", "#b5d0f3", "#86b6ef", "#5598e7", "#2a78d6",
                        "#1c5cab", "#104281", "#0a2a52"]
SEQUENTIAL_WIDE_CMAP = LinearSegmentedColormap.from_list("enoch_blue_wide", SEQUENTIAL_BLUE_WIDE)

SURFACE = "#fcfcfb"
INK_PRIMARY = "#0b0b0b"
INK_SECONDARY = "#52514e"
INK_MUTED = "#898781"
GRIDLINE = "#e1e0d9"
BASELINE = "#c3c2b7"
LAND = "#e1e0d9"
COAST = "#c3c2b7"

FONT = ["system-ui", "-apple-system", "Segoe UI", "Helvetica", "Arial", "sans-serif"]


def apply(ax):
    """Recessive axes: muted ticks, hairline grid, no top/right spines."""
    ax.set_facecolor(SURFACE)
    ax.grid(True, color=GRIDLINE, linewidth=0.5, zorder=0)
    ax.tick_params(colors=INK_MUTED, labelcolor=INK_SECONDARY, labelsize=8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(BASELINE)
    ax.xaxis.label.set_color(INK_SECONDARY)
    ax.yaxis.label.set_color(INK_SECONDARY)
    ax.title.set_color(INK_PRIMARY)


def rc():
    """Matplotlib rc settings for EnOCH figures."""
    return {"font.family": "sans-serif", "font.sans-serif": FONT,
            "figure.facecolor": SURFACE, "savefig.facecolor": SURFACE,
            "axes.titlesize": 10, "axes.labelsize": 9, "legend.fontsize": 8,
            "legend.frameon": False}
