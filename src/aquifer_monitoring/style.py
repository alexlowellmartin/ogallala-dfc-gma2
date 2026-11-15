"""Shared figure style: colours, matplotlib defaults and a few map helpers."""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import matplotlib

if "ipykernel" not in sys.modules:  # keep inline plots working in notebooks
    matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#898781"
GRIDLINE = "#e1e0d9"
AXIS = "#c3c2b7"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"   # categorical slots 1-3
YELLOW = "#eda100"                                     # slot 4
MAGENTA, GREEN = "#e87ba4", "#008300"                  # slots 5-6
GREY = "#b9b7b0"                                       # de-emphasised series


def style() -> None:
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": ["Segoe UI", "DejaVu Sans"],
        "font.size": 10, "text.color": INK, "axes.labelcolor": INK2,
        "axes.edgecolor": AXIS, "axes.linewidth": 0.8, "axes.titlesize": 11,
        "axes.titleweight": "semibold", "axes.titlelocation": "left", "axes.titlepad": 10,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": GRIDLINE, "grid.linewidth": 0.6,
        "axes.axisbelow": True, "xtick.color": MUTED, "ytick.color": MUTED,
        "xtick.labelcolor": INK2, "ytick.labelcolor": INK2,
        "xtick.major.size": 0, "ytick.major.size": 0, "legend.frameon": False,
        "lines.linewidth": 2, "figure.dpi": 110,
    })


def save(fig, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=160, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


def map_axes(ax) -> None:
    ax.set_axis_off()
    ax.set_aspect("equal")


def scalebar(ax, km: int = 100) -> None:
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    x, y = x0 + 0.78 * (x1 - x0) - km * 1000, y0 + 0.04 * (y1 - y0)
    ax.plot([x, x + km * 1000], [y, y], color=INK2, lw=1.5, solid_capstyle="butt")
    ax.text(x + km * 500, y + 0.012 * (y1 - y0), f"{km} km", ha="center", va="bottom",
            fontsize=8, color=INK2)
