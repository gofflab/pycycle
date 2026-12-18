"""Shared styling approximating tricycle's ggplot2 theme (``.gg_theme``)."""

from __future__ import annotations

from typing import Any

import numpy as np

THETA_TICKS = (0.0, 0.5 * np.pi, np.pi, 1.5 * np.pi, 2.0 * np.pi)
THETA_LABELS = ("0π", "0.5π", "1π", "1.5π", "2π")
#: ggplot2 line widths / text sizes are in mm; matplotlib uses points.
MM_TO_PT = 72.27 / 25.4


def new_axes(ax: Any | None = None, *, polar: bool = False, figsize: tuple[float, float] = (4, 3)):
    """Return ``ax`` or a new axes in a new figure."""
    if ax is not None:
        return ax
    import matplotlib.pyplot as plt

    _, ax = plt.subplots(
        figsize=figsize,
        subplot_kw={"projection": "polar"} if polar else None,
        layout="constrained",
    )
    return ax


def apply_theme(ax: Any) -> None:
    """Light theme similar to ``theme_bw`` with only horizontal major grid lines."""
    ax.set_axisbelow(True)
    ax.grid(True, axis="y", linewidth=0.4, color="0.9")
    ax.grid(False, axis="x")
    ax.tick_params(width=0.5, labelsize="small")
    for spine in ax.spines.values():
        spine.set_linewidth(0.6)


def theta_axis(ax: Any, label: str = "θ") -> None:
    """Format the x axis for θ in [0, 2π] with ticks at multiples of π/2."""
    ax.set_xlim(0.0, 2.0 * np.pi)
    ax.set_xticks(THETA_TICKS)
    ax.set_xticklabels(THETA_LABELS)
    ax.set_xlabel(label)
