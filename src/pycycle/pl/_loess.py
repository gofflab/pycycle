"""Scatter plot with periodic loess line."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np
import pandas as pd

from ..core.loess import PeriodicLoessFit
from ._style import MM_TO_PT, apply_theme, new_axes, theta_axis


def periodic_loess_plot(
    theta: Any,
    y: Any,
    fit: PeriodicLoessFit,
    *,
    fig_title: str | None = None,
    point_size: float = 2.1,
    point_alpha: float = 0.6,
    line_size: float = 0.8,
    line_alpha: float = 0.8,
    color_vars: Sequence[Any] | None = None,
    color_name: str | None = None,
    x_lab: str = "θ",
    y_lab: str = "y",
    hue_colors: Sequence[str] | None = None,
    ax: Any | None = None,
) -> Any:
    """Draw ``y`` against θ with the fitted periodic loess line; return the Axes."""
    theta_arr = np.asarray(theta, dtype=np.float64)
    y_arr = np.asarray(y, dtype=np.float64)
    ax = new_axes(ax)
    if fig_title is None:
        fig_title = f"(n={theta_arr.size})"

    if color_vars is not None:
        groups = pd.Categorical(color_vars)
        if len(groups) != theta_arr.size:
            raise ValueError("Length of theta does not match color_vars.")
        levels = list(groups.categories)
        if hue_colors is not None and len(hue_colors) != len(levels):
            raise ValueError("Number of colors does not match the number of levels of color_vars.")
        for i, level in enumerate(levels):
            mask = np.asarray(groups.codes) == i
            ax.scatter(
                theta_arr[mask],
                y_arr[mask],
                s=point_size**2,
                alpha=point_alpha,
                linewidths=0,
                color=None if hue_colors is None else hue_colors[i],
                label=str(level),
            )
        ax.legend(title=color_name, frameon=False, fontsize="small", title_fontsize="small")
    else:
        ax.scatter(
            theta_arr, y_arr, s=point_size**2, alpha=point_alpha, linewidths=0, color="black"
        )

    ax.plot(
        fit.pred_df["x"],
        fit.pred_df["y"],
        color="black",
        linewidth=line_size * MM_TO_PT,
        alpha=line_alpha,
    )
    theta_axis(ax, x_lab)
    ax.set_ylabel(y_lab)
    ax.set_title(fig_title)
    apply_theme(ax)
    return ax
