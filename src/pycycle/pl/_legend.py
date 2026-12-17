"""``circle_scale_legend``: cyclic (donut) colour legend."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np

from .._constants import TWO_PI
from ._palettes import cyclic_cmap
from ._style import MM_TO_PT, new_axes


def circle_scale_legend(
    hue_colors: Sequence[str] | None = None,
    hue_n: int = 500,
    *,
    alpha: float = 0.6,
    y_inner: float = 1.5,
    y_outer: float = 3.0,
    y_text: float = 3.8,
    ymax: float = 4.5,
    text_size: float = 3.0,
    add_stage_label: bool = False,
    g1_pos: float = 0.0,
    s_pos: float = 2.2,
    g2m_pos: float = 3.9,
    ax: Any | None = None,
) -> Any:
    """Draw the cyclic colour legend for cell cycle position.

    Python counterpart of ``tricycle::circle_scale_legend`` (Zheng et al.,
    2022): a donut whose angle encodes θ (0 at three o'clock, increasing
    counter-clockwise) with an arrow indicating the direction of cell cycle
    progression. Use the same ``hue_colors`` / ``hue_n`` / ``alpha`` as in
    :func:`pycycle.plot_emb_circle_scale`.

    Parameters
    ----------
    hue_colors, hue_n
        Anchors and resolution of the cyclic colour scale.
    alpha
        Opacity of the donut.
    y_inner, y_outer
        Inner and outer radius of the donut.
    y_text
        Radius at which the θ labels are placed.
    ymax
        Radial extent of the plot (controls the margin around the donut).
    text_size
        Label size in ggplot2 units (mm), for parity with the R function.
    add_stage_label
        Annotate approximate discrete stages (G1/G0, S, G2|M).
    g1_pos, s_pos, g2m_pos
        Angular positions (radians) of the stage labels.
    ax
        Existing **polar** axes to draw on.

    Returns
    -------
    matplotlib.axes.Axes
        The polar axes containing the legend.
    """
    ax = new_axes(ax, polar=True, figsize=(2.5, 2.5))
    if getattr(ax, "name", "") != "polar":
        raise ValueError("`ax` must be a polar axes (projection='polar').")

    n = int(hue_n)
    # One colour per angular sector, drawn as a single mesh (no seams).
    edges = np.linspace(0.0, TWO_PI, n + 1)
    ax.pcolormesh(
        edges,
        np.asarray([y_inner, y_outer]),
        np.arange(n, dtype=float)[None, :],
        cmap=cyclic_cmap(hue_colors, n),
        vmin=-0.5,
        vmax=n - 0.5,
        alpha=alpha,
        shading="flat",
        edgecolors="none",
        antialiased=False,
        rasterized=True,
    )
    ax.set_ylim(0.0, ymax)
    ax.set_axis_off()

    fontsize = text_size * MM_TO_PT
    r_arrow = (y_outer + y_text) / 2.0
    arc = np.linspace(0.0, 1.75 * np.pi, 200)
    ax.plot(arc[:-1], np.full(arc.size - 1, r_arrow), color="black", alpha=0.5, linewidth=0.8)
    ax.annotate(
        "",
        xy=(arc[-1], r_arrow),
        xytext=(arc[-4], r_arrow),
        arrowprops={"arrowstyle": "->", "color": "black", "alpha": 0.5, "linewidth": 0.8},
    )
    labels = ((0.0, "0/2π", "left"), (0.5 * np.pi, "0.5π", "center"),
              (np.pi, "π", "center"), (1.5 * np.pi, "1.5π", "center"))  # fmt: skip
    for angle, label, ha in labels:
        ax.text(angle, y_text, label, ha=ha, va="center", fontsize=fontsize)

    if add_stage_label:
        r_mid = (y_outer + y_inner) / 2.0
        for angle, label, color in (
            (g1_pos, "G1/G0", "white"),
            (s_pos, "S", "black"),
            (g2m_pos, "G2|M", "black"),
        ):
            ax.text(angle, r_mid, label, ha="center", va="center", fontsize=fontsize, color=color)
    return ax
