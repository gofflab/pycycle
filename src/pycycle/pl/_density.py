"""``plot_ccposition_den``: kernel density of θ stratified by a factor."""

from __future__ import annotations

import warnings
from collections.abc import Sequence
from typing import Any

import numpy as np

from .._constants import SET1_PALETTE, TWO_PI
from ..exceptions import PycycleWarning
from ..tl._density import _as_categorical, ccposition_density
from ._palettes import cyclic_cmap
from ._style import MM_TO_PT, apply_theme, new_axes, theta_axis


def plot_ccposition_den(
    theta: Any,
    color_var: Sequence[Any],
    color_name: str,
    *,
    palette: Sequence[str] | None = None,
    fig_title: str | None = None,
    type: str = "linear",
    bw: float = 30.0,
    weighted: bool = False,
    line_size: float = 0.5,
    line_alpha: float = 0.5,
    add_rug: bool = True,
    rug_palette: Sequence[str] | None = None,
    ax: Any | None = None,
    **line_kwargs: Any,
) -> Any:
    """Plot the kernel density of cell cycle position, stratified by a factor.

    Python counterpart of ``tricycle::plot_ccposition_den`` (Zheng et al.,
    2022). Densities are estimated with a von Mises kernel
    (:func:`pycycle.ccposition_density`) and drawn in Cartesian or polar
    coordinates. Coloured lines are the levels of ``color_var``; the dashed
    black line is the marginal density of all cells.

    Parameters
    ----------
    theta
        Cell cycle position of each cell, in ``[0, 2π]`` (R: ``theta.v``).
    color_var
        Factor used to stratify the cells, e.g. sample or ``CCStage``
        (R: ``color_var.v``).
    color_name
        Legend title.
    palette
        One colour per level (R: ``palette.v``). Defaults to the ColorBrewer
        *Set1* palette; in that case, if there are more than 8 levels only the
        8 most populous are shown.
    fig_title
        Title; defaults to ``"(n=<number of cells>)"``.
    type
        ``"linear"`` (Cartesian) or ``"circular"`` (polar coordinates).
    bw
        Concentration parameter of the von Mises kernel (larger is less
        smooth).
    weighted
        Weight each density by the proportion of cells in its level.
    line_size, line_alpha
        Line width (ggplot2 mm units) and opacity.
    add_rug
        Add a strip showing the cyclic colour scale of θ (R: ``addRug``).
    rug_palette
        Colours of that strip; defaults to the tricycle cyclic palette.
    ax
        Existing axes to draw on (polar if ``type="circular"``).
    **line_kwargs
        Passed to :meth:`matplotlib.axes.Axes.plot`.

    Returns
    -------
    matplotlib.axes.Axes

    Examples
    --------
    >>> import pycycle as pc
    >>> adata = pc.datasets.neurosphere_example()
    >>> pc.estimate_cycle_position(adata)
    >>> ax = pc.plot_ccposition_den(
    ...     adata.obs["tricyclePosition"], adata.obs["sample"], "sample", bw=10)
    """
    if type not in ("linear", "circular"):
        raise ValueError("type must be 'linear' or 'circular'.")
    n_levels = len(_as_categorical(color_var).remove_unused_categories().categories)
    den = ccposition_density(
        theta,
        color_var,
        bw=bw,
        weighted=weighted,
        max_levels=8 if (palette is None and n_levels > 8) else None,
    )
    levels = den.levels
    if palette is None:
        colors = list(SET1_PALETTE[: len(levels)])
    else:
        if len(levels) > len(palette):
            warnings.warn(
                "The number of colors in `palette` doesn't match the number of levels in "
                "color_var.",
                PycycleWarning,
                stacklevel=2,
            )
        colors = [palette[i % len(palette)] for i in range(len(levels))]

    n_cells = int(np.asarray(theta).size)
    if fig_title is None:
        fig_title = f"(n={n_cells})"
    lw = line_size * MM_TO_PT
    max_v = float(max(den.overall["y"].max(), den.stratified["y"].max()))
    offset = max_v if type == "circular" else 0.0
    cmap = cyclic_cmap(rug_palette, 500)

    ax = new_axes(ax, polar=(type == "circular"), figsize=(4.5, 3.2))
    for level, color in zip(levels, colors, strict=True):
        df = den.stratified[den.stratified["color"] == level]
        ax.plot(
            df["x"],
            df["y"] + offset,
            color=color,
            linewidth=lw,
            alpha=line_alpha,
            label=f"{level}\nn={den.counts[level]}",
            **line_kwargs,
        )
    ax.plot(
        den.overall["x"],
        den.overall["y"] + offset,
        color="black",
        linestyle="dashed",
        linewidth=lw,
        alpha=line_alpha,
        **line_kwargs,
    )
    rug_x = np.linspace(0.0, TWO_PI, 200)

    if type == "linear":
        theta_axis(ax)
        ax.set_ylabel("Density")
        apply_theme(ax)
        if add_rug:
            y0, y1 = ax.get_ylim()
            ax.vlines(rug_x, y0, y0 + 0.03 * (y1 - y0), colors=cmap(rug_x / TWO_PI), linewidth=1.0)
            ax.set_ylim(y0, y1)
    else:
        if getattr(ax, "name", "") != "polar":
            raise ValueError("`ax` must be a polar axes when type='circular'.")
        ax.set_ylim(0.0, max_v * 2.0)
        ax.set_yticks([max_v, max_v * 1.5, max_v * 2.0])
        ax.set_yticklabels(["0", f"{max_v * 0.5:.3g}", f"{max_v:.3g}"], fontsize="small")
        ax.set_xticks([0.0, 0.5 * np.pi, np.pi, 1.5 * np.pi])
        ax.set_xticklabels(["0π", "0.5π", "1π", "1.5π"])
        ax.grid(True, linewidth=0.4, color="0.9")
        if add_rug:
            ax.pcolormesh(
                np.linspace(0.0, TWO_PI, cmap.N + 1),
                np.asarray([max_v * 0.75, max_v * 0.95]),
                np.arange(cmap.N, dtype=float)[None, :],
                cmap=cmap,
                vmin=-0.5,
                vmax=cmap.N - 0.5,
                alpha=0.6,
                shading="flat",
                edgecolors="none",
                antialiased=False,
                rasterized=True,
            )
    ax.set_title(fig_title)
    ax.legend(
        title=color_name,
        frameon=False,
        fontsize="small",
        title_fontsize="small",
        loc="center left",
        bbox_to_anchor=(1.02 if type == "linear" else 1.12, 0.5),
    )
    return ax
