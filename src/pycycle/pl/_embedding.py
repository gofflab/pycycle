"""``plot_emb_circle_scale``: embedding coloured by a cyclic variable."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np
import pandas as pd
from anndata import AnnData

from .._constants import POSITION_KEY, TWO_PI
from ._palettes import cyclic_cmap
from ._style import apply_theme


def _resolve_basis(adata: AnnData, dimred: str | int) -> str:
    keys = list(adata.obsm.keys())
    if isinstance(dimred, (int, np.integer)):
        if not keys:
            raise KeyError("adata.obsm is empty; there is no embedding to plot.")
        try:
            return keys[int(dimred)]
        except IndexError:
            raise KeyError(f"adata.obsm has only {len(keys)} embedding(s).") from None
    if dimred not in adata.obsm:
        raise KeyError(f"Embedding {dimred!r} not found in adata.obsm (available: {keys}).")
    return dimred


def plot_emb_circle_scale(
    adata: AnnData,
    color_by: str = POSITION_KEY,
    *,
    facet_by: str | None = None,
    dimred: str | int = 0,
    dims: Sequence[int] = (0, 1),
    fig_title: str | None = None,
    point_size: float = 2.1,
    point_alpha: float = 0.6,
    x_lab: str | None = None,
    y_lab: str | None = None,
    hue_colors: Sequence[str] | None = None,
    hue_n: int = 500,
    plot_legend: bool = False,
    ax: Any | None = None,
) -> Any:
    """Scatter plot of an embedding coloured by cell cycle position.

    Python counterpart of ``tricycle::plot_emb_circle_scale`` (Zheng et al.,
    2022). Any embedding in ``adata.obsm`` (the cell cycle embedding, PCA,
    UMAP, ...) can be coloured by a cyclic variable bounded in ``[0, 2π]``
    using a colour scale that wraps around.

    Parameters
    ----------
    adata
        Annotated data containing the embedding.
    color_by
        Column of ``adata.obs`` holding the cyclic variable.
    facet_by
        Optional column of ``adata.obs``. If given, one additional panel per
        level is drawn in which the cells of that level are highlighted over
        the remaining cells in grey.
    dimred
        Key of the embedding in ``adata.obsm``, or its integer position
        (default: the first embedding, as in R).
    dims
        The two (zero-based) columns of the embedding to plot (R: ``dim``,
        one-based).
    fig_title
        Title; defaults to ``"(n=<number of cells>)"``.
    point_size, point_alpha
        Marker diameter (points) and opacity.
    x_lab, y_lab
        Axis labels; default to the embedding name and dimension.
    hue_colors, hue_n
        Anchors and resolution of the cyclic colour scale; see
        ``pycycle.pl.cyclic_cmap``.
    plot_legend
        Add a (linear) colour bar. The authors recommend the cyclic legend
        from ``pycycle.circle_scale_legend`` instead.
    ax
        Existing axes to draw on (only without ``facet_by``).

    Returns
    -------
    matplotlib.axes.Axes or list of matplotlib.axes.Axes
        A single axes, or with ``facet_by`` a list whose first element shows
        all cells and whose remaining elements are the per-level panels (all
        in one figure).

    Examples
    --------
    >>> import pycycle as pc
    >>> adata = pc.datasets.neurosphere_example()
    >>> pc.estimate_cycle_position(adata)
    >>> ax = pc.plot_emb_circle_scale(adata, point_size=3.5, point_alpha=0.9)
    """
    import matplotlib.pyplot as plt

    if not isinstance(adata, AnnData):
        raise TypeError("adata must be an AnnData object.")
    if len(dims) != 2:
        raise ValueError("The function can only plot 2 dims at this time. Change `dims`.")
    if color_by not in adata.obs.columns:
        raise KeyError(f"The color_by variable {color_by!r} does not exist in adata.obs.")
    if facet_by is not None and facet_by not in adata.obs.columns:
        raise KeyError(f"The facet_by variable {facet_by!r} does not exist in adata.obs.")

    basis = _resolve_basis(adata, dimred)
    emb: np.ndarray = np.asarray(adata.obsm[basis])[:, list(dims)]
    color = adata.obs[color_by].to_numpy(dtype=np.float64)
    cmap = cyclic_cmap(hue_colors, hue_n)

    if fig_title is None:
        fig_title = f"(n={emb.shape[0]})"
    stem = basis.removeprefix("X_")
    if x_lab is None:
        x_lab = f"{stem} {dims[0] + 1}"
    if y_lab is None:
        y_lab = f"{stem} {dims[1] + 1}"
    pad_x = np.ptp(emb[:, 0]) * 0.05
    pad_y = np.ptp(emb[:, 1]) * 0.05
    x_lim = (emb[:, 0].min() - pad_x, emb[:, 0].max() + pad_x)
    y_lim = (emb[:, 1].min() - pad_y, emb[:, 1].max() + pad_y)

    def draw(axis: Any, mask: np.ndarray | None, title: str) -> Any:
        if mask is not None:
            axis.scatter(
                emb[~mask, 0], emb[~mask, 1], s=point_size**2, alpha=0.4, color="0.9", linewidths=0
            )
            sel = mask
        else:
            sel = np.ones(emb.shape[0], dtype=bool)
        sc = axis.scatter(
            emb[sel, 0],
            emb[sel, 1],
            c=color[sel],
            cmap=cmap,
            vmin=0.0,
            vmax=TWO_PI,
            s=point_size**2,
            alpha=point_alpha,
            linewidths=0,
        )
        axis.set_xlim(x_lim)
        axis.set_ylim(y_lim)
        axis.set_xlabel(x_lab)
        axis.set_ylabel(y_lab)
        axis.set_title(title)
        apply_theme(axis)
        return sc

    if facet_by is None:
        if ax is None:
            _, ax = plt.subplots(figsize=(4, 3.5), layout="constrained")
        sc = draw(ax, None, fig_title)
        if plot_legend:
            ax.figure.colorbar(sc, ax=ax, label=color_by)
        return ax

    if ax is not None:
        raise ValueError("`ax` cannot be combined with `facet_by`; a new figure is created.")
    facet = pd.Categorical(adata.obs[facet_by]).remove_unused_categories()
    levels = list(facet.categories)
    n_panels = 1 + len(levels)
    n_cols = min(n_panels, 3)
    n_rows = int(np.ceil(n_panels / n_cols))
    fig, grid = plt.subplots(
        n_rows, n_cols, figsize=(4 * n_cols, 3.5 * n_rows), squeeze=False, layout="constrained"
    )
    axes = list(grid.ravel())
    sc = draw(axes[0], None, fig_title)
    for i, level in enumerate(levels):
        draw(axes[i + 1], np.asarray(facet.codes) == i, str(level))
    for extra in axes[n_panels:]:
        extra.set_visible(False)
    if plot_legend:
        fig.colorbar(sc, ax=axes[:n_panels], label=color_by)
    return axes[:n_panels]
