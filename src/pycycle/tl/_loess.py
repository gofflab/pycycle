"""``fit_periodic_loess``: loess of a response on the circular position θ."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import replace
from typing import Any

from ..core.loess import PeriodicLoessFit, periodic_loess


def fit_periodic_loess(
    theta: Any,
    y: Any,
    *,
    span: float = 0.3,
    length_out: int = 200,
    plot: bool = False,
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
    **loess_kwargs: Any,
) -> PeriodicLoessFit:
    """Fit a periodic loess line with the cell cycle position as predictor.

    Python port of ``tricycle::fit_periodic_loess`` (Zheng et al., 2022). The
    response (e.g. the log-expression of a gene, or log total UMIs) is
    smoothed against θ with an ordinary loess after replicating the data over
    three periods, so the fitted curve joins up at 0 and 2π.

    Parameters
    ----------
    theta
        Cell cycle position of each cell, in ``[0, 2π]`` (R: ``theta.v``).
    y
        Response variable, same length as ``theta``.
    span
        Loess smoothing parameter α.
    length_out
        Number of points of the fitted line returned in ``pred_df``
        (R: ``length.out``).
    plot
        If ``True``, also draw a scatter plot of ``y`` against θ with the
        fitted line and attach the figure to the result.
    fig_title, point_size, point_alpha, line_size, line_alpha, x_lab, y_lab
        Appearance of the optional plot.
    color_vars
        Optional categorical variable (one value per cell) used to colour the
        points (R: ``color.vars``).
    color_name
        Legend title for ``color_vars``.
    hue_colors
        Colours for the levels of ``color_vars`` (R: ``hue.colors``).
    ax
        Existing :class:`matplotlib.axes.Axes` to draw on when ``plot=True``.
    **loess_kwargs
        Further arguments for the loess fit, as accepted by R's
        ``stats::loess`` (``degree``, ``family``, ``iterations``, ...).

    Returns
    -------
    pycycle.core.PeriodicLoessFit
        With attributes ``fitted``, ``residual``, ``pred_df``, ``rsquared``,
        ``loess`` and (if ``plot=True``) ``fig``; these correspond to the
        elements ``fitted``, ``residual``, ``pred.df``, ``rsquared``,
        ``loess.o`` and ``fig`` of the list returned in R.

    Examples
    --------
    >>> import pycycle as pc
    >>> adata = pc.datasets.neurosphere_example()
    >>> pc.estimate_cycle_position(adata)
    >>> top2a = adata[:, adata.var["Gene"] == "Top2a"].X.toarray().ravel()
    >>> fit = pc.fit_periodic_loess(adata.obs["tricyclePosition"], top2a)
    >>> round(fit.rsquared, 3)
    0.722
    """
    fit = periodic_loess(theta, y, span=span, length_out=length_out, **loess_kwargs)
    if not plot:
        return fit

    from ..pl._loess import periodic_loess_plot

    axes = periodic_loess_plot(
        theta,
        y,
        fit,
        fig_title=fig_title,
        point_size=point_size,
        point_alpha=point_alpha,
        line_size=line_size,
        line_alpha=line_alpha,
        color_vars=color_vars,
        color_name=color_name,
        x_lab=x_lab,
        y_lab=y_lab,
        hue_colors=hue_colors,
        ax=ax,
    )
    return replace(fit, fig=axes.figure)
