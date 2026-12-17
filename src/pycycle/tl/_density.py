"""Kernel density of the cell cycle position, overall and stratified."""

from __future__ import annotations

import warnings
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd

from .._constants import TWO_PI
from .._logging import logger
from ..core.circular import vonmises_density
from ..exceptions import PycycleWarning


@dataclass(frozen=True)
class PositionDensity:
    """Densities computed by :func:`ccposition_density`.

    Attributes
    ----------
    overall
        DataFrame with columns ``x`` (θ) and ``y`` (density of all cells);
        ``all.df`` in the R source.
    stratified
        DataFrame with columns ``x``, ``y`` and ``color`` (categorical level);
        ``strati.df`` in the R source.
    levels
        Levels of the stratifying variable, in plotting order.
    counts
        Number of cells per level.
    weights
        Weight applied to the density of each level (all ones unless
        ``weighted=True``).
    """

    overall: pd.DataFrame
    stratified: pd.DataFrame
    levels: list[Any]
    counts: dict[Any, int]
    weights: dict[Any, float]


def _as_categorical(values: Any) -> pd.Categorical:
    """R's ``factor()``: keep existing levels, otherwise sorted unique values."""
    if isinstance(values, pd.Series):
        values = values.array
    if isinstance(values, pd.Categorical):
        return values
    return pd.Categorical(values)


def ccposition_density(
    theta: Any,
    color_var: Sequence[Any],
    *,
    bw: float = 30.0,
    weighted: bool = False,
    n: int = 512,
    max_levels: int | None = None,
) -> PositionDensity:
    """Compute von Mises kernel densities of θ, overall and per group.

    This is the numerical part of ``tricycle::plot_ccposition_den`` (Zheng et
    al., 2022), exposed separately so the densities can be reused or plotted
    with other tools. :func:`pycycle.plot_ccposition_den` draws the result.

    Parameters
    ----------
    theta
        Cell cycle position of each cell, in ``[0, 2π]``.
    color_var
        Grouping variable with one value per cell (e.g. sample or stage).
        Cells with a missing value contribute to the overall density only.
    bw
        Concentration parameter of the von Mises kernel; see
        :func:`pycycle.core.vonmises_density`.
    weighted
        Scale the density of each group by its share of (non-missing) cells.
    n
        Number of evaluation points in ``[0, 2π]``.
    max_levels
        If given and the number of groups exceeds it, only the ``max_levels``
        most populous groups are kept (the others are treated as missing).

    Returns
    -------
    PositionDensity
    """
    theta_arr = np.asarray(theta, dtype=np.float64)
    if theta_arr.ndim != 1 or theta_arr.size == 0:
        raise ValueError("theta must be a non-empty 1-D array.")
    if theta_arr.min() < 0 or theta_arr.max() > TWO_PI:
        raise ValueError("theta needs to be between 0 and 2π.")
    groups = _as_categorical(color_var)
    if len(groups) != theta_arr.size:
        raise ValueError("The length of theta and color_var should be the same.")
    groups = groups.remove_unused_categories()

    if max_levels is not None and len(groups.categories) > max_levels:
        warnings.warn(
            f"The number of levels of color_var is greater than {max_levels}. Only the "
            f"{max_levels} levels with most cells will be shown. You can show them all by "
            "supplying enough colors in `palette`.",
            PycycleWarning,
            stacklevel=3,
        )
        counts_all = pd.Series(groups).value_counts(sort=False)
        keep = counts_all.sort_values(ascending=False, kind="stable").index[:max_levels]
        groups = groups.set_categories([c for c in groups.categories if c in set(keep)])

    x, y = vonmises_density(theta_arr, bw=bw, n=n)
    overall = pd.DataFrame({"x": x, "y": y})

    levels = list(groups.categories)
    codes = np.asarray(groups.codes)
    if (codes < 0).any():
        logger.info(
            "Missing values found in color_var. Those cells are considered for the global "
            "density but not for the stratified densities."
        )
    n_valid = int((codes >= 0).sum())
    counts = {lev: int((codes == i).sum()) for i, lev in enumerate(levels)}
    weights = {lev: (counts[lev] / n_valid if weighted else 1.0) for lev in levels}

    frames = []
    for i, lev in enumerate(levels):
        gx, gy = vonmises_density(theta_arr[codes == i], bw=bw, n=n)
        frames.append(pd.DataFrame({"x": gx, "y": gy * weights[lev], "color": lev}))
    stratified = pd.concat(frames, ignore_index=True)
    stratified["color"] = pd.Categorical(stratified["color"], categories=levels)
    return PositionDensity(
        overall=overall, stratified=stratified, levels=levels, counts=counts, weights=weights
    )
