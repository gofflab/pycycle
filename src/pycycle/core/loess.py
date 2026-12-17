"""Local regression (loess) and its periodic variant.

:func:`periodic_loess` is a port of the numerical part of
``fit_periodic_loess`` from ``R/fit_periodic_loess.R`` of tricycle (Zheng et
al., 2022).

The fits are computed by :mod:`skmisc.loess` (scikit-misc), which wraps the
same ``lowesd``/``dloess`` Fortran routines of Cleveland, Grosse and Shyu that
underlie ``stats::loess`` in R. With identical settings the two agree to
floating-point round-off (about 1e-14); this is asserted by the regression
tests.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd

from .._constants import TWO_PI


@dataclass(frozen=True)
class LoessFit:
    """A fitted loess curve.

    Attributes
    ----------
    fitted
        Fitted values at the observed ``x``.
    residuals
        ``y - fitted``.
    model
        The underlying :class:`skmisc.loess.loess` object.
    """

    fitted: np.ndarray
    residuals: np.ndarray
    model: Any = field(repr=False)

    def predict(self, x: Any) -> np.ndarray:
        """Evaluate the fitted curve at new ``x`` values (within the fitted range)."""
        newdata = np.ascontiguousarray(np.asarray(x, dtype=np.float64))
        return np.asarray(self.model.predict(newdata).values, dtype=np.float64)


def loess_fit(
    x: Any,
    y: Any,
    *,
    span: float = 0.75,
    degree: int = 2,
    family: str = "gaussian",
    iterations: int = 4,
    **loess_kwargs: Any,
) -> LoessFit:
    """Fit a univariate loess curve with the semantics of R's ``stats::loess``.

    Parameters
    ----------
    x, y
        Predictor and response, 1-D arrays of equal length.
    span
        Smoothing parameter α (fraction of points in each local neighbourhood).
    degree
        Degree of the local polynomials (0, 1 or 2).
    family
        ``"gaussian"`` (least squares) or ``"symmetric"`` (robust
        re-descending M-estimator with Tukey's biweight).
    iterations
        Number of fits performed for ``family="symmetric"``, **with the
        meaning it has in R** (``loess.control(iterations = 4)``): the first
        fit is ordinary least squares and each further fit re-weights the
        observations with Tukey's biweight of the previous residuals.
        Ignored for ``family="gaussian"``. (The underlying C library counts
        only the re-weighted fits; the translation is done here.)
    **loess_kwargs
        Further options understood by :class:`skmisc.loess.loess`; they have
        the same names and defaults as in R (``surface="interpolate"``,
        ``statistics="approximate"``, ``cell=0.2``, ``normalize=True``,
        ``weights=None``, ...).

    Returns
    -------
    LoessFit
    """
    from skmisc.loess import loess  # imported lazily: compiled extension

    x_arr = np.ascontiguousarray(np.asarray(x, dtype=np.float64))
    y_arr = np.ascontiguousarray(np.asarray(y, dtype=np.float64))
    if x_arr.ndim != 1 or y_arr.ndim != 1 or x_arr.shape != y_arr.shape:
        raise ValueError("x and y must be 1-D arrays of the same length.")
    if family not in ("gaussian", "symmetric"):
        raise ValueError("family must be 'gaussian' or 'symmetric'.")
    if int(iterations) < 1:
        raise ValueError("iterations must be at least 1.")
    # R performs `iterations` fits in total; cloess (wrapped by scikit-misc)
    # performs `iterations + 1`. Translate so that results are identical to R.
    robust_passes = int(iterations) - 1 if family == "symmetric" else 0
    model = loess(
        x_arr,
        y_arr,
        span=span,
        degree=degree,
        family=family,
        iterations=robust_passes,
        **loess_kwargs,
    )
    model.fit()
    return LoessFit(
        fitted=np.asarray(model.outputs.fitted_values, dtype=np.float64).copy(),
        residuals=np.asarray(model.outputs.fitted_residuals, dtype=np.float64).copy(),
        model=model,
    )


@dataclass(frozen=True)
class PeriodicLoessFit:
    """Result of :func:`periodic_loess` / :func:`pycycle.fit_periodic_loess`.

    The attributes correspond to the elements of the list returned by the R
    function ``fit_periodic_loess``.

    Attributes
    ----------
    fitted
        Fitted values at each input ``theta`` (R: ``fitted``).
    residual
        ``y - fitted`` (R: ``residual``).
    pred_df
        Prediction on a regular grid: columns ``x`` (θ from 0 to 2π) and ``y``
        (R: ``pred.df``).
    rsquared
        Coefficient of determination, ``1 - RSS / TSS`` (R: ``rsquared``).
    loess
        The fitted loess object on the three-period data (R: ``loess.o``).
    fig
        A :class:`matplotlib.figure.Figure` when plotting was requested,
        otherwise ``None`` (R: ``fig``).
    """

    fitted: np.ndarray
    residual: np.ndarray
    pred_df: pd.DataFrame
    rsquared: float
    loess: LoessFit = field(repr=False)
    fig: Any = field(default=None, repr=False)


def _check_theta(theta: np.ndarray) -> None:
    if theta.ndim != 1 or theta.size == 0:
        raise ValueError("theta must be a non-empty 1-D array.")
    if not (np.nanmin(theta) >= 0 and np.nanmax(theta) <= TWO_PI):
        raise ValueError("theta needs to be between 0 and 2π.")


def periodic_loess(
    theta: Any,
    y: Any,
    *,
    span: float = 0.3,
    length_out: int = 200,
    **loess_kwargs: Any,
) -> PeriodicLoessFit:
    """Fit a loess curve of ``y`` on the circular predictor ``theta``.

    Periodicity is handled exactly as in tricycle: the data are replicated
    over three periods (``theta - 2π``, ``theta``, ``theta + 2π``), an ordinary
    loess is fitted, and only the middle period is returned.

    Parameters
    ----------
    theta
        Cell cycle position of each cell, in ``[0, 2π]``.
    y
        Response (e.g. log-expression of a gene), same length as ``theta``.
    span
        Loess smoothing parameter α applied to the three-period data.
    length_out
        Number of equally spaced θ values in ``[0, 2π]`` at which the fitted
        curve is evaluated for ``pred_df``.
    **loess_kwargs
        Passed to :func:`loess_fit` (e.g. ``degree``, ``family``), mirroring
        the ``...`` argument of the R function.

    Returns
    -------
    PeriodicLoessFit
    """
    theta_arr = np.asarray(theta, dtype=np.float64)
    y_arr = np.asarray(y, dtype=np.float64)
    _check_theta(theta_arr)
    if y_arr.ndim != 1 or y_arr.shape != theta_arr.shape:
        raise ValueError("The length of theta and y should be the same.")

    n = theta_arr.size
    x3 = np.concatenate([theta_arr - TWO_PI, theta_arr, theta_arr + TWO_PI])
    ss_total = float(np.sum((y_arr - y_arr.mean()) ** 2))
    fit = loess_fit(x3, np.tile(y_arr, 3), span=span, **loess_kwargs)

    fitted = fit.fitted[n : 2 * n].copy()
    residual = fit.residuals[n : 2 * n].copy()
    # non-finite (not an exception) for a constant response, as in R
    with np.errstate(divide="ignore", invalid="ignore"):
        rsquared = float(1.0 - np.float64(np.sum(residual**2)) / np.float64(ss_total))

    pred_x = np.linspace(0.0, TWO_PI, int(length_out))
    pred_df = pd.DataFrame({"x": pred_x, "y": fit.predict(pred_x)})
    return PeriodicLoessFit(
        fitted=fitted, residual=residual, pred_df=pred_df, rsquared=rsquared, loess=fit
    )
