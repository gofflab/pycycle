"""``diagnose_totalumi``: sanity check of θ using library size."""

from __future__ import annotations

import warnings
from dataclasses import dataclass, fields
from typing import Any

import numpy as np

from .._logging import logger
from ..core.loess import PeriodicLoessFit
from ..exceptions import DiagnosticWarning
from ._loess import fit_periodic_loess

_SHIFT_HINT = (
    "It seems that the predicted cell cycle position might not be correct due to a shift of "
    "the embedding center. This could be caused by most cells in the dataset not cycling. "
    "We don't recommend using cell cycle position values in this case."
)


@dataclass(frozen=True)
class TotalUMIDiagnosis(PeriodicLoessFit):
    """Result of :func:`pycycle.diagnose_totalumi`.

    Extends :class:`pycycle.core.PeriodicLoessFit` (the value returned by the
    R function) with the quantities on which the diagnostic is based.

    Attributes
    ----------
    peak
        Maximum of the fitted ``log2(total UMIs + 1)`` for θ in (0.75π, 1.25π),
        around the end of S phase.
    valley
        Minimum of the fitted curve for θ in (1.35π, 1.85π), around M phase.
    difference
        ``peak - valley``; values below 0.4 trigger a warning.
    fraction_s_to_m
        Fraction of cells with θ in (0.5π, 1.8π); values above 0.5 trigger a
        warning.
    passed
        ``True`` if neither warning was triggered.
    """

    peak: float = float("nan")
    valley: float = float("nan")
    difference: float = float("nan")
    fraction_s_to_m: float = float("nan")
    passed: bool = False


def diagnose_totalumi(
    theta: Any,
    totalumis: Any,
    *,
    span: float = 0.3,
    length_out: int = 200,
    plot: bool = True,
    fig_title: str | None = None,
    point_size: float = 2.1,
    point_alpha: float = 0.6,
    line_size: float = 0.8,
    line_alpha: float = 0.8,
    x_lab: str = "θ",
    y_lab: str = "log2(totalumis)",
    ax: Any | None = None,
    **loess_kwargs: Any,
) -> TotalUMIDiagnosis:
    """Diagnose unreliable position estimates in UMI-based datasets.

    Python port of ``tricycle::diagnose_totalumi`` (Zheng et al., 2022). A
    periodic loess of ``log2(totalumis + 1)`` on θ is fitted. Cycling cells
    should have their largest total UMI count at the end of S phase and about
    half of it at M phase; if the fitted curve does not show this, or if more
    than half of the cells fall between 0.5π and 1.8π, most cells are probably
    not cycling and the default embedding centre ``(0, 0)`` may be
    inappropriate. A :class:`pycycle.exceptions.DiagnosticWarning` is issued
    in that case.

    Parameters
    ----------
    theta
        Cell cycle position of each cell, in ``[0, 2π]``.
    totalumis
        Total UMI count of each cell (**not** log-transformed).
    span, length_out, plot, fig_title, point_size, point_alpha, line_size, \
line_alpha, x_lab, y_lab, ax, **loess_kwargs
        As in :func:`pycycle.fit_periodic_loess`. Note that ``plot`` defaults
        to ``True`` here, as in R.

    Returns
    -------
    TotalUMIDiagnosis
        The periodic loess fit plus the diagnostic quantities.
    """
    theta_arr = np.asarray(theta, dtype=np.float64)
    umis = np.asarray(totalumis, dtype=np.float64)
    if theta_arr.shape != umis.shape:
        raise ValueError("The length of theta and totalumis should be the same.")

    fit = fit_periodic_loess(
        theta_arr,
        np.log2(umis + 1.0),
        span=span,
        length_out=length_out,
        plot=plot,
        fig_title=fig_title,
        point_size=point_size,
        point_alpha=point_alpha,
        line_size=line_size,
        line_alpha=line_alpha,
        x_lab=x_lab,
        y_lab=y_lab,
        ax=ax,
        **loess_kwargs,
    )
    x = fit.pred_df["x"].to_numpy()
    y = fit.pred_df["y"].to_numpy()
    peak = float(y[(x > 0.75 * np.pi) & (x < 1.25 * np.pi)].max())
    valley = float(y[(x > 1.35 * np.pi) & (x < 1.85 * np.pi)].min())
    difference = peak - valley
    passed = True
    if difference < 0.4:
        passed = False
        warnings.warn(
            "The difference of predicted log2(total UMIs) between the end of S phase and "
            f"M phase is less than 0.4 ({difference:.2f}). " + _SHIFT_HINT,
            DiagnosticWarning,
            stacklevel=2,
        )
    else:
        logger.info(
            "The difference of predicted log2(total UMIs) between the end of S phase and "
            "M phase is %.2f (within tolerance).",
            difference,
        )

    fraction = float(np.mean((theta_arr > 0.5 * np.pi) & (theta_arr < 1.8 * np.pi)))
    if fraction > 0.5:
        passed = False
        warnings.warn(
            "The percentage of cells in positions between 0.5π and 1.8π is greater than 50%. "
            + _SHIFT_HINT,
            DiagnosticWarning,
            stacklevel=2,
        )

    base = {f.name: getattr(fit, f.name) for f in fields(PeriodicLoessFit)}
    return TotalUMIDiagnosis(
        **base,
        peak=peak,
        valley=valley,
        difference=difference,
        fraction_s_to_m=fraction,
        passed=passed,
    )
