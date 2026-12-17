"""Circular statistics used by tricycle.

:func:`vonmises_density` reproduces ``circular::density.circular(...,
kernel = "vonmises")`` as called by ``plot_ccposition_den`` in tricycle (Zheng
et al., 2022). :func:`circular_correlation` implements the circular
correlation coefficient recommended in the tricycle vignette for comparing two
sets of cell cycle positions.
"""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy.special import i0e

from .._constants import TWO_PI


def vonmises_density(
    theta: Any,
    bw: float = 30.0,
    *,
    n: int = 512,
    grid: Any | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Kernel density estimate on the circle with a von Mises kernel.

    Parameters
    ----------
    theta
        Angles in radians. Non-finite values are dropped.
    bw
        Smoothing bandwidth: the concentration parameter κ of the von Mises
        kernel (larger means less smoothing). Must be positive.
    n
        Number of equally spaced evaluation points in ``[0, 2π]`` (both end
        points included, as in R) when ``grid`` is not given.
    grid
        Explicit evaluation points (radians). Overrides ``n``.

    Returns
    -------
    x : numpy.ndarray
        Evaluation points.
    y : numpy.ndarray
        Density at each evaluation point. Integrates to one over the circle.
    """
    data = np.asarray(theta, dtype=np.float64).ravel()
    data = data[np.isfinite(data)]
    if data.size == 0:
        raise ValueError("theta contains no finite values.")
    if not np.isfinite(bw) or bw <= 0:
        raise ValueError("bw must be a positive, finite number.")
    if grid is None:
        n = int(n)
        if n <= 0:
            raise ValueError("n must be a positive integer.")
        z = np.linspace(0.0, TWO_PI, n)
    else:
        z = np.asarray(grid, dtype=np.float64).ravel()

    delta = z[:, None] - data[None, :]
    if bw < 1e5:
        # Same expression as circular:::DvonmisesRad to keep round-off aligned:
        #   1 / (2 pi I0e(kappa)) * exp(cos(x - mu) - 1) ^ kappa
        kernel = (1.0 / (TWO_PI * i0e(bw))) * np.exp(np.cos(delta) - 1.0) ** bw
    else:  # degenerate kernel, as in the R implementation
        kernel = np.where(np.mod(delta, TWO_PI) == 0, np.inf, 0.0)
    return z, kernel.sum(axis=1) / data.size


def _circular_mean(x: np.ndarray) -> float:
    return float(np.arctan2(np.sin(x).sum(), np.cos(x).sum()))


def circular_correlation(x: Any, y: Any) -> float:
    """Circular correlation coefficient of Jammalamadaka and SenGupta.

    Pearson correlation is not meaningful for angles because 0 and 2π denote
    the same position. This coefficient is the analogue recommended by the
    tricycle authors for comparing two estimates of cell cycle position (it
    equals ``circular::cor.circular(x, y)`` / ``CircStats::circ.cor(x, y)``).

    Parameters
    ----------
    x, y
        Angles in radians, of equal length.

    Returns
    -------
    float
        A value in ``[-1, 1]``. Note that flipping the sign of one principal
        component of a re-learned reference reverses or shifts θ; compare
        absolute values in that case.

    References
    ----------
    Jammalamadaka SR, SenGupta A. *Topics in Circular Statistics*, Section 8.2.
    World Scientific (2001).
    """
    a = np.asarray(x, dtype=np.float64).ravel()
    b = np.asarray(y, dtype=np.float64).ravel()
    if a.shape != b.shape:
        raise ValueError("x and y must have the same length.")
    keep = np.isfinite(a) & np.isfinite(b)
    a, b = a[keep], b[keep]
    sa = np.sin(a - _circular_mean(a))
    sb = np.sin(b - _circular_mean(b))
    return float(np.sum(sa * sb) / np.sqrt(np.sum(sa**2) * np.sum(sb**2)))
