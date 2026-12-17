"""Cyclic colour scale for cell cycle position."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from matplotlib.colors import ListedColormap, to_rgb

from .._constants import CYCLIC_PALETTE


def cyclic_colors(hue_colors: Sequence[str] | None = None, hue_n: int = 500) -> list[str]:
    """Return ``hue_n`` hex colours evenly spanning the cyclic palette.

    Reproduces ``grDevices::colorRampPalette(hue.colors)(hue.n)`` exactly:
    piecewise-linear interpolation between the anchor colours in RGB space,
    with each channel truncated to an integer in 0-255.

    Parameters
    ----------
    hue_colors
        Anchor colours; for a cyclic scale the first should look very similar
        to the last. Defaults to the palette chosen by the tricycle authors
        (:data:`pycycle.CYCLIC_PALETTE`).
    hue_n
        Number of colours (R: ``hue.n``).

    Returns
    -------
    list of str
        Upper-case ``#RRGGBB`` strings.
    """
    anchors = list(CYCLIC_PALETTE if hue_colors is None else hue_colors)
    if len(anchors) < 2:
        raise ValueError("At least two anchor colours are required.")
    n = int(hue_n)
    if n < 1:
        raise ValueError("hue_n must be a positive integer.")
    # anchor channels as k/255, exactly as grDevices::colorRamp does
    rgb = np.rint(np.asarray([to_rgb(c) for c in anchors]) * 255.0) / 255.0
    xa = np.linspace(0.0, 1.0, len(anchors))
    x = np.linspace(0.0, 1.0, n)
    # stats::approxfun (C routine approx1), written with the same operations in
    # the same order so that values landing on an integer truncate identically:
    #   y[i] + (y[j] - y[i]) * ((v - x[i]) / (x[j] - x[i]))
    i = np.clip(np.searchsorted(xa, x, side="right") - 1, 0, len(anchors) - 2)
    j = i + 1
    frac = (x - xa[i]) / (xa[j] - xa[i])
    channels = rgb[i] + (rgb[j] - rgb[i]) * frac[:, None]
    channels[x == xa[j]] = rgb[j[x == xa[j]]]
    channels[x == xa[i]] = rgb[i[x == xa[i]]]
    # grDevices::rgb(maxColorValue = 255) coerces to integer, i.e. truncates
    ints = np.clip(channels, 0.0, 1.0) * 255.0
    ints = ints.astype(int)
    return [f"#{r:02X}{g:02X}{b:02X}" for r, g, b in ints]


def cyclic_cmap(hue_colors: Sequence[str] | None = None, hue_n: int = 500) -> ListedColormap:
    """Return the cyclic colormap used to display cell cycle position.

    Because θ wraps around at 2π, it must be shown with a colour scale whose
    two ends coincide. The colormap consists of the ``hue_n`` colours of
    :func:`cyclic_colors`.

    Parameters
    ----------
    hue_colors
        Anchor colours; the first should look very similar to the last.
    hue_n
        Number of discrete colours in the map (R: ``hue.n``).

    Returns
    -------
    matplotlib.colors.ListedColormap
        Map θ with ``vmin=0`` and ``vmax=2 * numpy.pi``.

    Examples
    --------
    >>> import numpy as np, pycycle as pc
    >>> cmap = pc.pl.cyclic_cmap()
    >>> cmap.N
    500
    """
    return ListedColormap(cyclic_colors(hue_colors, hue_n), name="tricycle_cyclic")
