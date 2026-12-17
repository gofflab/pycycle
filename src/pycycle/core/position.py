"""Cell cycle position θ from a two-dimensional cell cycle embedding.

Port of ``.getTheta`` from ``R/estimate_cycle_position.R`` of tricycle
(Zheng et al., 2022).
"""

from __future__ import annotations

from typing import Any

import numpy as np

from .._constants import TWO_PI


def cycle_position(
    embedding: Any,
    center_pc1: float = 0.0,
    center_pc2: float = 0.0,
) -> np.ndarray:
    """Compute the cell cycle position θ as the polar angle of the embedding.

    Equivalent to R's ``as.numeric(circular::coord2rad(embedding))``, i.e.
    ``atan2(PC2 - center_pc2, PC1 - center_pc1) %% (2 * pi)``.

    Parameters
    ----------
    embedding
        Array-like of shape ``(n_cells, >= 2)``; only the first two columns
        (PC1, PC2) are used.
    center_pc1, center_pc2
        Origin of the embedding around which the angle is measured.

    Returns
    -------
    numpy.ndarray
        θ for each cell, in radians, in ``[0, 2π]``.

    Notes
    -----
    Approximate landmarks given by Zheng et al.: 0.5π is the start of S phase,
    π the start of G2/M, 1.5π the middle of M, and 1.75π-0.25π is G1/G0.
    """
    emb = np.asarray(embedding, dtype=np.float64)
    if emb.ndim != 2 or emb.shape[1] < 2:
        raise ValueError("embedding must be a 2-D array with at least two columns.")
    return np.mod(np.arctan2(emb[:, 1] - center_pc2, emb[:, 0] - center_pc1), TWO_PI)
