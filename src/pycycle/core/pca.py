"""Principal component analysis used to learn a new cell cycle reference.

Port of the numerical part of ``run_pca_cc_genes`` from
``R/run_pca_cc_genes.R`` of tricycle (Zheng et al., 2022), which delegates to
``scater::runPCA`` (highly variable gene selection, centring, exact SVD).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy import sparse


@dataclass(frozen=True)
class PCAResult:
    """Result of :func:`pca_top_variable`.

    Attributes
    ----------
    scores
        Principal component scores, ``(n_cells, n_comps)``.
    rotation
        Loadings, ``(n_selected_genes, n_comps)``; rows follow ``gene_index``.
    gene_index
        Column indices (into the input matrix) of the genes used, ordered by
        decreasing variance.
    sdev
        Standard deviation of each component.
    var_explained
        Variance of each component (R attribute ``varExplained``).
    percent_var
        Percentage of the total variance of the selected genes explained by
        each component (R attribute ``percentVar``).
    """

    scores: np.ndarray
    rotation: np.ndarray
    gene_index: np.ndarray
    sdev: np.ndarray
    var_explained: np.ndarray
    percent_var: np.ndarray


def pca_top_variable(X: Any, *, n_top: int = 500, n_comps: int = 20) -> PCAResult:
    """PCA on the ``n_top`` most variable genes, as done by ``scater::runPCA``.

    The genes with the highest sample variance are selected (ties keep the
    original gene order), each gene is mean-centred (not scaled), and an exact
    singular value decomposition is computed.

    Parameters
    ----------
    X
        Log-expression matrix, **cells x genes** (dense or sparse).
    n_top
        Number of most variable genes to use (R: ``ntop``).
    n_comps
        Number of principal components to return (R: ``ncomponents``); capped
        at ``min(n_cells, n_selected_genes)``.

    Returns
    -------
    PCAResult

    Notes
    -----
    The sign of each principal component is arbitrary and may differ between
    LAPACK builds (in R as well as in Python). Flipping PC1 or PC2 of a
    reference shifts or mirrors the inferred θ, so a newly learned reference
    should be oriented against known marker genes before use.
    """
    dense = X.toarray() if sparse.issparse(X) else np.asarray(X)
    dense = np.ascontiguousarray(dense, dtype=np.float64)
    n_cells, n_genes = dense.shape
    if n_cells < 2:
        raise ValueError("At least two cells are required for PCA.")

    variances = dense.var(axis=0, ddof=1)
    # order(rv, decreasing = TRUE): stable for ties
    order = np.argsort(-variances, kind="stable")[: min(int(n_top), n_genes)]
    selected = dense[:, order]
    centred = selected - selected.mean(axis=0, keepdims=True)

    k = min(int(n_comps), *centred.shape)
    u, d, vt = np.linalg.svd(centred, full_matrices=False)
    u, d, vt = u[:, :k], d[:k], vt[:k]
    sdev = d / np.sqrt(n_cells - 1)
    var_explained = sdev**2
    return PCAResult(
        scores=u * d,
        rotation=vt.T.copy(),
        gene_index=order,
        sdev=sdev,
        var_explained=var_explained,
        percent_var=var_explained / variances[order].sum() * 100.0,
    )
