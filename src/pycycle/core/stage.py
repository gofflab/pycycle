"""Discrete five-stage cell cycle assignment (modified Schwabe method).

Port of ``.CCStage`` from ``R/estimate_Schwabe_stage.R`` of tricycle (Zheng et
al., 2022), which is itself a re-implementation, with small modifications, of
the assignment proposed by Schwabe et al. (2020) in the *Revelio* package.

**This is not the tricycle method** and was not designed by the tricycle
authors; it is included, as in the R package, purely for convenience. If you
use it, cite Schwabe et al. (2020).
"""

from __future__ import annotations

import warnings
from collections.abc import Hashable, Mapping, Sequence
from typing import Any

import numpy as np
import pandas as pd

from .._logging import logger
from ..exceptions import StageAssignmentWarning
from ._matrix import dense_columns, first_occurrence


def _scale_columns(m: np.ndarray) -> np.ndarray:
    """R's ``scale()``: centre each column and divide by its sample SD (n - 1)."""
    centred = m - m.mean(axis=0, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        return centred / centred.std(axis=0, ddof=1, keepdims=True)


def _pearson_with_vector(genes: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Pearson correlation of every column of ``genes`` (cells x genes) with ``v``."""
    gc = genes - genes.mean(axis=0, keepdims=True)
    vc = v - v.mean()
    with np.errstate(invalid="ignore", divide="ignore"):
        return (gc * vc[:, None]).sum(axis=0) / np.sqrt((gc**2).sum(axis=0) * (vc**2).sum())


def schwabe_stage(
    X: Any,
    gene_names: Sequence[Hashable],
    cycle_genes: Mapping[str, Sequence[str]],
    *,
    batch: Sequence[Any] | None = None,
    cor_threshold: float = 0.2,
    tolerance: float = 0.3,
) -> pd.Categorical:
    """Assign each cell to one of the stages in ``cycle_genes``.

    For every batch and stage, marker genes whose expression correlates with
    the stage mean above ``cor_threshold`` are averaged; the resulting scores
    are z-scored across cells and then across stages, and each cell receives
    the stage with the largest z-score. A cell is left unassigned if its two
    best stages are not adjacent in the cycle or their z-scores differ by less
    than ``tolerance``.

    Parameters
    ----------
    X
        Log-expression matrix, **cells x genes** (dense or sparse).
    gene_names
        Gene identifiers of the columns of ``X``, of the same type as the
        genes in ``cycle_genes``. Duplicates resolve to the first occurrence.
    cycle_genes
        Marker genes for each stage, in cell cycle order. The order matters:
        adjacency of stages (cyclically) is derived from it.
    batch
        Optional batch label per cell; stages are assigned within each batch
        separately. Missing values are not allowed.
    cor_threshold
        Minimum correlation between a marker gene and its stage mean
        (R: ``corThres``).
    tolerance
        Minimum difference between the two largest z-scores (R: ``tolerance``).

    Returns
    -------
    pandas.Categorical
        Stage per cell (missing where unassignable), with the categories
        ordered as the keys of ``cycle_genes``.

    Raises
    ------
    ValueError
        If fewer than 30 marker genes are present, if ``batch`` is malformed,
        or if a stage has three or fewer expressed marker genes in a batch.

    Notes
    -----
    One deliberate deviation from R: a marker gene with zero variance within a
    batch (undefined correlation) is treated as failing ``cor_threshold``,
    whereas the R code stops with an error in that situation.
    """
    n_cells = X.shape[0]
    gene_names = list(gene_names)
    if len(gene_names) != X.shape[1]:
        raise ValueError(
            f"gene_names has length {len(gene_names)} but X has {X.shape[1]} columns (genes)."
        )
    stages = list(cycle_genes)
    n_stages = len(stages)

    if batch is None:
        batch_arr = np.ones(n_cells, dtype=np.int64)
    else:
        batch_arr = np.asarray(pd.Series(list(batch), dtype=object))
        if batch_arr.shape[0] != n_cells or pd.isna(batch_arr).any():
            raise ValueError(
                "The length of batch does not equal the number of cells, or batch "
                "contains missing values, which is not allowed."
            )

    index = first_occurrence(gene_names)
    # lapply(cycleGene.l, intersect, rownames(data.m))
    stage_genes = [[g for g in dict.fromkeys(cycle_genes[s]) if g in index] for s in stages]
    # Reduce(union, cycleGene.l)
    all_genes = list(dict.fromkeys(g for genes in stage_genes for g in genes))
    if len(all_genes) < 30:
        raise ValueError(
            "Less than 30 cell cycle genes found. Not enough information to assign the "
            f"{n_stages} stages. Check the gene identifiers and `gene_type`."
        )
    position = {g: i for i, g in enumerate(all_genes)}
    data = dense_columns(X, [index[g] for g in all_genes])  # cells x marker genes

    codes = np.full(n_cells, -1, dtype=np.int64)
    for b in pd.unique(batch_arr):
        idx = np.flatnonzero(batch_arr == b)
        if idx.size < 2:
            raise ValueError(f"Batch {b!r} contains fewer than two cells.")
        dat = data[idx]
        scores = np.empty((idx.size, n_stages), dtype=np.float64)
        for i, stage in enumerate(stages):
            cols = np.asarray([position[g] for g in stage_genes[i]], dtype=np.intp)
            sub = dat[:, cols]
            expressed = sub.sum(axis=0) > 0
            if expressed.sum() <= 3:
                raise ValueError(
                    f"Less than 3 {stage} stage genes expressed in batch {b!r}. "
                    "Consider changing the batch setting."
                )
            sub = sub[:, expressed]
            cor = _pearson_with_vector(sub, sub.mean(axis=1))
            keep = cor > cor_threshold  # NaN compares False
            n_keep = int(keep.sum())
            if n_keep < 3:
                warnings.warn(
                    f"Batch {b!r} phase {stage} too few genes (<3).",
                    StageAssignmentWarning,
                    stacklevel=2,
                )
            logger.info("Batch %s phase %s gene:%d", b, stage, n_keep)
            with np.errstate(invalid="ignore"), warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                scores[:, i] = sub[:, keep].mean(axis=1) if n_keep else np.nan

        # t(scale(t(scale(score)))): z-score across cells, then across stages.
        z = _scale_columns(_scale_columns(scores).T).T
        # order(s, decreasing = TRUE): stable, missing values last.
        order = np.argsort(-z, axis=1, kind="stable")
        eta, eta2 = order[:, 0], order[:, 1]
        rows = np.arange(idx.size)
        gap = np.abs(eta - eta2)
        not_adjacent = (gap > 1) & (gap < n_stages - 1)
        with np.errstate(invalid="ignore"):
            too_close = ~((z[rows, eta] - z[rows, eta2]) >= tolerance)  # NaN -> unassigned
        codes[idx] = np.where(not_adjacent | too_close, -1, eta)

    return pd.Categorical.from_codes(codes, categories=stages)
