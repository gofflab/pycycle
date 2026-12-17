"""Projection of expression data into the cell cycle embedding.

Port of ``.project_cycle_space``, ``.calProjection`` and ``.getRotation`` from
``R/project_cycle_space.R`` of tricycle (Zheng et al., 2022).
"""

from __future__ import annotations

from collections.abc import Hashable, Sequence
from typing import Any

import numpy as np
import pandas as pd

from .._logging import logger
from .._validation import check_gene_type, check_species
from ._matrix import dense_columns, first_occurrence


def reference_rotation(gene_type: str = "ensembl", species: str = "mouse") -> pd.DataFrame:
    """Return the default (neurosphere) rotation matrix keyed by the requested gene IDs.

    Port of the internal R function ``.getRotation``.

    Parameters
    ----------
    gene_type
        ``"ensembl"`` or ``"symbol"``: the identifier type of the data to be
        projected. Ignored for ``species="human"``, where genes are always
        matched on upper-cased symbols because the reference was learned from
        mouse data.
    species
        ``"mouse"`` or ``"human"``.

    Returns
    -------
    pandas.DataFrame
        500 genes x 2 dimensions (``PC1``, ``PC2``), indexed by mouse Ensembl
        ID, mouse symbol, or upper-cased symbol (human).
    """
    from ..datasets import neuro_ref

    gene_type = check_gene_type(gene_type)
    species = check_species(species)
    ref = neuro_ref()
    index = ref["SYMBOL"] if species == "human" else ref[gene_type]
    return pd.DataFrame(
        ref[["pc1.rot", "pc2.rot"]].to_numpy(dtype=np.float64),
        index=pd.Index(index.to_numpy(), dtype=object),
        columns=["PC1", "PC2"],
    )


def calc_projection(
    X: Any,
    gene_names: Sequence[Hashable],
    rotation: pd.DataFrame,
) -> tuple[np.ndarray, pd.DataFrame]:
    """Project cells onto a rotation matrix after per-gene mean-centring.

    Port of the internal R function ``.calProjection``::

        genes <- intersect(rownames(data.m), rownames(rotation.m))
        scale(t(data.m[genes, ]), center = TRUE, scale = FALSE) %*% rotation.m[genes, ]

    Parameters
    ----------
    X
        Log-expression matrix, **cells x genes** (dense or sparse).
    gene_names
        Gene identifiers of the columns of ``X``. Missing values are allowed
        and never match. If an identifier is duplicated, its first occurrence
        is used, as in R.
    rotation
        Reference rotation matrix, genes x dimensions, indexed by the same
        kind of identifier as ``gene_names``.

    Returns
    -------
    projection : numpy.ndarray
        Embedding of shape ``(n_cells, n_dimensions)``.
    rotation_used : pandas.DataFrame
        The rows of ``rotation`` actually used, in projection order (the
        ``"rotation"`` attribute of the R result).

    Raises
    ------
    ValueError
        If no gene of ``rotation`` is found in ``gene_names``.
    """
    gene_names = list(gene_names)
    n_genes = X.shape[1]
    if len(gene_names) != n_genes:
        raise ValueError(
            f"gene_names has length {len(gene_names)} but X has {n_genes} columns (genes)."
        )

    data_index = first_occurrence(gene_names)
    ref_index = first_occurrence(rotation.index)
    # intersect(): order of first appearance in the data, without duplicates.
    genes = [g for g in data_index if g in ref_index]
    if not genes:
        raise ValueError(
            "None of the reference genes were found in the new data. This is usually caused "
            "by a mismatch between the gene identifiers of the data and `gene_type` "
            "(e.g. gene symbols supplied with gene_type='ensembl', or versioned Ensembl IDs)."
        )
    logger.info("The number of projection genes found in the new data is %d.", len(genes))

    rot = rotation.iloc[[ref_index[g] for g in genes]]
    rot_values = np.ascontiguousarray(rot.to_numpy(dtype=np.float64))
    data = dense_columns(X, [data_index[g] for g in genes])
    # scale(center = TRUE) centres with colMeans(na.rm = TRUE)
    centred = data - np.nanmean(data, axis=0, keepdims=True)
    projection = centred @ rot_values
    return projection, rot.copy()
