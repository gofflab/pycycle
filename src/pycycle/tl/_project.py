"""``project_cycle_space``: project data into the cell cycle embedding."""

from __future__ import annotations

from collections.abc import Hashable, Mapping, Sequence
from typing import Any

import numpy as np
import pandas as pd
from anndata import AnnData

from .._constants import EMBEDDING_KEY
from .._io import ExpressionLike, get_expression, is_anndata, map_gene_names
from .._logging import logger
from .._validation import check_gene_type, check_species
from ..core.projection import calc_projection, reference_rotation


def _coerce_reference(ref: Any) -> pd.DataFrame:
    if isinstance(ref, pd.DataFrame):
        out = ref
    elif isinstance(ref, pd.Series):
        out = ref.to_frame()
    else:
        raise TypeError(
            "`ref` must be a pandas DataFrame of rotation scores with genes as index "
            "and embedding dimensions as columns."
        )
    if out.shape[1] < 1:
        raise ValueError("`ref` must have at least one column (dimension).")
    return out


def _project(
    X: Any,
    gene_names: Sequence[Hashable],
    *,
    ref: pd.DataFrame | None,
    gene_type: str,
    species: str,
    ensembl_to_symbol: Mapping[Any, Any] | pd.Series | None,
) -> tuple[np.ndarray, pd.DataFrame]:
    """Port of the internal R function ``.project_cycle_space``."""
    gene_type = check_gene_type(gene_type)
    species = check_species(species)
    names = list(gene_names)
    if ref is None:
        logger.info(
            "No custom reference projection matrix provided. The reference learned from "
            "mouse neurosphere data will be used."
        )
        rotation = reference_rotation(gene_type=gene_type, species=species)
        if species == "human" and gene_type == "ensembl":
            logger.info(
                "As the reference data was learned from mouse, human Ensembl IDs are "
                "mapped to gene symbols."
            )
            if ensembl_to_symbol is None:
                from ..datasets import ensembl_to_symbol as bundled_map

                ensembl_to_symbol = bundled_map("human")
            names = map_gene_names(names, ensembl_to_symbol)
    else:
        rotation = _coerce_reference(ref)
    return calc_projection(X, names, rotation)


def project_cycle_space(
    data: ExpressionLike,
    *,
    layer: str | None = None,
    ref: pd.DataFrame | None = None,
    gene_names: str | Sequence[Hashable] | None = None,
    gene_type: str = "ensembl",
    species: str = "mouse",
    ensembl_to_symbol: Mapping[Any, Any] | pd.Series | None = None,
    key_added: str = EMBEDDING_KEY,
    copy: bool = False,
) -> AnnData | pd.DataFrame | None:
    """Project single-cell data into the pre-learned cell cycle embedding.

    Python port of ``tricycle::project_cycle_space`` (Zheng et al., 2022).
    Each cell is projected onto a reference rotation matrix as the weighted
    sum of its per-gene mean-centred log-expression values.

    Parameters
    ----------
    data
        **Log-transformed, library-size-normalised** expression. One of

        * :class:`~anndata.AnnData` (cells x genes);
        * :class:`pandas.DataFrame` with cells as rows and genes as columns;
        * a NumPy array or SciPy sparse matrix (cells x genes) together with
          ``gene_names``.

        Note that this is the transpose of the genes x cells layout used in R.
    layer
        AnnData layer holding the log-expression values. ``None`` uses
        ``adata.X`` (R: ``exprs_values = "logcounts"``).
    ref
        Custom reference rotation matrix: a DataFrame with genes as index and
        embedding dimensions as columns (R: ``ref.m``). Its index must use the
        same identifiers as the data. If omitted, the built-in neurosphere
        reference :func:`pycycle.datasets.neuro_ref` is used.
    gene_names
        Alternative gene identifiers for the data (R: ``gname``): the name of
        a column of ``adata.var``, or a sequence with one entry per gene. By
        default ``adata.var_names`` / the DataFrame columns are used.
    gene_type
        ``"ensembl"`` or ``"symbol"``: the type of the gene identifiers
        (R: ``gname.type``). Ignored when ``ref`` is given.
    species
        ``"mouse"`` or ``"human"``. Ignored when ``ref`` is given.
    ensembl_to_symbol
        Only used for ``species="human"`` with ``gene_type="ensembl"`` and the
        built-in reference: a mapping from human Ensembl IDs to gene symbols
        (R: ``AnnotationDb``). Defaults to the bundled snapshot of
        ``org.Hs.eg.db`` (:func:`pycycle.datasets.ensembl_to_symbol`).
    key_added
        For AnnData input, the ``adata.obsm`` key under which the embedding is
        stored (R: ``name``). The rotation actually used is stored in
        ``adata.uns[key_added]`` and can be retrieved with
        :func:`pycycle.get_rotation`.
    copy
        For AnnData input, return a modified copy instead of updating
        ``data`` in place.

    Returns
    -------
    anndata.AnnData, pandas.DataFrame or None
        * AnnData input: ``None`` (``data`` is updated in place), or the
          modified copy if ``copy=True``.
        * Otherwise: a DataFrame of shape ``(n_cells, n_dimensions)`` whose
          ``attrs["rotation"]`` holds the rotation matrix used (the
          ``"rotation"`` attribute of the R result).

    Notes
    -----
    The projection is the sum of weighted, mean-centred expression of the
    reference genes, so the input must at least be library-size normalised
    and, for the built-in reference, log-transformed.

    The R argument ``altexp`` has no counterpart; pass the relevant AnnData
    (or modality) directly.

    Examples
    --------
    >>> import pycycle as pc
    >>> adata = pc.datasets.neurosphere_example()
    >>> pc.project_cycle_space(adata)
    >>> adata.obsm["tricycleEmbedding"].shape
    (400, 2)
    """
    expr = get_expression(data, layer=layer, gene_names=gene_names)
    projection, rotation = _project(
        expr.X,
        expr.gene_names,
        ref=ref,
        gene_type=gene_type,
        species=species,
        ensembl_to_symbol=ensembl_to_symbol,
    )

    if not is_anndata(data):
        out = pd.DataFrame(projection, index=expr.cell_names, columns=rotation.columns)
        out.attrs["rotation"] = rotation
        return out

    adata: AnnData = data.copy() if copy else data
    adata.obsm[key_added] = projection
    adata.uns[key_added] = {
        "rotation": rotation.to_numpy(dtype=np.float64),
        "genes": np.asarray([str(g) for g in rotation.index], dtype=object),
        "dims": np.asarray([str(c) for c in rotation.columns], dtype=object),
        "params": {
            "reference": "neuroRef" if ref is None else "custom",
            "gene_type": check_gene_type(gene_type),
            "species": check_species(species),
            "layer": "X" if layer is None else str(layer),
        },
    }
    return adata if copy else None


def get_rotation(adata: AnnData, key: str = EMBEDDING_KEY) -> pd.DataFrame:
    """Return the rotation matrix stored alongside an embedding.

    Counterpart of ``attr(reducedDim(sce, key), "rotation")`` in R. Works for
    embeddings created by :func:`project_cycle_space` and
    :func:`run_pca_cc_genes`; the result can be passed as ``ref=`` to project
    other datasets.

    Parameters
    ----------
    adata
        Annotated data matrix.
    key
        Key of the embedding (``"tricycleEmbedding"``, ``"PCA"``, ...).

    Returns
    -------
    pandas.DataFrame
        Genes x dimensions.

    Examples
    --------
    >>> gocc = pc.run_pca_cc_genes(adata)                 # doctest: +SKIP
    >>> new_ref = pc.get_rotation(gocc, "PCA").iloc[:, :2]  # doctest: +SKIP
    """
    if key not in adata.uns or "rotation" not in adata.uns[key]:
        raise KeyError(f"No rotation matrix stored in adata.uns[{key!r}].")
    entry = adata.uns[key]
    return pd.DataFrame(
        np.asarray(entry["rotation"], dtype=np.float64),
        index=pd.Index([str(g) for g in entry["genes"]], dtype=object),
        columns=[str(d) for d in entry["dims"]],
    )
