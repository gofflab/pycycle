"""Coercion of user input (AnnData, DataFrame, arrays) to the core representation."""

from __future__ import annotations

import io
import os
from collections.abc import Hashable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy import sparse

#: Anything accepted as an expression matrix by the high-level functions.
ExpressionLike = Any


@dataclass(frozen=True)
class Expression:
    """A cells x genes matrix with its axis labels."""

    X: Any
    gene_names: list[Hashable]
    cell_names: pd.Index


def is_anndata(data: Any) -> bool:
    """Return True if ``data`` is an ``anndata.AnnData``."""
    return isinstance(data, AnnData)


def copy_anndata(adata: AnnData) -> AnnData:
    """Return an in-memory copy of ``adata``, also when it is backed by a file.

    ``AnnData.copy`` refuses file-backed objects (and views of them) unless a
    new file name is given; those are loaded into memory instead.
    """
    return adata.to_memory() if adata.isbacked else adata.copy()


def get_expression(
    data: ExpressionLike,
    *,
    layer: str | None = None,
    gene_names: str | Sequence[Hashable] | None = None,
) -> Expression:
    """Extract a cells x genes matrix and its gene/cell labels from ``data``.

    Parameters
    ----------
    data
        ``anndata.AnnData``, ``pandas.DataFrame`` (rows are cells,
        columns are genes), NumPy array or SciPy sparse matrix (cells x genes).
    layer
        For AnnData input, the layer holding log-expression values; ``None``
        (or ``"X"``) uses ``adata.X``.
    gene_names
        Alternative gene identifiers. For AnnData input this may be the name
        of a column of ``adata.var``. Otherwise a sequence with one entry per
        gene. Required for bare arrays.
    """
    if is_anndata(data):
        if layer is None or layer == "X":
            X = data.X
        else:
            if layer not in data.layers:
                raise KeyError(
                    f"Layer {layer!r} not found in adata.layers "
                    f"(available: {list(data.layers.keys())})."
                )
            X = data.layers[layer]
        if X is None:
            raise ValueError("adata.X is empty; specify a `layer` with log-expression values.")
        if isinstance(gene_names, str):
            if gene_names not in data.var.columns:
                raise KeyError(f"Column {gene_names!r} not found in adata.var.")
            names = data.var[gene_names].tolist()
        elif gene_names is None:
            names = data.var_names.tolist()
        else:
            names = list(gene_names)
        cells = pd.Index(data.obs_names)
    elif isinstance(data, pd.DataFrame):
        if layer is not None:
            raise ValueError("`layer` is only meaningful for AnnData input.")
        X = data
        names = data.columns.tolist() if gene_names is None else _as_list(gene_names)
        cells = data.index
    else:
        if layer is not None:
            raise ValueError("`layer` is only meaningful for AnnData input.")
        X = data if sparse.issparse(data) else np.asarray(data)
        if X.ndim != 2:
            raise ValueError("The expression matrix must be two-dimensional (cells x genes).")
        if gene_names is None:
            raise ValueError(
                "`gene_names` is required when the input is a bare array "
                "(one identifier per column/gene)."
            )
        names = _as_list(gene_names)
        cells = pd.RangeIndex(X.shape[0])

    if len(names) != X.shape[1]:
        raise ValueError(
            f"gene_names has length {len(names)} but the data has {X.shape[1]} genes (columns)."
        )
    return Expression(X=X, gene_names=names, cell_names=cells)


def _as_list(values: Any) -> list[Hashable]:
    if isinstance(values, str):
        raise TypeError("`gene_names` must be a sequence of identifiers for non-AnnData input.")
    return list(values)


def map_gene_names(
    names: Sequence[Hashable],
    mapping: Mapping[Any, Any] | pd.Series,
    *,
    upper: bool = False,
) -> list[Hashable]:
    """Translate gene identifiers through ``mapping``; unmapped entries become ``None``.

    Mirrors ``AnnotationDbi::mapIds(..., multiVals = "first")``: if ``mapping``
    is a Series with a duplicated index, the first entry wins.
    """
    if isinstance(mapping, pd.Series):
        mapping = mapping[~mapping.index.duplicated(keep="first")].to_dict()
    out: list[Hashable] = []
    for name in names:
        value = mapping.get(name)
        if value is None or (isinstance(value, float) and np.isnan(value)) or value == "":
            out.append(None)
        else:
            out.append(str(value).upper() if upper else value)
    return out


def _exact_float(text: str) -> float:
    try:
        return float(text)  # correctly rounded, unlike some CSV fast paths
    except ValueError:
        return float("nan")  # missing-value tokens such as "" or "NA"


def read_csv_exact(source: Any, **kwargs: Any) -> pd.DataFrame:
    """Read a CSV file, converting decimal text to the nearest double.

    pandas' default float parser may be off by one unit in the last place, and
    the option that selects an exact parser (``float_precision``) is not
    available in every pandas version. Reproducing R output to round-off needs
    the exact conversion, so floating-point columns are re-parsed here with
    Python's correctly rounded ``float``. Column types are otherwise those
    inferred by ``pandas.read_csv``.

    Parameters
    ----------
    source
        A path or an open text file.
    **kwargs
        Passed to ``pandas.read_csv``.

    Returns
    -------
    pandas.DataFrame
    """
    if isinstance(source, str | os.PathLike):
        with open(source, encoding="utf-8") as fh:
            text = fh.read()
    else:
        text = source.read()
    frame = pd.read_csv(io.StringIO(text), **kwargs)
    raw_kwargs = {**kwargs, "dtype": str, "keep_default_na": False}
    raw = pd.read_csv(io.StringIO(text), **raw_kwargs)
    for column in frame.columns:
        if frame[column].dtype == np.float64:
            frame[column] = np.fromiter(
                (_exact_float(v) for v in raw[column]), dtype=np.float64, count=len(raw)
            )
    return frame
