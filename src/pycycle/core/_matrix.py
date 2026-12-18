"""Small matrix helpers shared by the core algorithms."""

from __future__ import annotations

from collections.abc import Hashable, Iterable, Sequence
from typing import Any

import numpy as np
import pandas as pd
from scipy import sparse


def is_missing(value: Any) -> bool:
    """Return True for ``None`` / ``NaN`` / ``pd.NA`` gene names."""
    if value is None:
        return True
    try:
        return bool(pd.isna(value))
    except (TypeError, ValueError):
        return False


def first_occurrence(names: Iterable[Hashable]) -> dict[Hashable, int]:
    """Map each distinct, non-missing name to the index of its first occurrence.

    R resolves duplicated row names by taking the first match
    (``data.m[genes, ]``); this helper reproduces that rule.
    """
    index: dict[Hashable, int] = {}
    for i, name in enumerate(names):
        if is_missing(name):
            continue
        if name not in index:
            index[name] = i
    return index


def dense_columns(X: Any, columns: Sequence[int]) -> np.ndarray:
    """Return ``X[:, columns]`` as a dense, C-contiguous float64 array.

    Accepts NumPy arrays, SciPy sparse matrices/arrays and anything else that
    supports NumPy-style column indexing (e.g. backed AnnData matrices).
    """
    cols = np.asarray(columns, dtype=np.intp)
    if sparse.issparse(X):
        sub = X.tocsc()[:, cols] if X.format not in ("csc", "csr") else X[:, cols]
        return np.ascontiguousarray(sub.toarray(), dtype=np.float64)
    if isinstance(X, pd.DataFrame):
        return np.ascontiguousarray(X.iloc[:, cols].to_numpy(dtype=np.float64))
    sub = X[:, cols]
    if sparse.issparse(sub):
        sub = sub.toarray()
    return np.ascontiguousarray(np.asarray(sub, dtype=np.float64))
