"""``estimate_cycle_position``: infer the continuous cell cycle position θ."""

from __future__ import annotations

from typing import Any

import numpy as np
from anndata import AnnData

from .._constants import EMBEDDING_KEY, POSITION_KEY
from .._io import ExpressionLike, copy_anndata, is_anndata
from .._logging import logger
from ..core.position import cycle_position
from ._project import project_cycle_space


def estimate_cycle_position(
    data: ExpressionLike,
    *,
    layer: str | None = None,
    embedding_key: str = EMBEDDING_KEY,
    center_pc1: float = 0.0,
    center_pc2: float = 0.0,
    key_added: str = POSITION_KEY,
    copy: bool = False,
    **project_kwargs: Any,
) -> AnnData | np.ndarray | None:
    """Estimate the cell cycle position θ of every cell.

    Python port of ``tricycle::estimate_cycle_position`` (Zheng et al., 2022).
    θ is the polar angle of each cell in the cell cycle embedding, i.e. the
    angle formed by PC1 and PC2 around ``(center_pc1, center_pc2)``. If the
    embedding does not exist yet it is computed first with
    ``pycycle.project_cycle_space``.

    Parameters
    ----------
    data
        ``anndata.AnnData``, or a cells x genes DataFrame / array of
        **log-expression** values (see ``pycycle.project_cycle_space``).
    layer
        AnnData layer with log-expression values, used only if a projection
        has to be computed. ``None`` uses ``adata.X``.
    embedding_key
        ``adata.obsm`` key of the cell cycle embedding (R: ``dimred``). If
        present it is used as is; otherwise the projection is computed and
        stored under this key.
    center_pc1, center_pc2
        Centre of the embedding used to define the angle.
    key_added
        ``adata.obs`` column in which θ is stored.
    copy
        For AnnData input, return a modified copy instead of updating
        ``data`` in place.
    **project_kwargs
        Passed to ``pycycle.project_cycle_space`` when a projection is
        computed (``ref``, ``gene_names``, ``gene_type``, ``species``,
        ``ensembl_to_symbol``).

    Returns
    -------
    anndata.AnnData, numpy.ndarray or None
        * AnnData input: ``None`` (θ is written to ``adata.obs[key_added]``),
          or the modified copy if ``copy=True``.
        * Otherwise: θ as a 1-D array with one value per cell.

    Notes
    -----
    θ lies in ``[0, 2π]``. The position is continuous by design; as a rough
    guide, 0.5π is the start of S phase, π the start of G2/M, 1.5π the middle
    of M phase, and 1.75π-0.25π corresponds to G1/G0.

    Examples
    --------
    >>> import pycycle as pc
    >>> adata = pc.datasets.neurosphere_example()
    >>> pc.estimate_cycle_position(adata)
    >>> bool(adata.obs["tricyclePosition"].between(0, 6.2832).all())
    True
    """
    if not is_anndata(data):
        projection = project_cycle_space(data, layer=layer, **project_kwargs)
        return cycle_position(projection.to_numpy(), center_pc1, center_pc2)  # type: ignore[union-attr]

    adata: AnnData = copy_anndata(data) if copy else data
    if embedding_key not in adata.obsm:
        logger.info(
            "The embedding %r does not exist in adata.obsm; project_cycle_space will be "
            "run to calculate it.",
            embedding_key,
        )
        project_cycle_space(adata, layer=layer, key_added=embedding_key, **project_kwargs)
    adata.obs[key_added] = cycle_position(adata.obsm[embedding_key], center_pc1, center_pc2)
    return adata if copy else None
