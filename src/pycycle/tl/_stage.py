"""``estimate_schwabe_stage``: discrete five-stage cell cycle assignment."""

from __future__ import annotations

from collections.abc import Hashable, Mapping, Sequence
from typing import Any

import pandas as pd
from anndata import AnnData

from .._constants import STAGE_KEY
from .._io import ExpressionLike, get_expression, is_anndata, map_gene_names
from .._logging import logger
from .._validation import check_gene_type, check_species
from ..core._matrix import is_missing
from ..core.stage import schwabe_stage


def estimate_schwabe_stage(
    data: ExpressionLike,
    *,
    layer: str | None = None,
    batch: str | Sequence[Any] | None = None,
    cycle_genes: Mapping[str, Sequence[str]] | None = None,
    gene_names: str | Sequence[Hashable] | None = None,
    gene_type: str = "ensembl",
    species: str = "mouse",
    ensembl_to_symbol: Mapping[Any, Any] | pd.Series | None = None,
    cor_threshold: float = 0.2,
    tolerance: float = 0.3,
    key_added: str = STAGE_KEY,
    copy: bool = False,
) -> AnnData | pd.Categorical | None:
    """Assign cells to five discrete cell cycle stages (modified Schwabe method).

    Python port of ``tricycle::estimate_Schwabe_stage``. As the tricycle
    authors stress, **this is not the tricycle method**: it is a
    re-implementation, with a small modification that reduces the number of
    unassigned cells, of the stage assignment of Schwabe et al. (2020), and is
    provided for convenience only. If you use it, please cite Schwabe et al.
    For the tricycle method use :func:`pycycle.estimate_cycle_position`.

    Cells are assigned by comparing z-scores of the mean expression of stage
    marker genes; see :func:`pycycle.core.schwabe_stage` for details.

    Parameters
    ----------
    data
        :class:`~anndata.AnnData`, or a cells x genes DataFrame / array of
        **log-expression** values.
    layer
        AnnData layer with log-expression values. ``None`` uses ``adata.X``.
    batch
        Batch variable (R: ``batch.v``): the name of a column of
        ``adata.obs``, or a sequence with one label per cell. Stages are
        assigned within each batch separately. Missing values are not allowed.
    cycle_genes
        Custom marker genes for each stage, as a mapping from stage name to
        gene identifiers in cell cycle order (R: ``cycleGene.l``). The
        identifiers must be of the same type as those of the data. Defaults to
        :func:`pycycle.datasets.revelio_gene_list` (human gene symbols).
    gene_names
        Alternative gene identifiers for the data (R: ``gname``): a column of
        ``adata.var`` or a sequence with one entry per gene.
    gene_type
        ``"ensembl"`` or ``"symbol"`` (R: ``gname.type``). Ignored when
        ``cycle_genes`` is given.
    species
        ``"mouse"`` or ``"human"``. Ignored when ``cycle_genes`` is given.
    ensembl_to_symbol
        Mapping from Ensembl IDs to gene symbols used when
        ``gene_type="ensembl"`` (R: ``AnnotationDb``). Defaults to the bundled
        snapshot of ``org.Mm.eg.db`` / ``org.Hs.eg.db``.
    cor_threshold
        Marker genes whose correlation with the stage mean is not above this
        value are discarded, per batch and stage (R: ``corThres``).
    tolerance
        A cell is unassigned if its two largest z-scores differ by less than
        this value.
    key_added
        ``adata.obs`` column in which the stage is stored.
    copy
        For AnnData input, return a modified copy instead of updating
        ``data`` in place.

    Returns
    -------
    anndata.AnnData, pandas.Categorical or None
        * AnnData input: ``None`` (stages are written to
          ``adata.obs[key_added]``), or the modified copy if ``copy=True``.
        * Otherwise: a :class:`pandas.Categorical` with one entry per cell.

        Unassignable cells are missing (``NaN``). With the default gene list
        the categories are ``G1.S``, ``S``, ``G2``, ``G2.M``, ``M.G1``.

    References
    ----------
    Schwabe D, et al. *The transcriptome dynamics of single cells during the
    cell cycle.* Mol Syst Biol (2020) 16:e9946. doi:10.15252/msb.20209946

    Zheng SC, et al. *Universal prediction of cell cycle position using
    transfer learning.* Genome Biology (2022) 23:41.
    doi:10.1186/s13059-021-02581-y
    """
    logger.info(
        "This function is a re-implementation of Schwabe et al. 2020. If you want to use "
        "the tricycle method, please run estimate_cycle_position."
    )
    gene_type = check_gene_type(gene_type)
    species = check_species(species)
    expr = get_expression(data, layer=layer, gene_names=gene_names)
    names = list(expr.gene_names)

    if isinstance(batch, str):
        if not is_anndata(data):
            raise TypeError("`batch` can only be a column name for AnnData input.")
        if batch not in data.obs.columns:
            raise KeyError(f"Column {batch!r} not found in adata.obs.")
        batch_values: Sequence[Any] | None = data.obs[batch].tolist()
    else:
        batch_values = batch

    if cycle_genes is None:
        from ..datasets import revelio_gene_list

        if gene_type == "ensembl":
            if ensembl_to_symbol is None:
                from ..datasets import ensembl_to_symbol as bundled_map

                ensembl_to_symbol = bundled_map(species)
            names = map_gene_names(names, ensembl_to_symbol, upper=True)
        elif species == "mouse":
            names = [None if is_missing(n) else str(n).upper() for n in names]
        cycle_genes = revelio_gene_list()

    stage = schwabe_stage(
        expr.X,
        names,
        cycle_genes,
        batch=batch_values,
        cor_threshold=cor_threshold,
        tolerance=tolerance,
    )
    if not is_anndata(data):
        return stage

    adata: AnnData = data.copy() if copy else data
    adata.obs[key_added] = stage
    return adata if copy else None
