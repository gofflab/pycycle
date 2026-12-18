"""``run_pca_cc_genes``: learn a new reference from GO cell cycle genes."""

from __future__ import annotations

from collections.abc import Hashable, Iterable, Sequence

import numpy as np
from anndata import AnnData

from .._constants import GO_CELL_CYCLE, PCA_KEY
from .._io import copy_anndata, get_expression, is_anndata
from .._logging import logger
from .._validation import check_gene_type, check_species
from ..core._matrix import is_missing
from ..core.pca import pca_top_variable


def run_pca_cc_genes(
    adata: AnnData,
    *,
    layer: str | None = None,
    gene_names: str | Sequence[Hashable] | None = None,
    gene_type: str = "ensembl",
    species: str = "mouse",
    cc_genes: Iterable[Hashable] | None = None,
    n_top: int = 500,
    n_comps: int = 20,
    key_added: str = PCA_KEY,
) -> AnnData:
    """Run PCA on Gene Ontology cell cycle genes to learn a new reference.

    Python port of ``tricycle::run_pca_cc_genes`` (Zheng et al., 2022). The
    data are subset to the genes annotated to the GO term *cell cycle*
    (GO:0007049), the ``n_top`` most variable of them are mean-centred, and an
    exact PCA is computed (as by ``scater::runPCA`` in R). The first two
    columns of the resulting rotation matrix can serve as a custom reference
    for ``pycycle.project_cycle_space``.

    Parameters
    ----------
    adata
        Annotated data with library-size-normalised **log-expression** values.
    layer
        Layer holding the log-expression values; ``None`` uses ``adata.X``
        (R: ``exprs_values``).
    gene_names
        Alternative gene identifiers (R: ``gname``): a column of ``adata.var``
        or a sequence with one entry per gene.
    gene_type
        ``"ensembl"`` or ``"symbol"`` (R: ``gname.type``).
    species
        ``"mouse"`` or ``"human"``.
    cc_genes
        Custom cell cycle gene set replacing the GO list. By default the
        bundled snapshot ``pycycle.datasets.go_cell_cycle_genes`` of
        ``org.Mm.eg.db`` / ``org.Hs.eg.db`` is used (R: ``AnnotationDb``).
    n_top
        Number of most variable cell cycle genes used for PCA (R: ``ntop``).
    n_comps
        Number of principal components (R: ``ncomponents``).
    key_added
        Key under which the PCA is stored (R: ``name``).

    Returns
    -------
    anndata.AnnData
        A **new** object restricted to the cell cycle genes found in the
        data, with

        ``obsm[key_added]``
            Principal component scores, ``(n_cells, n_comps)``.
        ``uns[key_added]``
            ``rotation`` (genes x components), ``genes``, ``dims``,
            ``variance`` (R: ``varExplained``) and ``variance_ratio_percent``
            (R: ``percentVar``). Use ``pycycle.get_rotation`` to obtain
            the rotation as a DataFrame.

    Notes
    -----
    The signs of principal components are not determined (in R or Python).
    If PC1 or PC2 of a re-learned reference is flipped, θ is mirrored or
    shifted by π relative to the default reference; compare positions with
    ``pycycle.core.circular_correlation`` and orient the reference using
    known marker genes.

    Batch-corrected references (the Seurat-based workflow sketched in the R
    vignette) are outside the scope of this function.

    Examples
    --------
    >>> import pycycle as pc
    >>> adata = pc.datasets.neurosphere_example()
    >>> gocc = pc.run_pca_cc_genes(adata)                    # doctest: +SKIP
    >>> new_ref = pc.get_rotation(gocc, "PCA").iloc[:, :2]   # doctest: +SKIP
    >>> pc.estimate_cycle_position(                          # doctest: +SKIP
    ...     adata, ref=new_ref, embedding_key="tricycleEmbedding2",
    ...     key_added="tricyclePosition2")
    """
    if not is_anndata(adata):
        raise TypeError("run_pca_cc_genes requires an AnnData object.")
    gene_type = check_gene_type(gene_type)
    species = check_species(species)
    expr = get_expression(adata, layer=layer, gene_names=gene_names)

    if cc_genes is None:
        from ..datasets import go_cell_cycle_genes

        cc_set: set[Hashable] = set(go_cell_cycle_genes(species=species, gene_type=gene_type))
        source = f"Gene Ontology cell cycle ({GO_CELL_CYCLE})"
    else:
        cc_set = {g for g in cc_genes if not is_missing(g)}
        source = "custom cell cycle"

    gene_idx = np.asarray(
        [i for i, g in enumerate(expr.gene_names) if not is_missing(g) and g in cc_set],
        dtype=np.intp,
    )
    if gene_idx.size < 100:
        raise ValueError(
            f"Less than 100 {source} genes found in your data. "
            "Check your data or the `gene_names` / `gene_type` input."
        )
    logger.info("%d out of %d %s genes found in your data.", gene_idx.size, len(cc_set), source)

    sub = copy_anndata(adata[:, gene_idx])
    X = get_expression(sub, layer=layer).X
    result = pca_top_variable(X, n_top=n_top, n_comps=n_comps)

    # As in R, the rotation is labelled with the feature names of the object
    # (not with the alternative ``gene_names``).
    names = sub.var_names[result.gene_index]
    sub.obsm[key_added] = result.scores
    sub.uns[key_added] = {
        "rotation": result.rotation,
        "genes": np.asarray([str(g) for g in names], dtype=object),
        "dims": np.asarray([f"PC{i + 1}" for i in range(result.scores.shape[1])], dtype=object),
        "variance": result.var_explained,
        "variance_ratio_percent": result.percent_var,
        "params": {
            "n_top": int(n_top),
            "n_comps": int(n_comps),
            "gene_type": gene_type,
            "species": species,
            "layer": "X" if layer is None else str(layer),
        },
    }
    return sub
