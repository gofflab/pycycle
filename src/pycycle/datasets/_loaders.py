"""Loaders for the data files bundled with pycycle."""

from __future__ import annotations

import json
from functools import cache
from importlib import resources
from typing import Any

import pandas as pd
from anndata import AnnData
from scipy import sparse

from .._io import read_csv_exact
from .._validation import check_gene_type, check_species


def _data(*parts: str) -> Any:
    return resources.files("pycycle.datasets").joinpath("data", *parts)


@cache
def _neuro_ref() -> pd.DataFrame:
    with _data("neuroRef.csv").open("r", encoding="utf-8") as fh:
        ref = read_csv_exact(
            fh, index_col="id", dtype={"ensembl": str, "symbol": str, "SYMBOL": str}
        )
    ref.index.name = None
    return ref


def neuro_ref() -> pd.DataFrame:
    """Return the pre-learned neurosphere cell cycle reference (``neuroRef``).

    This is the default reference projection matrix of tricycle, learned by
    Zheng et al. (2022) from the mouse neurosphere dataset. It is used
    automatically by :func:`pycycle.project_cycle_space` when no custom
    reference is supplied, so most users never need to call this function.

    Returns
    -------
    pandas.DataFrame
        500 genes (rows) by 5 columns:

        ``pc1.rot``, ``pc2.rot``
            Rotation scores (loadings) of the first two principal components.
        ``ensembl``
            Mouse Ensembl gene ID (unversioned).
        ``symbol``
            Mouse gene symbol.
        ``SYMBOL``
            Upper-cased ``symbol``; used to match human gene symbols.

        The index holds the versioned Ensembl IDs used as row names in R.

    References
    ----------
    Zheng SC, et al. *Universal prediction of cell cycle position using transfer
    learning.* Genome Biology (2022) 23:41. doi:10.1186/s13059-021-02581-y
    """
    return _neuro_ref().copy()


@cache
def _revelio_gene_list() -> dict[str, tuple[str, ...]]:
    with _data("RevelioGeneList.json").open("r", encoding="utf-8") as fh:
        raw = json.load(fh)
    return {stage: tuple(genes) for stage, genes in raw.items()}


def revelio_gene_list() -> dict[str, list[str]]:
    """Return the five-stage cell cycle marker gene list (``RevelioGeneList``).

    The list comes from the *Revelio* package (Schwabe et al., 2020) and
    originates from Whitfield et al. (2002). Genes are **human gene symbols**.

    Returns
    -------
    dict of str to list of str
        Marker genes keyed by stage, in cell cycle order:
        ``"G1.S"``, ``"S"``, ``"G2"``, ``"G2.M"``, ``"M.G1"``.

    References
    ----------
    Whitfield ML, et al. *Identification of genes periodically expressed in the
    human cell cycle and their expression in tumors.* Mol Biol Cell (2002)
    13:1977-2000. doi:10.1091/mbc.02-02-0030

    Schwabe D, et al. *The transcriptome dynamics of single cells during the
    cell cycle.* Mol Syst Biol (2020) 16:e9946. doi:10.15252/msb.20209946
    """
    return {stage: list(genes) for stage, genes in _revelio_gene_list().items()}


def _load_npz(*parts: str) -> sparse.csr_matrix:
    with _data(*parts).open("rb") as fh:
        return sparse.load_npz(fh).tocsr()


def neurosphere_example() -> AnnData:
    """Return the example mouse neurosphere dataset (``neurosphere_example``).

    A subset of the mouse neurosphere scRNA-seq data of Zheng et al. (2022):
    200 randomly sampled cells from each of samples AX1 and AX2, and 1,500
    genes (all GO cell cycle genes, the Revelio marker genes, and 573 random
    genes).

    Returns
    -------
    anndata.AnnData
        400 cells by 1,500 genes.

        ``X``
            Library-size-normalised log-expression (the ``logcounts`` assay of
            the R object), as a float64 CSR matrix.
        ``layers["logcounts"]``
            The same matrix as ``X`` (shared memory), so that code translated
            from R that asks for the ``logcounts`` assay keeps working.
        ``layers["counts"]``
            The ``counts`` assay of the R object.
        ``obs``
            ``TotalUMIs`` (float) and ``sample`` (categorical: AX1, AX2).
        ``var``
            ``Gene`` (mouse gene symbol) and ``Accession`` (Ensembl ID).
            ``var_names`` are Ensembl IDs.

    Notes
    -----
    A new object is built on every call, so it is safe to modify in place.
    """
    with _data("neurosphere_example", "obs.csv").open("r", encoding="utf-8") as fh:
        obs = read_csv_exact(fh, index_col="cell")
    with _data("neurosphere_example", "var.csv").open("r", encoding="utf-8") as fh:
        var = pd.read_csv(fh, index_col="gene_id", dtype=str)
    obs.index.name = None
    var.index.name = None
    obs["sample"] = pd.Categorical(obs["sample"].astype(str))
    obs.index = obs.index.astype(str)
    var.index = var.index.astype(str)

    logcounts = _load_npz("neurosphere_example", "logcounts.npz")
    counts = _load_npz("neurosphere_example", "counts.npz")
    adata = AnnData(X=logcounts, obs=obs, var=var)
    adata.layers["logcounts"] = adata.X
    adata.layers["counts"] = counts
    return adata


# --------------------------------------------------------------------------- #
# Annotation snapshots (derived from org.Mm.eg.db / org.Hs.eg.db)
# --------------------------------------------------------------------------- #
def _annotation_file(name: str) -> Any:
    path = _data("annotation", name)
    if not path.is_file():
        raise FileNotFoundError(
            f"The bundled annotation snapshot '{name}' is not available in this "
            "installation of pycycle. Supply the annotation explicitly instead "
            "(e.g. the `cc_genes=` or `ensembl_to_symbol=` argument)."
        )
    return path


@cache
def _go_cell_cycle_table(species: str) -> pd.DataFrame:
    with _annotation_file(f"go_cell_cycle_{species}.csv").open("r", encoding="utf-8") as fh:
        return pd.read_csv(fh, dtype=str, keep_default_na=False)


def go_cell_cycle_genes(species: str = "mouse", gene_type: str = "ensembl") -> list[str]:
    """Return the Gene Ontology *cell cycle* (GO:0007049) gene set.

    This is a frozen snapshot of what the R implementation obtains at run time
    from ``AnnotationDbi::select(org.Mm.eg.db, keytype = "GOALL",
    keys = "GO:0007049", columns = gene_type)`` (or ``org.Hs.eg.db`` for
    human). The annotation release is recorded in :func:`data_manifest`.

    Parameters
    ----------
    species
        ``"mouse"`` or ``"human"``.
    gene_type
        ``"ensembl"`` for Ensembl gene IDs or ``"symbol"`` for gene symbols.

    Returns
    -------
    list of str
        Unique gene identifiers annotated to GO:0007049 or any of its
        descendants.
    """
    species = check_species(species)
    gene_type = check_gene_type(gene_type)
    table = _go_cell_cycle_table(species)
    values = table[gene_type.upper()]
    values = values[values != ""]
    return list(pd.unique(values))


@cache
def _ensembl_to_symbol(species: str) -> pd.Series:
    with _annotation_file(f"ensembl_symbol_{species}.csv").open("r", encoding="utf-8") as fh:
        table = pd.read_csv(fh, dtype=str, keep_default_na=False)
    return pd.Series(table["SYMBOL"].to_numpy(), index=table["ENSEMBL"].to_numpy(), name="SYMBOL")


def ensembl_to_symbol(species: str = "mouse") -> pd.Series:
    """Return the bundled Ensembl gene ID to gene symbol map.

    A frozen snapshot of ``AnnotationDbi::mapIds(org.*.eg.db, keys, "SYMBOL",
    "ENSEMBL", multiVals = "first")``. To keep the package small the snapshot
    is restricted to the genes pycycle can ever use, namely those whose symbol
    appears in :func:`neuro_ref` or :func:`revelio_gene_list`; this restriction
    cannot change any result (see the *Bundled data* page of the documentation).

    Parameters
    ----------
    species
        ``"mouse"`` or ``"human"``.

    Returns
    -------
    pandas.Series
        Gene symbols indexed by (unversioned) Ensembl gene ID.
    """
    return _ensembl_to_symbol(check_species(species)).copy()


def data_manifest() -> dict[str, Any]:
    """Return provenance and SHA-256 digests of the bundled data files.

    Returns
    -------
    dict
        ``{"provenance": {...}, "files": {relative_path: sha256, ...}}``. The
        ``provenance`` entry records the tricycle, R and annotation package
        versions the files were exported from.
    """
    with _data("MANIFEST.json").open("r", encoding="utf-8") as fh:
        manifest: dict[str, Any] = json.load(fh)
    return manifest
