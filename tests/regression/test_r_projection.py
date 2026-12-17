"""R parity: ``project_cycle_space``."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

import pycycle as pc

pytestmark = pytest.mark.regression


def test_default_projection_anndata(adata, r_ref, tol):
    expected = r_ref.matrix("projection_default")
    pc.project_cycle_space(adata)
    assert list(adata.obs_names) == list(expected.index)
    np.testing.assert_allclose(
        adata.obsm["tricycleEmbedding"], expected.to_numpy(), **tol["projection"]
    )


def test_default_projection_uses_all_reference_genes(adata, r_ref):
    pc.project_cycle_space(adata)
    n_genes = r_ref.meta("projection_default", "n_projection_genes")
    assert pc.get_rotation(adata).shape == (n_genes, 2)


def test_rotation_attribute(adata, r_ref):
    """The stored rotation equals R's ``attr(, "rotation")`` bit for bit."""
    expected = r_ref.matrix("projection_default_rotation")
    pc.project_cycle_space(adata)
    rotation = pc.get_rotation(adata)
    assert list(rotation.index) == list(expected.index)
    assert list(rotation.columns) == ["PC1", "PC2"]
    np.testing.assert_array_equal(rotation.to_numpy(), expected.to_numpy())


@pytest.mark.parametrize("container", ["dense", "csr", "csc", "dataframe"])
def test_default_projection_matrix_inputs(adata, r_ref, tol, container):
    expected = r_ref.matrix("projection_default")
    X = adata.X
    genes = list(adata.var_names)
    if container == "dense":
        out = pc.project_cycle_space(X.toarray(), gene_names=genes)
    elif container == "csr":
        out = pc.project_cycle_space(sparse.csr_matrix(X), gene_names=genes)
    elif container == "csc":
        out = pc.project_cycle_space(sparse.csc_matrix(X), gene_names=genes)
    else:
        out = pc.project_cycle_space(
            pd.DataFrame(X.toarray(), index=adata.obs_names, columns=genes)
        )
    assert list(out.columns) == ["PC1", "PC2"]
    np.testing.assert_allclose(out.to_numpy(), expected.to_numpy(), **tol["projection"])


def test_projection_gene_symbols(adata, r_ref, tol):
    expected = r_ref.matrix("projection_symbol")
    out = pc.project_cycle_space(adata.X, gene_names=adata.var["Gene"].tolist(), gene_type="SYMBOL")
    assert out.attrs["rotation"].shape[0] == r_ref.meta("projection_symbol", "n_projection_genes")
    np.testing.assert_allclose(out.to_numpy(), expected.to_numpy(), **tol["projection"])


def test_projection_gene_symbols_from_var_column(adata, r_ref, tol):
    expected = r_ref.matrix("projection_symbol")
    pc.project_cycle_space(adata, gene_names="Gene", gene_type="symbol")
    np.testing.assert_allclose(
        adata.obsm["tricycleEmbedding"], expected.to_numpy(), **tol["projection"]
    )


def test_projection_human_symbols(adata, r_ref, tol):
    expected = r_ref.matrix("projection_human_symbol")
    out = pc.project_cycle_space(
        adata.X,
        gene_names=adata.var["Gene"].str.upper().tolist(),
        gene_type="symbol",
        species="human",
    )
    assert out.attrs["rotation"].shape[0] == r_ref.meta(
        "projection_human_symbol", "n_projection_genes"
    )
    np.testing.assert_allclose(out.to_numpy(), expected.to_numpy(), **tol["projection"])


def test_projection_human_ensembl(adata, r_ref, tol):
    """Human Ensembl IDs are mapped to symbols with the bundled org.Hs.eg.db snapshot."""
    expected = r_ref.matrix("projection_human_ensembl")
    ids = r_ref.table("pseudo_human_ensembl")["gname"].tolist()
    out = pc.project_cycle_space(adata.X, gene_names=ids, species="human")
    assert out.attrs["rotation"].shape[0] == r_ref.meta(
        "projection_human_ensembl", "n_projection_genes"
    )
    np.testing.assert_allclose(out.to_numpy(), expected.to_numpy(), **tol["projection"])


def test_projection_subset_of_cells_and_genes(adata, r_ref, tol):
    """Centring uses only the supplied cells; the projection only the genes found."""
    expected = r_ref.matrix("projection_subset")
    sub = adata[:137, ::2].copy()
    pc.project_cycle_space(sub)
    assert pc.get_rotation(sub).shape[0] == r_ref.meta("projection_subset", "n_projection_genes")
    assert list(sub.obs_names) == list(expected.index)
    np.testing.assert_allclose(
        sub.obsm["tricycleEmbedding"], expected.to_numpy(), **tol["projection"]
    )


def test_projection_custom_reference(adata, r_ref, tol):
    ref = r_ref.matrix("custom_ref")
    expected = r_ref.matrix("projection_custom_ref")
    out = pc.project_cycle_space(adata.X, gene_names=list(adata.var_names), ref=ref)
    assert list(out.columns) == ["D1", "D2", "D3"]
    assert out.attrs["rotation"].shape[0] == r_ref.meta(
        "projection_custom_ref", "n_projection_genes"
    )
    np.testing.assert_allclose(out.to_numpy(), expected.to_numpy(), **tol["projection"])


def test_projection_duplicated_gene_names(adata, r_ref, tol):
    """With duplicated identifiers the first occurrence is used, as in R."""
    names = r_ref.table("duplicated_symbols")["gname"].tolist()
    expected = r_ref.matrix("projection_duplicated_symbols")
    out = pc.project_cycle_space(adata.X, gene_names=names, gene_type="symbol")
    assert out.attrs["rotation"].shape[0] == r_ref.meta(
        "projection_duplicated_symbols", "n_projection_genes"
    )
    np.testing.assert_allclose(out.to_numpy(), expected.to_numpy(), **tol["projection"])
