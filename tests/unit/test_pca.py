"""PCA for learning a new reference."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import sparse

import pycycle as pc


@pytest.fixture(scope="module")
def cc_genes():
    """A stand-in cell cycle gene set: the reference genes present in the example."""
    return pc.datasets.neuro_ref()["ensembl"].tolist()


def test_pca_core_properties(logcounts):
    res = pc.core.pca_top_variable(logcounts[:, :600], n_top=300, n_comps=10)
    assert res.scores.shape == (400, 10) and res.rotation.shape == (300, 10)
    np.testing.assert_allclose(res.rotation.T @ res.rotation, np.eye(10), atol=1e-12)
    assert np.all(np.diff(res.sdev) <= 1e-12)
    variances = logcounts[:, :600].var(axis=0, ddof=1)
    assert np.all(np.diff(variances[res.gene_index]) <= 0)  # decreasing variance
    np.testing.assert_allclose(res.scores.var(axis=0, ddof=1), res.var_explained, rtol=1e-10)
    assert res.percent_var.sum() <= 100 + 1e-9


def test_pca_core_sparse_equals_dense(logcounts):
    dense = pc.core.pca_top_variable(logcounts[:, :300], n_top=100, n_comps=5)
    sp = pc.core.pca_top_variable(sparse.csr_matrix(logcounts[:, :300]), n_top=100, n_comps=5)
    np.testing.assert_array_equal(dense.scores, sp.scores)


def test_pca_core_caps_components():
    X = np.random.default_rng(0).normal(size=(6, 4))
    res = pc.core.pca_top_variable(X, n_top=500, n_comps=20)
    assert res.scores.shape == (6, 4)
    with pytest.raises(ValueError):
        pc.core.pca_top_variable(X[:1])


def test_variance_ties_keep_original_order():
    rng = np.random.default_rng(1)
    col = rng.normal(size=50)
    X = np.column_stack([col, col, 2 * col, col])  # columns 0, 1, 3 tie exactly
    res = pc.core.pca_top_variable(X, n_top=3, n_comps=1)
    assert res.gene_index.tolist() == [2, 0, 1]


def test_run_pca_cc_genes_with_custom_gene_set(adata, cc_genes):
    gocc = pc.run_pca_cc_genes(adata, cc_genes=cc_genes, n_top=200, n_comps=8)
    assert gocc is not adata
    assert gocc.n_vars == 500 and gocc.n_obs == 400
    assert gocc.obsm["PCA"].shape == (400, 8)
    rotation = pc.get_rotation(gocc, "PCA")
    assert rotation.shape == (200, 8)
    assert list(rotation.columns) == [f"PC{i}" for i in range(1, 9)]
    assert set(rotation.index) <= set(cc_genes)
    assert "PCA" not in adata.obsm


def test_projecting_with_learned_reference_reproduces_pca(adata, cc_genes):
    """Vignette claim: projecting the data onto its own rotation equals the PCA scores."""
    gocc = pc.run_pca_cc_genes(adata, cc_genes=cc_genes)
    new_ref = pc.get_rotation(gocc, "PCA").iloc[:, :2]
    pc.project_cycle_space(adata, ref=new_ref, key_added="emb2")
    np.testing.assert_allclose(adata.obsm["emb2"], gocc.obsm["PCA"][:, :2], atol=1e-10)


def test_learned_reference_recovers_default_positions(adata, cc_genes):
    """A reference re-learned from the example agrees with neuroRef up to orientation."""
    gocc = pc.run_pca_cc_genes(adata, cc_genes=cc_genes)
    new_ref = pc.get_rotation(gocc, "PCA").iloc[:, :2]
    pc.estimate_cycle_position(adata)
    pc.estimate_cycle_position(adata, ref=new_ref, embedding_key="emb2", key_added="theta2")
    rho = pc.circular_correlation(adata.obs["tricyclePosition"], adata.obs["theta2"])
    assert abs(rho) > 0.9


def test_run_pca_cc_genes_validation(adata, cc_genes):
    with pytest.raises(ValueError, match="Less than 100"):
        pc.run_pca_cc_genes(adata, cc_genes=cc_genes[:50])
    with pytest.raises(TypeError):
        pc.run_pca_cc_genes(adata.X, cc_genes=cc_genes)


def test_run_pca_cc_genes_alternative_names(adata):
    symbols = pc.datasets.neuro_ref()["symbol"].tolist()
    gocc = pc.run_pca_cc_genes(adata, gene_names="Gene", cc_genes=symbols, n_comps=3)
    # rotation is labelled with var_names (as in R), not with the alternative names
    assert pc.get_rotation(gocc, "PCA").index.str.startswith("ENSMUSG").all()
