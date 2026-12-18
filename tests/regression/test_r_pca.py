"""R parity: ``run_pca_cc_genes`` and the underlying PCA.

Two facts shape these tests (see docs/validation.md):

* principal components are defined up to sign, so components are aligned in
  sign with the reference before comparison;
* ``run_pca_cc_genes`` in R delegates to ``scater::runPCA`` whose default
  solver is the approximate, randomly initialised IRLBA. pycycle computes the
  exact SVD. Against R's *exact* solver all components agree to round-off;
  against the default solver the leading components agree to round-off and
  the trailing ones to IRLBA's convergence tolerance.
"""

from __future__ import annotations

import numpy as np
import pytest

import pycycle as pc

pytestmark = pytest.mark.regression


def _align(values: np.ndarray, reference: np.ndarray, basis: tuple[np.ndarray, np.ndarray]):
    """Flip columns of ``values`` so each component correlates positively with R's."""
    mine, theirs = basis
    signs = np.sign((mine * theirs).sum(axis=0))
    assert np.all(signs != 0)
    return values * signs, signs


def _direct(adata):
    return pc.core.pca_top_variable(adata.X[:, :800], n_top=500, n_comps=20)


def test_pca_gene_selection_order(adata, r_ref):
    """The 500 most variable genes, in decreasing-variance order, match scater."""
    rotation = r_ref.matrix("pca_direct_exact_rotation")
    res = _direct(adata)
    assert list(adata.var_names[:800][res.gene_index]) == list(rotation.index)


def test_pca_matches_r_exact_solver(adata, r_ref, tol):
    scores = r_ref.matrix("pca_direct_exact_scores").to_numpy()
    rotation = r_ref.matrix("pca_direct_exact_rotation").to_numpy()
    variance = r_ref.table("pca_direct_exact_variance")
    res = _direct(adata)

    rot, signs = _align(res.rotation, rotation, (res.rotation, rotation))
    np.testing.assert_allclose(rot, rotation, **tol["pca_exact"])
    np.testing.assert_allclose(res.scores * signs, scores, **tol["pca_exact"])
    np.testing.assert_allclose(res.var_explained, variance["varExplained"], **tol["pca_variance"])
    np.testing.assert_allclose(res.percent_var, variance["percentVar"], **tol["pca_variance"])


def test_pca_matches_r_default_solver(adata, r_ref, tol):
    scores = r_ref.matrix("pca_direct_scores").to_numpy()
    rotation = r_ref.matrix("pca_direct_rotation").to_numpy()
    variance = r_ref.table("pca_direct_variance")
    res = _direct(adata)

    rot, signs = _align(res.rotation, rotation, (res.rotation, rotation))
    # the two components that define a tricycle reference
    np.testing.assert_allclose(rot[:, :2], rotation[:, :2], **tol["pca_irlba_leading"])
    np.testing.assert_allclose(
        (res.scores * signs)[:, :2], scores[:, :2], **tol["pca_irlba_leading"]
    )
    np.testing.assert_allclose(rot, rotation, **tol["pca_irlba_all"])
    np.testing.assert_allclose(res.scores * signs, scores, **tol["pca_irlba_all"])
    np.testing.assert_allclose(res.var_explained, variance["varExplained"], **tol["pca_variance"])


@pytest.mark.parametrize(
    ("case", "kwargs"),
    [
        ("pca_cc_genes", {}),
        (
            "pca_cc_genes_symbol",
            {"gene_names": "Gene", "gene_type": "symbol", "n_top": 200, "n_comps": 5},
        ),
    ],
)
def test_run_pca_cc_genes(adata, r_ref, tol, case, kwargs):
    scores = r_ref.matrix(f"{case}_scores")
    rotation = r_ref.matrix(f"{case}_rotation")
    variance = r_ref.table(f"{case}_variance")

    gocc = pc.run_pca_cc_genes(adata, **kwargs)
    assert gocc.n_vars == r_ref.meta(f"{case}_scores", "n_go_genes_found")
    assert list(gocc.obs_names) == list(scores.index)

    rot_df = pc.get_rotation(gocc, "PCA")
    assert list(rot_df.index) == list(rotation.index)
    assert list(rot_df.columns) == list(rotation.columns)

    rot, signs = _align(
        rot_df.to_numpy(), rotation.to_numpy(), (rot_df.to_numpy(), rotation.to_numpy())
    )
    pcs = gocc.obsm["PCA"] * signs
    np.testing.assert_allclose(rot[:, :2], rotation.to_numpy()[:, :2], **tol["pca_irlba_leading"])
    np.testing.assert_allclose(pcs[:, :2], scores.to_numpy()[:, :2], **tol["pca_irlba_leading"])
    np.testing.assert_allclose(rot, rotation.to_numpy(), **tol["pca_irlba_all"])
    np.testing.assert_allclose(pcs, scores.to_numpy(), **tol["pca_irlba_all"])
    np.testing.assert_allclose(
        gocc.uns["PCA"]["variance"], variance["varExplained"], **tol["pca_variance"]
    )
    np.testing.assert_allclose(
        gocc.uns["PCA"]["variance_ratio_percent"], variance["percentVar"], **tol["pca_variance"]
    )


def test_run_pca_cc_genes_gene_subset(adata, r_ref):
    """The GO:0007049 genes retained are exactly those retained by R."""
    expected = r_ref.table("pca_cc_genes_subset")["gene"].tolist()
    gocc = pc.run_pca_cc_genes(adata)
    assert list(gocc.var_names) == expected
