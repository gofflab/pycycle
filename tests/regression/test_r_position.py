"""R parity: ``estimate_cycle_position``."""

from __future__ import annotations

import numpy as np
import pytest

import pycycle as pc

pytestmark = pytest.mark.regression


def test_position_default(adata, r_ref, tol):
    expected = r_ref.table("position")
    pc.estimate_cycle_position(adata)
    assert list(adata.obs_names) == expected["cell"].tolist()
    np.testing.assert_allclose(
        adata.obs["tricyclePosition"].to_numpy(),
        expected["tricyclePosition"].to_numpy(),
        **tol["position"],
    )


def test_position_matrix_input(adata, r_ref, tol):
    expected = r_ref.table("position")
    theta = pc.estimate_cycle_position(adata.X, gene_names=list(adata.var_names))
    assert isinstance(theta, np.ndarray)
    np.testing.assert_allclose(theta, expected["tricyclePosition"].to_numpy(), **tol["position"])


def test_position_custom_center(adata, r_ref, tol):
    expected = r_ref.table("position")
    pc.estimate_cycle_position(adata, center_pc1=0.5, center_pc2=-0.3)
    np.testing.assert_allclose(
        adata.obs["tricyclePosition"].to_numpy(), expected["centered"].to_numpy(), **tol["position"]
    )


def test_position_from_r_embedding_is_exact(r_ref):
    """Given R's own embedding, θ agrees to the last few units of round-off."""
    emb = r_ref.matrix("projection_default").to_numpy()
    expected = r_ref.table("position")["tricyclePosition"].to_numpy()
    np.testing.assert_allclose(pc.core.cycle_position(emb), expected, rtol=0, atol=4e-15)


def test_position_new_reference(adata, r_ref):
    """Positions from a reference re-learned with run_pca_cc_genes.

    R's PCA uses a randomly initialised approximate solver, so this compares
    at the accuracy of its two leading components.
    """
    expected = r_ref.table("position_new_reference")["tricyclePosition"].to_numpy()
    r_rot = r_ref.matrix("pca_cc_genes_rotation").iloc[:, :2]
    gocc = pc.run_pca_cc_genes(adata)
    new_ref = pc.get_rotation(gocc, "PCA").iloc[:, :2]
    # orient the (sign-indeterminate) components like the R run
    signs = np.sign((new_ref.to_numpy() * r_rot.loc[new_ref.index].to_numpy()).sum(axis=0))
    pc.estimate_cycle_position(
        adata,
        ref=new_ref * signs,
        embedding_key="tricycleEmbedding2",
        key_added="tricyclePosition2",
    )
    theta = adata.obs["tricyclePosition2"].to_numpy()
    delta = np.angle(np.exp(1j * (theta - expected)))  # wrapped difference
    assert np.abs(delta).max() < 1e-8

    pc.estimate_cycle_position(adata)
    rho = pc.circular_correlation(adata.obs["tricyclePosition"], theta)
    assert rho == pytest.approx(
        r_ref.number("position_new_reference", "circular_correlation"), abs=1e-9
    )
