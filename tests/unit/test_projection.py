"""project_cycle_space / estimate_cycle_position behaviour."""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd
import pytest

import pycycle as pc


def test_projection_formula(adata):
    """Embedding = (X - column means) @ rotation, restricted to reference genes."""
    ref = pc.datasets.neuro_ref().set_index("ensembl")
    X = adata[:, ref.index].X.toarray()
    manual = (X - X.mean(axis=0)) @ ref[["pc1.rot", "pc2.rot"]].to_numpy()
    pc.project_cycle_space(adata)
    # column order differs (data order vs reference order): only summation order changes
    np.testing.assert_allclose(adata.obsm["tricycleEmbedding"], manual, atol=1e-11)


def test_embedding_is_centred(adata):
    pc.project_cycle_space(adata)
    np.testing.assert_allclose(adata.obsm["tricycleEmbedding"].mean(axis=0), 0, atol=1e-10)


def test_inplace_returns_none_and_copy_returns_new(adata):
    assert pc.project_cycle_space(adata) is None
    fresh = pc.datasets.neurosphere_example()
    out = pc.project_cycle_space(fresh, copy=True)
    assert out is not fresh
    assert "tricycleEmbedding" in out.obsm and "tricycleEmbedding" not in fresh.obsm


def test_key_added_and_layer(adata):
    pc.project_cycle_space(adata, layer="logcounts", key_added="cc")
    assert adata.obsm["cc"].shape == (400, 2)
    assert adata.uns["cc"]["params"]["layer"] == "logcounts"
    assert adata.uns["cc"]["params"]["reference"] == "neuroRef"
    with pytest.raises(KeyError, match="Layer"):
        pc.project_cycle_space(adata, layer="nope")


def test_dataframe_output_carries_labels_and_rotation(adata):
    df = pd.DataFrame(adata.X.toarray(), index=adata.obs_names, columns=adata.var_names)
    out = pc.project_cycle_space(df)
    assert isinstance(out, pd.DataFrame)
    assert list(out.index) == list(adata.obs_names)
    assert out.attrs["rotation"].shape == (500, 2)


def test_gene_type_is_case_insensitive(adata):
    a = pc.project_cycle_space(adata.X, gene_names=list(adata.var_names), gene_type="ENSEMBL")
    b = pc.project_cycle_space(adata.X, gene_names=list(adata.var_names), gene_type="ensembl")
    pd.testing.assert_frame_equal(a, b)


def test_wrong_identifier_type_raises(adata):
    """Mirrors the upstream testthat expectation for gname.type = 'SYMBOL'."""
    with pytest.raises(ValueError, match="None of the reference genes"):
        pc.project_cycle_space(adata, gene_type="symbol")


def test_missing_gene_names_never_match(adata):
    names: list = list(adata.var_names)
    names[0] = None
    names[1] = np.nan
    out = pc.project_cycle_space(adata.X, gene_names=names)
    assert out.shape == (400, 2)


def test_bare_array_requires_gene_names(logcounts):
    with pytest.raises(ValueError, match="gene_names"):
        pc.project_cycle_space(logcounts)
    with pytest.raises(ValueError, match="length"):
        pc.project_cycle_space(logcounts, gene_names=["a", "b"])


def test_layer_rejected_for_non_anndata(logcounts):
    with pytest.raises(ValueError, match="layer"):
        pc.project_cycle_space(logcounts, gene_names=["g"] * logcounts.shape[1], layer="x")


def test_ref_must_be_dataframe(adata):
    with pytest.raises(TypeError, match="DataFrame"):
        pc.project_cycle_space(adata, ref=np.ones((3, 2)))


def test_human_ensembl_with_user_mapping(adata):
    """A user-supplied Ensembl-to-symbol map reproduces the symbol-based result."""
    symbols = adata.var["Gene"].str.upper()
    fake_ids = [f"ENSG{i:011d}" for i in range(adata.n_vars)]
    mapping = dict(zip(fake_ids, symbols, strict=True))
    via_map = pc.project_cycle_space(
        adata.X, gene_names=fake_ids, species="human", ensembl_to_symbol=mapping
    )
    direct = pc.project_cycle_space(
        adata.X, gene_names=symbols.tolist(), species="human", gene_type="symbol"
    )
    np.testing.assert_array_equal(via_map.to_numpy(), direct.to_numpy())


def test_get_rotation_roundtrip_as_reference(adata):
    pc.project_cycle_space(adata)
    rotation = pc.get_rotation(adata)
    again = pc.project_cycle_space(adata.X, gene_names=list(adata.var_names), ref=rotation)
    np.testing.assert_array_equal(again.to_numpy(), adata.obsm["tricycleEmbedding"])
    with pytest.raises(KeyError):
        pc.get_rotation(adata, "missing")


def test_logging_messages(adata, caplog):
    with caplog.at_level(logging.INFO, logger="pycycle"):
        pc.project_cycle_space(adata)
    assert "The number of projection genes found in the new data is 500." in caplog.text


# --------------------------------------------------------------------------- #
# estimate_cycle_position
# --------------------------------------------------------------------------- #
def test_position_known_angles():
    emb = np.array([[1, 0], [0, 1], [-1, 0], [0, -1], [1, 1], [1, -1e-20]], dtype=float)
    theta = pc.core.cycle_position(emb)
    np.testing.assert_allclose(
        theta[:5], [0, np.pi / 2, np.pi, 3 * np.pi / 2, np.pi / 4], atol=1e-15
    )
    assert np.all((theta >= 0) & (theta <= 2 * np.pi))


def test_position_center_shift():
    emb = np.array([[2.0, 1.0]])
    assert pc.core.cycle_position(emb, 1.0, 1.0)[0] == 0.0
    with pytest.raises(ValueError):
        pc.core.cycle_position(np.zeros((3, 1)))


def test_position_range_and_storage(adata):
    assert pc.estimate_cycle_position(adata) is None
    theta = adata.obs["tricyclePosition"]
    assert theta.between(0, 2 * np.pi).all()
    assert "tricycleEmbedding" in adata.obsm


def test_position_reuses_existing_embedding(adata):
    adata.obsm["tricycleEmbedding"] = np.tile([[0.0, 2.0]], (adata.n_obs, 1))
    pc.estimate_cycle_position(adata)
    np.testing.assert_allclose(adata.obs["tricyclePosition"], np.pi / 2)


def test_position_custom_keys_and_copy(adata):
    out = pc.estimate_cycle_position(adata, embedding_key="emb2", key_added="theta2", copy=True)
    assert "theta2" in out.obs and "emb2" in out.obsm
    assert "theta2" not in adata.obs


def test_position_subset_of_cells(adata):
    """Port of the upstream testthat check on arbitrary cell subsets."""
    for n in (100, 257, 400):
        sub = adata[:n].copy()
        pc.estimate_cycle_position(sub)
        assert sub.obs["tricyclePosition"].shape == (n,)
