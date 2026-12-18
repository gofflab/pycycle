"""Every analysis function works directly on an ``AnnData`` object.

The object may hold its matrix in any of the forms AnnData allows (dense,
CSR, CSC, SciPy sparse arrays, single precision), may be a view, may have been
read back from disk, or may be backed by an ``.h5ad`` file. The results must
not depend on the storage.
"""

from __future__ import annotations

import warnings

import anndata as ad
import numpy as np
import pytest
from scipy import sparse

import pycycle as pc


def _dense(a):
    return ad.AnnData(X=a.X.toarray(), obs=a.obs.copy(), var=a.var.copy())


def _csc(a):
    a.X = a.X.tocsc()
    return a


def _sparse_array(a):
    a.X = sparse.csr_array(a.X)
    return a


def _float32(a):
    a.X = a.X.astype(np.float32)
    return a


def _round_trip(a, tmp_path):
    a.write_h5ad(tmp_path / "data.h5ad")
    return ad.read_h5ad(tmp_path / "data.h5ad")


def _backed(a, tmp_path):
    a.write_h5ad(tmp_path / "data.h5ad")
    return ad.read_h5ad(tmp_path / "data.h5ad", backed="r")


VARIANTS = {
    "csr": lambda a, tmp: a,
    "dense": lambda a, tmp: _dense(a),
    "csc": lambda a, tmp: _csc(a),
    "sparse_array": lambda a, tmp: _sparse_array(a),
    "float32": lambda a, tmp: _float32(a),
    "h5ad_round_trip": _round_trip,
    "h5ad_backed": _backed,
}
#: single precision input carries single precision round-off into the result
ATOL = {"float32": 1e-5}


@pytest.fixture(scope="module")
def expected():
    a = pc.datasets.neurosphere_example()
    pc.estimate_cycle_position(a)
    pc.estimate_schwabe_stage(a, batch="sample")
    gocc = pc.run_pca_cc_genes(a)
    return a, gocc


@pytest.fixture(params=list(VARIANTS))
def variant(request, adata, tmp_path):
    obj = VARIANTS[request.param](adata, tmp_path)
    yield request.param, obj
    if obj.isbacked:
        obj.file.close()


def test_position_from_any_anndata(variant, expected):
    name, a = variant
    assert pc.estimate_cycle_position(a) is None
    atol = ATOL.get(name, 1e-12)
    np.testing.assert_allclose(
        a.obsm["tricycleEmbedding"], expected[0].obsm["tricycleEmbedding"], rtol=0, atol=atol
    )
    np.testing.assert_allclose(
        a.obs["tricyclePosition"], expected[0].obs["tricyclePosition"], rtol=0, atol=atol
    )
    assert pc.get_rotation(a).shape == (500, 2)


def test_stage_from_any_anndata(variant, expected):
    _, a = variant
    pc.estimate_schwabe_stage(a, batch="sample")
    assert a.obs["CCStage"].astype(object).fillna("NA").tolist() == (
        expected[0].obs["CCStage"].astype(object).fillna("NA").tolist()
    )


def test_new_reference_from_any_anndata(variant, expected):
    name, a = variant
    gocc = pc.run_pca_cc_genes(a)
    assert list(gocc.var_names) == list(expected[1].var_names)
    mine, theirs = gocc.obsm["PCA"][:, :2], expected[1].obsm["PCA"][:, :2]
    signs = np.sign((mine * theirs).sum(axis=0))
    np.testing.assert_allclose(mine * signs, theirs, rtol=0, atol=ATOL.get(name, 1e-9))


def test_plots_from_any_anndata(variant):
    _, a = variant
    pc.estimate_cycle_position(a)
    assert pc.plot_emb_circle_scale(a) is not None


def test_layer_and_gene_column(adata, expected):
    """Expression in a layer and identifiers in a column of ``var``."""
    adata.X = adata.layers["counts"].copy()  # .X is not what should be used
    adata.var_names = [f"feature{i}" for i in range(adata.n_vars)]
    pc.estimate_cycle_position(adata, layer="logcounts", gene_names="Accession")
    np.testing.assert_array_equal(
        adata.obs["tricyclePosition"], expected[0].obs["tricyclePosition"]
    )


def test_symbols_as_var_names(adata, expected):
    """The usual scanpy layout: gene symbols as ``var_names``."""
    adata.var_names = adata.var["Gene"].astype(str).to_numpy()
    pc.estimate_cycle_position(adata, gene_type="symbol")
    np.testing.assert_array_equal(
        adata.obs["tricyclePosition"], expected[0].obs["tricyclePosition"]
    )


def test_view_is_computed_on_its_own_cells(adata):
    """A view behaves like the corresponding copy; the parent is left untouched."""
    view = adata[adata.obs["sample"] == "AX1"]
    assert view.is_view
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # anndata notes that the view becomes a copy
        pc.estimate_cycle_position(view)
    copy = adata[adata.obs["sample"] == "AX1"].copy()
    pc.estimate_cycle_position(copy)
    np.testing.assert_array_equal(view.obs["tricyclePosition"], copy.obs["tricyclePosition"])
    assert "tricyclePosition" not in adata.obs


def test_copy_leaves_input_untouched(adata):
    out = pc.estimate_cycle_position(adata, copy=True)
    assert "tricyclePosition" in out.obs and "tricyclePosition" not in adata.obs
    assert "tricycleEmbedding" not in adata.obsm


def test_results_survive_h5ad(adata, tmp_path, expected):
    pc.estimate_cycle_position(adata)
    pc.estimate_schwabe_stage(adata)
    adata.write_h5ad(tmp_path / "result.h5ad")
    back = ad.read_h5ad(tmp_path / "result.h5ad")
    np.testing.assert_array_equal(back.obs["tricyclePosition"], adata.obs["tricyclePosition"])
    np.testing.assert_array_equal(
        pc.get_rotation(back).to_numpy(), pc.get_rotation(adata).to_numpy()
    )
    # the stored rotation is usable as a reference again
    again = pc.estimate_cycle_position(back.X, gene_names=back.var_names, ref=pc.get_rotation(back))
    np.testing.assert_allclose(again, back.obs["tricyclePosition"], rtol=0, atol=1e-12)


def test_copy_of_backed_anndata_is_loaded_into_memory(adata, tmp_path, expected):
    adata.write_h5ad(tmp_path / "data.h5ad")
    backed = ad.read_h5ad(tmp_path / "data.h5ad", backed="r")
    try:
        out = pc.estimate_cycle_position(backed, copy=True)
        staged = pc.estimate_schwabe_stage(backed, copy=True)
    finally:
        backed.file.close()
    assert not out.isbacked and not staged.isbacked
    np.testing.assert_allclose(
        out.obs["tricyclePosition"], expected[0].obs["tricyclePosition"], rtol=0, atol=1e-12
    )
    assert "CCStage" in staged.obs
