"""Bundled datasets."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

import pycycle as pc


def test_neuro_ref_structure():
    ref = pc.datasets.neuro_ref()
    assert ref.shape == (500, 5)
    assert list(ref.columns) == ["pc1.rot", "pc2.rot", "ensembl", "symbol", "SYMBOL"]
    assert ref["pc1.rot"].dtype == np.float64
    assert ref["ensembl"].is_unique and ref["symbol"].is_unique and ref["SYMBOL"].is_unique
    assert (ref["symbol"].str.upper() == ref["SYMBOL"]).all()
    assert ref["ensembl"].str.startswith("ENSMUSG").all()
    assert ref.iloc[1]["symbol"] == "Top2a"


def test_neuro_ref_returns_independent_copies():
    ref = pc.datasets.neuro_ref()
    ref.iloc[0, 0] = 99.0
    assert pc.datasets.neuro_ref().iloc[0, 0] != 99.0


def test_revelio_gene_list():
    genes = pc.datasets.revelio_gene_list()
    assert list(genes) == ["G1.S", "S", "G2", "G2.M", "M.G1"]
    assert [len(v) for v in genes.values()] == [147, 162, 182, 216, 148]
    assert all(g == g.upper() or "orf" in g for v in genes.values() for g in v)
    genes["S"].clear()
    assert len(pc.datasets.revelio_gene_list()["S"]) == 162


def test_neurosphere_example(adata):
    assert adata.shape == (400, 1500)
    assert sparse.issparse(adata.X) and adata.X.dtype == np.float64
    assert {k for k in adata.layers if k is not None} == {"logcounts", "counts"}
    assert (adata.layers["logcounts"] != adata.X).nnz == 0
    assert list(adata.obs.columns) == ["TotalUMIs", "sample"]
    assert adata.obs["sample"].value_counts().to_dict() == {"AX1": 200, "AX2": 200}
    assert list(adata.var.columns) == ["Gene", "Accession"]
    assert (adata.var["Accession"] == adata.var_names).all()
    assert adata.obs_names[0] == "AX1_CTACGTCCAAACCCAT"
    assert adata.var_names.is_unique and adata.obs_names.is_unique
    assert adata.X.min() >= 0


def test_neurosphere_example_is_fresh_each_call():
    a = pc.datasets.neurosphere_example()
    a.obs["x"] = 1
    assert "x" not in pc.datasets.neurosphere_example().obs


def test_example_writes_to_h5ad(adata, tmp_path):
    """Results stored by pycycle survive an h5ad round trip."""
    import anndata as ad

    pc.estimate_cycle_position(adata)
    pc.estimate_schwabe_stage(adata, gene_names="Gene", gene_type="symbol")
    path = tmp_path / "example.h5ad"
    adata.write_h5ad(path)
    back = ad.read_h5ad(path)
    np.testing.assert_array_equal(back.obsm["tricycleEmbedding"], adata.obsm["tricycleEmbedding"])
    pd.testing.assert_frame_equal(pc.get_rotation(back), pc.get_rotation(adata))
    assert back.obs["CCStage"].cat.categories.tolist() == ["G1.S", "S", "G2", "G2.M", "M.G1"]


def test_manifest():
    manifest = pc.datasets.data_manifest()
    assert manifest["provenance"]["source"] == "Bioconductor tricycle"
    assert "neuroRef.csv" in manifest["files"]


@pytest.mark.parametrize("bad", ["rat", "", "Mus musculus"])
def test_invalid_species(bad):
    with pytest.raises(ValueError, match="species"):
        pc.datasets.go_cell_cycle_genes(species=bad)


def test_invalid_gene_type():
    with pytest.raises(ValueError, match="gene_type"):
        pc.datasets.go_cell_cycle_genes(gene_type="entrez")


def test_read_csv_exact_round_trips_doubles(tmp_path):
    """Decimal text is converted to the nearest double, whatever the pandas version."""
    from pycycle._io import read_csv_exact

    rng = np.random.default_rng(0)
    values = np.concatenate([rng.standard_normal(2000) * 10.0 ** rng.integers(-8, 8, 2000), [0.1]])
    path = tmp_path / "table.csv"
    lines = ["name,value,count,flag"]
    lines += [f"g{i},{v!r},{i},x" for i, v in enumerate(values.tolist())]
    lines += ["missing,NA,7,y"]
    path.write_text("\n".join(lines) + "\n")

    table = read_csv_exact(path)
    np.testing.assert_array_equal(table["value"].to_numpy()[:-1], values)
    assert np.isnan(table["value"].iloc[-1])
    assert table["count"].dtype == np.int64
    assert table["name"].iloc[0] == "g0"
    with open(path) as fh:
        pd.testing.assert_frame_equal(read_csv_exact(fh, index_col="name"), table.set_index("name"))


@pytest.mark.parametrize("species", ["mouse", "human"])
def test_annotation_snapshots(species):
    prefix = "ENSMUSG" if species == "mouse" else "ENSG"
    ensembl = pc.datasets.go_cell_cycle_genes(species)
    symbols = pc.datasets.go_cell_cycle_genes(species, gene_type="SYMBOL")
    assert len(ensembl) > 1000 and len(set(ensembl)) == len(ensembl)
    assert all(g.startswith(prefix) for g in ensembl)
    assert len(symbols) > 1000 and not any(s.startswith(prefix) for s in symbols)

    mapping = pc.datasets.ensembl_to_symbol(species)
    assert mapping.index.is_unique
    assert all(g.startswith(prefix) for g in mapping.index)
    # every reference gene that the annotation knows is reachable by Ensembl ID
    ref = pc.datasets.neuro_ref()
    assert len(set(mapping.str.upper()) & set(ref["SYMBOL"])) > 450
    # the returned object is a copy
    mapping.iloc[0] = "changed"
    assert pc.datasets.ensembl_to_symbol(species).iloc[0] != "changed"


def test_mouse_snapshot_agrees_with_reference_annotation():
    """The symbols tricycle stored in neuroRef agree with the bundled Ensembl map."""
    ref = pc.datasets.neuro_ref().set_index("ensembl")
    mapping = pc.datasets.ensembl_to_symbol("mouse")
    shared = ref.index.intersection(mapping.index)
    agree = (mapping.loc[shared].str.upper() == ref.loc[shared, "SYMBOL"]).mean()
    assert len(shared) > 450 and agree > 0.95
