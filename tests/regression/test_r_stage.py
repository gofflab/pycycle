"""R parity: ``estimate_Schwabe_stage`` (labels must be identical)."""

from __future__ import annotations

import pandas as pd
import pytest

import pycycle as pc

pytestmark = pytest.mark.regression

STAGES = ["G1.S", "S", "G2", "G2.M", "M.G1"]


def _expected(r_ref, column, as_stage_list):
    table = r_ref.table("schwabe_stage", keep_default_na=True)
    if column not in table.columns:
        pytest.skip(f"R reference column {column!r} not available: {r_ref.manifest['skipped']}")
    return as_stage_list(table[column])


def test_stage_levels(r_ref):
    assert r_ref.meta("schwabe_stage", "levels") == STAGES
    assert list(pc.datasets.revelio_gene_list()) == STAGES


def test_stage_symbols(adata, r_ref, as_stage_list):
    stage = pc.estimate_schwabe_stage(
        adata.X, gene_names=adata.var["Gene"].tolist(), gene_type="symbol"
    )
    assert isinstance(stage, pd.Categorical)
    assert list(stage.categories) == STAGES
    assert as_stage_list(stage) == _expected(r_ref, "symbol", as_stage_list)


def test_stage_per_batch(adata, r_ref, as_stage_list):
    pc.estimate_schwabe_stage(adata, batch="sample", gene_names="Gene", gene_type="symbol")
    assert as_stage_list(adata.obs["CCStage"]) == _expected(r_ref, "batch", as_stage_list)


def test_stage_per_batch_vector(adata, r_ref, as_stage_list):
    stage = pc.estimate_schwabe_stage(
        adata.X,
        batch=adata.obs["sample"].tolist(),
        gene_names=adata.var["Gene"].tolist(),
        gene_type="symbol",
    )
    assert as_stage_list(stage) == _expected(r_ref, "batch", as_stage_list)


def test_stage_thresholds(adata, r_ref, as_stage_list):
    pc.estimate_schwabe_stage(
        adata, gene_names="Gene", gene_type="symbol", cor_threshold=0.3, tolerance=0.1
    )
    assert as_stage_list(adata.obs["CCStage"]) == _expected(r_ref, "strict", as_stage_list)


def test_stage_custom_gene_list(adata, r_ref, as_stage_list):
    table = r_ref.table("schwabe_custom_gene_list")
    order = r_ref.meta("schwabe_stage", "custom_levels")
    custom = {s: table.loc[table["stage"] == s, "gene"].tolist() for s in order}
    stage = pc.estimate_schwabe_stage(adata, cycle_genes=custom, copy=True).obs["CCStage"]
    assert list(stage.cat.categories) == order
    assert as_stage_list(stage) == _expected(r_ref, "custom", as_stage_list)


def test_stage_human_symbols(adata, r_ref, as_stage_list):
    stage = pc.estimate_schwabe_stage(
        adata.X,
        gene_names=adata.var["Gene"].str.upper().tolist(),
        gene_type="symbol",
        species="human",
    )
    assert as_stage_list(stage) == _expected(r_ref, "human_symbol", as_stage_list)


def test_stage_mouse_ensembl(adata, r_ref, as_stage_list):
    """The vignette call: Ensembl IDs mapped through the org.Mm.eg.db snapshot."""
    expected = _expected(r_ref, "ensembl", as_stage_list)
    pc.estimate_schwabe_stage(adata, gene_type="ENSEMBL", species="mouse")
    assert as_stage_list(adata.obs["CCStage"]) == expected


def test_stage_human_ensembl(adata, r_ref, as_stage_list):
    expected = _expected(r_ref, "human_ensembl", as_stage_list)
    ids = r_ref.table("pseudo_human_ensembl")["gname"].tolist()
    stage = pc.estimate_schwabe_stage(adata.X, gene_names=ids, species="human")
    assert as_stage_list(stage) == expected
