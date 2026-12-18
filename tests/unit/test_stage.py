"""Schwabe stage assignment on synthetic data with a known answer."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import pycycle as pc
from pycycle.core.stage import _scale_columns
from pycycle.exceptions import StageAssignmentWarning

STAGES = ["s1", "s2", "s3", "s4", "s5"]


def _synthetic(n_per_stage=40, n_markers=12, seed=0):
    """Cells with one clearly active stage and the following stage weakly active.

    As in a real cell cycle, the runner-up stage is adjacent to the top one;
    the Schwabe rule leaves cells with non-adjacent top-two stages unassigned.
    Returns X, genes, gene list, truth.
    """
    rng = np.random.default_rng(seed)
    n_cells = n_per_stage * len(STAGES)
    truth = np.repeat(np.arange(len(STAGES)), n_per_stage)
    genes, cycle_genes, blocks = [], {}, []
    for i, stage in enumerate(STAGES):
        names = [f"{stage}_g{j}" for j in range(n_markers)]
        cycle_genes[stage] = names
        genes += names
        block = rng.gamma(2.0, 0.15, size=(n_cells, n_markers))
        block[truth == i] += 3.0
        block[truth == (i - 1) % len(STAGES)] += 1.2
        blocks.append(block)
    noise = rng.gamma(2.0, 0.3, size=(n_cells, 20))
    genes += [f"noise{j}" for j in range(20)]
    X = np.hstack([*blocks, noise])
    return X, genes, cycle_genes, truth


def test_recovers_known_stages():
    X, genes, cycle_genes, truth = _synthetic()
    stage = pc.estimate_schwabe_stage(X, gene_names=genes, cycle_genes=cycle_genes)
    assert isinstance(stage, pd.Categorical)
    assert list(stage.categories) == STAGES
    assigned = stage.codes >= 0
    assert assigned.mean() > 0.95
    assert (stage.codes[assigned] == truth[assigned]).all()


def test_gene_order_in_data_is_irrelevant():
    X, genes, cycle_genes, _ = _synthetic()
    perm = np.random.default_rng(1).permutation(len(genes))
    a = pc.estimate_schwabe_stage(X, gene_names=genes, cycle_genes=cycle_genes)
    b = pc.estimate_schwabe_stage(
        X[:, perm], gene_names=[genes[i] for i in perm], cycle_genes=cycle_genes
    )
    assert (a.codes == b.codes).all()


def test_batches_are_independent():
    X, genes, cycle_genes, _ = _synthetic(seed=2)
    order = np.random.default_rng(3).permutation(X.shape[0])
    X = X[order]
    batch = np.where(np.arange(X.shape[0]) % 2 == 0, "a", "b")
    joint = pc.estimate_schwabe_stage(X, gene_names=genes, cycle_genes=cycle_genes, batch=batch)
    for b in ("a", "b"):
        alone = pc.estimate_schwabe_stage(X[batch == b], gene_names=genes, cycle_genes=cycle_genes)
        assert (joint.codes[batch == b] == alone.codes).all()


def test_tolerance_controls_unassigned_fraction():
    X, genes, cycle_genes, _ = _synthetic(seed=4)
    X = X + np.random.default_rng(5).gamma(2.0, 1.5, size=X.shape)  # blur the signal
    loose = pc.estimate_schwabe_stage(X, gene_names=genes, cycle_genes=cycle_genes, tolerance=0.0)
    strict = pc.estimate_schwabe_stage(X, gene_names=genes, cycle_genes=cycle_genes, tolerance=1.0)
    assert (strict.codes < 0).sum() > (loose.codes < 0).sum()


def test_non_adjacent_top_stages_are_unassigned():
    """Top-two stages 1 and 3 are not neighbours on the cycle -> NA; 1 and 5 are."""
    X, genes, cycle_genes, truth = _synthetic(seed=6)
    cell = np.flatnonzero(truth == 0)[0]
    cols3 = [genes.index(g) for g in cycle_genes["s3"]]
    cols5 = [genes.index(g) for g in cycle_genes["s5"]]
    Xa = X.copy()
    Xa[cell, cols3] += 2.4  # second best: s3 (gap of 2 on a 5-cycle)
    Xb = X.copy()
    Xb[cell, cols5] += 2.4  # second best: s5 (cyclically adjacent to s1)
    a = pc.estimate_schwabe_stage(Xa, gene_names=genes, cycle_genes=cycle_genes, tolerance=0.0)
    b = pc.estimate_schwabe_stage(Xb, gene_names=genes, cycle_genes=cycle_genes, tolerance=0.0)
    assert a.codes[cell] == -1
    assert b.codes[cell] == 0


def test_too_few_marker_genes():
    X, genes, cycle_genes, _ = _synthetic(n_markers=5)
    with pytest.raises(ValueError, match="Less than 30"):
        pc.estimate_schwabe_stage(X, gene_names=genes, cycle_genes=cycle_genes)


def test_unexpressed_stage_raises():
    X, genes, cycle_genes, _ = _synthetic()
    cols = [genes.index(g) for g in cycle_genes["s2"]]
    X[:, cols[3:]] = 0.0
    with pytest.raises(ValueError, match="s2 stage genes expressed"):
        pc.estimate_schwabe_stage(X, gene_names=genes, cycle_genes=cycle_genes)


def test_few_correlated_genes_warns():
    X, genes, cycle_genes, _ = _synthetic(seed=7)
    with pytest.warns(StageAssignmentWarning, match="too few genes"):
        pc.estimate_schwabe_stage(
            X, gene_names=genes, cycle_genes=cycle_genes, cor_threshold=0.999999
        )


def test_batch_validation(adata):
    kw = {"gene_names": "Gene", "gene_type": "symbol"}
    with pytest.raises(ValueError, match="batch"):
        pc.estimate_schwabe_stage(adata, batch=["a"] * 3, **kw)
    bad = ["a"] * (adata.n_obs - 1) + [None]
    with pytest.raises(ValueError, match="missing"):
        pc.estimate_schwabe_stage(adata, batch=bad, **kw)
    with pytest.raises(KeyError):
        pc.estimate_schwabe_stage(adata, batch="not_a_column", **kw)
    with pytest.raises(TypeError):
        pc.estimate_schwabe_stage(adata.X, batch="sample", gene_names=adata.var["Gene"].tolist())


def test_mouse_symbols_are_upper_cased(adata):
    """Mouse symbols match the human Revelio list case-insensitively."""
    lower = adata.var["Gene"].str.lower().tolist()
    a = pc.estimate_schwabe_stage(adata.X, gene_names=lower, gene_type="symbol")
    b = pc.estimate_schwabe_stage(adata, gene_names="Gene", gene_type="symbol", copy=True)
    assert (a.codes == b.obs["CCStage"].cat.codes.to_numpy()).all()


def test_ensembl_with_user_mapping(adata):
    mapping = pd.Series(adata.var["Gene"].to_numpy(), index=adata.var_names)
    a = pc.estimate_schwabe_stage(adata, ensembl_to_symbol=mapping, copy=True).obs["CCStage"]
    b = pc.estimate_schwabe_stage(adata, gene_names="Gene", gene_type="symbol", copy=True).obs[
        "CCStage"
    ]
    assert (a.cat.codes == b.cat.codes).all()


def test_scale_columns_matches_definition():
    m = np.random.default_rng(0).normal(size=(7, 3))
    z = _scale_columns(m)
    np.testing.assert_allclose(z.mean(axis=0), 0, atol=1e-15)
    np.testing.assert_allclose(z.std(axis=0, ddof=1), 1, atol=1e-15)
