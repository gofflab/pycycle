"""Smoke tests of the plotting functions (non-interactive Agg backend)."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.axes import Axes
from matplotlib.colors import to_hex
from matplotlib.figure import Figure

import pycycle as pc
from pycycle.exceptions import PycycleWarning

pytestmark = pytest.mark.plot


def _render(ax_or_fig):
    fig = ax_or_fig if isinstance(ax_or_fig, Figure) else ax_or_fig.figure
    fig.canvas.draw()


def test_cyclic_cmap_wraps_around():
    cmap = pc.pl.cyclic_cmap()
    assert cmap.N == 500
    first, last = np.array(cmap(0)[:3]), np.array(cmap(499)[:3])
    assert np.abs(first - last).max() < 0.02
    assert to_hex(cmap(0)).upper() == pc.CYCLIC_PALETTE[0]
    assert pc.pl.cyclic_cmap(hue_n=16).N == 16
    with pytest.raises(ValueError):
        pc.pl.cyclic_colors(["#000000"])


def test_plot_emb_circle_scale(adata_pos):
    ax = pc.plot_emb_circle_scale(adata_pos, point_size=3.5, point_alpha=0.9)
    assert isinstance(ax, Axes)
    assert ax.get_title() == "(n=400)"
    assert ax.get_xlabel() == "tricycleEmbedding 1"
    coll = ax.collections[0]
    assert coll.get_offsets().shape == (400, 2)
    np.testing.assert_allclose(coll.get_array(), adata_pos.obs["tricyclePosition"])
    assert coll.get_clim() == (0.0, pytest.approx(2 * np.pi))
    _render(ax)


def test_plot_emb_circle_scale_facets_and_legend(adata_pos):
    axes = pc.plot_emb_circle_scale(adata_pos, facet_by="sample", plot_legend=True)
    assert len(axes) == 3
    assert [a.get_title() for a in axes[1:]] == ["AX1", "AX2"]
    assert axes[1].collections[1].get_offsets().shape == (200, 2)
    _render(axes[0])


def test_plot_emb_circle_scale_other_basis_and_ax(adata_pos):
    adata_pos.obsm["X_umap"] = np.random.default_rng(0).normal(size=(400, 3))
    _, ax = plt.subplots()
    out = pc.plot_emb_circle_scale(adata_pos, dimred="X_umap", dims=(1, 2), ax=ax)
    assert out is ax and ax.get_xlabel() == "umap 2" and ax.get_ylabel() == "umap 3"


def test_plot_emb_circle_scale_validation(adata_pos, adata):
    with pytest.raises(KeyError, match="color_by"):
        pc.plot_emb_circle_scale(adata)
    with pytest.raises(KeyError, match="facet_by"):
        pc.plot_emb_circle_scale(adata_pos, facet_by="nope")
    with pytest.raises(ValueError, match="2 dims"):
        pc.plot_emb_circle_scale(adata_pos, dims=(0, 1, 2))
    with pytest.raises(KeyError, match="not found"):
        pc.plot_emb_circle_scale(adata_pos, dimred="X_nope")
    with pytest.raises(TypeError):
        pc.plot_emb_circle_scale(adata_pos.X)


@pytest.mark.parametrize("add_stage_label", [False, True])
def test_circle_scale_legend(add_stage_label):
    ax = pc.circle_scale_legend(text_size=5, alpha=0.9, add_stage_label=add_stage_label)
    assert ax.name == "polar"
    mesh = ax.collections[0]
    assert mesh.get_array().size == 500
    labels = [t.get_text() for t in ax.texts]
    assert {"0/2π", "0.5π", "π", "1.5π"} <= set(labels)
    assert ("G1/G0" in labels) == add_stage_label
    _render(ax)
    with pytest.raises(ValueError, match="polar"):
        pc.circle_scale_legend(ax=plt.subplots()[1])


@pytest.mark.parametrize("kind", ["linear", "circular"])
@pytest.mark.parametrize("add_rug", [True, False])
def test_plot_ccposition_den(adata_pos, kind, add_rug):
    ax = pc.plot_ccposition_den(
        adata_pos.obs["tricyclePosition"],
        adata_pos.obs["sample"],
        "sample",
        type=kind,
        bw=10,
        add_rug=add_rug,
        fig_title="Kernel density of θ",
    )
    assert ax.get_title() == "Kernel density of θ"
    assert len(ax.lines) == 3  # two samples + marginal
    assert ax.lines[-1].get_linestyle() == "--"
    legend = [t.get_text() for t in ax.get_legend().get_texts()]
    assert legend == ["AX1\nn=200", "AX2\nn=200"]
    assert ax.name == ("polar" if kind == "circular" else "rectilinear")
    _render(ax)


def test_plot_ccposition_den_many_levels_and_palette(adata_pos):
    theta = adata_pos.obs["tricyclePosition"]
    many = np.arange(theta.size) % 10
    with pytest.warns(PycycleWarning, match="greater than 8"):
        ax = pc.plot_ccposition_den(theta, many, "group")
    assert len(ax.lines) == 9
    with pytest.warns(PycycleWarning, match="doesn't match"):
        pc.plot_ccposition_den(theta, many, "group", palette=["red", "blue"])
    ax = pc.plot_ccposition_den(theta, many, "group", palette=[f"C{i}" for i in range(10)])
    assert len(ax.lines) == 11
    with pytest.raises(ValueError, match="type"):
        pc.plot_ccposition_den(theta, many, "group", type="spiral")


def test_fit_periodic_loess_plot(adata_pos):
    y = adata_pos[:, adata_pos.var["Gene"] == "Top2a"].X.toarray().ravel()
    fit = pc.fit_periodic_loess(
        adata_pos.obs["tricyclePosition"],
        y,
        plot=True,
        x_lab="Cell cycle position θ",
        y_lab="log2(Top2a)",
    )
    assert isinstance(fit.fig, Figure)
    ax = fit.fig.axes[0]
    assert ax.get_title() == "(n=400)" and ax.get_ylabel() == "log2(Top2a)"
    assert len(ax.lines) == 1 and len(ax.lines[0].get_xdata()) == 200
    _render(fit.fig)


def test_fit_periodic_loess_plot_with_groups(adata_pos):
    theta = adata_pos.obs["tricyclePosition"]
    y = adata_pos.X[:, 0].toarray().ravel()
    fit = pc.fit_periodic_loess(
        theta, y, plot=True, color_vars=adata_pos.obs["sample"], color_name="sample",
        hue_colors=["#E41A1C", "#377EB8"],
    )  # fmt: skip
    ax = fit.fig.axes[0]
    assert ax.get_legend().get_title().get_text() == "sample"
    with pytest.raises(ValueError, match="Number of colors"):
        pc.fit_periodic_loess(theta, y, plot=True, color_vars=adata_pos.obs["sample"],
                              hue_colors=["red"])  # fmt: skip


def test_diagnose_totalumi_plots_by_default(adata_pos):
    diag = pc.diagnose_totalumi(adata_pos.obs["tricyclePosition"], adata_pos.obs["TotalUMIs"])
    assert isinstance(diag.fig, Figure)
    assert diag.fig.axes[0].get_ylabel() == "log2(totalumis)"
