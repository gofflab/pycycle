"""R parity: kernel densities, cyclic palette and circular correlation."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import integrate

import pycycle as pc

pytestmark = pytest.mark.regression

STAGES = ["G1.S", "S", "G2", "G2.M", "M.G1"]


def _check(den, r_ref, name, tol):
    overall = r_ref.table(f"{name}_overall")
    strat = r_ref.table(f"{name}_stratified")
    np.testing.assert_allclose(den.overall["x"], overall["x"], rtol=0, atol=1e-14)
    np.testing.assert_allclose(den.overall["y"], overall["y"], **tol["density"])
    assert den.stratified["color"].astype(str).tolist() == strat["color"].astype(str).tolist()
    np.testing.assert_allclose(den.stratified["x"], strat["x"], rtol=0, atol=1e-14)
    np.testing.assert_allclose(den.stratified["y"], strat["y"], **tol["density"])


def test_density_by_sample(adata_pos, r_ref, tol):
    den = pc.ccposition_density(adata_pos.obs["tricyclePosition"], adata_pos.obs["sample"])
    _check(den, r_ref, "density_sample_bw30", tol)


def test_density_weighted(adata_pos, r_ref, tol):
    den = pc.ccposition_density(
        adata_pos.obs["tricyclePosition"], adata_pos.obs["sample"], bw=10, weighted=True
    )
    _check(den, r_ref, "density_sample_bw10_weighted", tol)


def test_density_by_stage_with_missing(adata_pos, r_ref, tol):
    stage = pd.Categorical(r_ref.table("schwabe_stage")["symbol"], categories=STAGES)
    assert stage.isna().any()
    den = pc.ccposition_density(adata_pos.obs["tricyclePosition"], stage, bw=10)
    _check(den, r_ref, "density_stage_bw10", tol)


def test_density_integrates_to_one(adata_pos, r_ref):
    overall = r_ref.table("density_sample_bw30_overall")
    area = integrate.trapezoid(overall["y"], overall["x"])
    assert area == pytest.approx(1.0, abs=1e-6)


def test_cyclic_palette_identical(r_ref):
    """The 500 legend colours are identical hex strings."""
    expected = r_ref.table("cyclic_palette")
    assert pc.pl.cyclic_colors() == expected["color"].tolist()
    assert pc.pl.cyclic_cmap().N == 500


def test_cyclic_palette_arbitrary_anchors(r_ref):
    expected = r_ref.table("cyclic_palette_alt")
    anchors = ["#000000", "#FF8800", "#13579B", "#FFFFFF", "#010203"]
    assert pc.pl.cyclic_colors(anchors, 97) == expected["color"].tolist()


def test_circular_correlation(r_ref, tol):
    table = r_ref.table("circular_correlation")
    value = pc.circular_correlation(table["x"], table["y"])
    assert value == pytest.approx(r_ref.number("circular_correlation", "value"), abs=1e-12)
