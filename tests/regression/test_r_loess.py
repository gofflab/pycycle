"""R parity: ``fit_periodic_loess`` and ``diagnose_totalumi``."""

from __future__ import annotations

import warnings

import numpy as np
import pytest

import pycycle as pc
from pycycle.exceptions import DiagnosticWarning

pytestmark = pytest.mark.regression

VARIANTS = {
    "top2a_default": {},
    "top2a_span05_len50": {"span": 0.5, "length_out": 50},
    "top2a_degree1": {"degree": 1},
    "top2a_symmetric": {"family": "symmetric"},
    "top2a_symmetric_iter2": {"family": "symmetric", "iterations": 2},
    "gene1_default": {},
}


@pytest.mark.parametrize("variant", list(VARIANTS))
def test_periodic_loess(variant, theta, r_ref, tol):
    fit_ref = r_ref.table(f"loess_{variant}_fit")
    pred_ref = r_ref.table(f"loess_{variant}_pred")
    fit = pc.fit_periodic_loess(theta, fit_ref["y"].to_numpy(), **VARIANTS[variant])

    np.testing.assert_allclose(fit.fitted, fit_ref["fitted"].to_numpy(), **tol["loess"])
    np.testing.assert_allclose(fit.residual, fit_ref["residual"].to_numpy(), **tol["loess"])
    assert fit.pred_df.shape == pred_ref.shape
    np.testing.assert_allclose(fit.pred_df["x"], pred_ref["x"], rtol=0, atol=1e-14)
    np.testing.assert_allclose(fit.pred_df["y"], pred_ref["y"], **tol["loess"])
    assert fit.rsquared == pytest.approx(
        r_ref.number(f"loess_{variant}_fit", "rsquared"), abs=1e-11
    )


def test_periodic_loess_response_matches_bundled_data(adata, r_ref):
    """The y vector R used for Top2a is exactly the bundled expression."""
    y_ref = r_ref.table("loess_top2a_default_fit")["y"].to_numpy()
    y = adata[:, adata.var["Gene"] == "Top2a"].X.toarray().ravel()
    np.testing.assert_array_equal(y, y_ref)


def test_diagnose_totalumi(adata_pos, r_ref, tol):
    fit_ref = r_ref.table("diagnose_totalumi_fit")
    pred_ref = r_ref.table("diagnose_totalumi_pred")
    np.testing.assert_array_equal(adata_pos.obs["TotalUMIs"].to_numpy(), fit_ref["totalumis"])

    with warnings.catch_warnings():
        warnings.simplefilter("error", DiagnosticWarning)
        diag = pc.diagnose_totalumi(
            adata_pos.obs["tricyclePosition"], adata_pos.obs["TotalUMIs"], plot=False
        )
    assert r_ref.meta("diagnose_totalumi_fit", "n_warnings") == 0
    assert diag.passed

    np.testing.assert_allclose(diag.fitted, fit_ref["fitted"].to_numpy(), **tol["loess"])
    np.testing.assert_allclose(diag.residual, fit_ref["residual"].to_numpy(), **tol["loess"])
    np.testing.assert_allclose(diag.pred_df["y"], pred_ref["y"], **tol["loess"])
    for key in ("rsquared", "peak", "valley", "fraction_s_to_m"):
        assert getattr(diag, key) == pytest.approx(
            r_ref.number("diagnose_totalumi_fit", key), abs=1e-10
        ), key
    assert diag.difference == pytest.approx(diag.peak - diag.valley)
    # R reports this difference in its message, formatted with "%.2f"
    message = r_ref.meta("diagnose_totalumi_fit", "messages")[0]
    assert f"is {diag.difference:.2f}(within tolerance)" in message


def test_diagnose_totalumi_shifted_center_warns(adata, r_ref, tol):
    ref = r_ref.table("diagnose_totalumi_shifted")
    pc.estimate_cycle_position(adata, center_pc1=6, center_pc2=3)
    theta_bad = adata.obs["tricyclePosition"].to_numpy()
    np.testing.assert_allclose(theta_bad, ref["theta"].to_numpy(), **tol["position"])

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        diag = pc.diagnose_totalumi(theta_bad, adata.obs["TotalUMIs"], plot=False)
    n_warnings = sum(issubclass(w.category, DiagnosticWarning) for w in caught)
    assert n_warnings == r_ref.meta("diagnose_totalumi_shifted", "n_warnings")
    assert n_warnings >= 1
    assert not diag.passed
    np.testing.assert_allclose(diag.fitted, ref["fitted"].to_numpy(), **tol["loess"])
