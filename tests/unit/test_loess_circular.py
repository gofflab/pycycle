"""Periodic loess, diagnostics, density and circular correlation."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import integrate

import pycycle as pc
from pycycle.exceptions import DiagnosticWarning


@pytest.fixture
def wave():
    rng = np.random.default_rng(0)
    theta = rng.uniform(0, 2 * np.pi, 600)
    y = np.sin(theta) + rng.normal(0, 0.1, theta.size)
    return theta, y


def test_fit_shapes_and_r2(wave):
    theta, y = wave
    fit = pc.fit_periodic_loess(theta, y)
    assert fit.fitted.shape == fit.residual.shape == theta.shape
    assert list(fit.pred_df.columns) == ["x", "y"]
    assert fit.pred_df.shape == (200, 2)
    assert fit.pred_df["x"].iloc[0] == 0 and fit.pred_df["x"].iloc[-1] == 2 * np.pi
    np.testing.assert_allclose(fit.residual, y - fit.fitted, atol=1e-12)
    assert 0.9 < fit.rsquared <= 1
    assert fit.fig is None


def test_fit_recovers_smooth_signal(wave):
    theta, y = wave
    fit = pc.fit_periodic_loess(theta, y, span=0.1)
    np.testing.assert_allclose(fit.pred_df["y"], np.sin(fit.pred_df["x"]), atol=0.08)


def test_fit_is_periodic(wave):
    """With exact local fitting the curve takes the same value at 0 and 2π.

    (The default ``surface="interpolate"``, as in R, evaluates the fit by
    interpolation between k-d tree vertices and is periodic only approximately.)
    """
    theta, y = wave
    exact = pc.fit_periodic_loess(theta, y, surface="direct")
    assert exact.pred_df["y"].iloc[0] == pytest.approx(exact.pred_df["y"].iloc[-1], abs=1e-9)
    approx = pc.fit_periodic_loess(theta, y)
    assert approx.pred_df["y"].iloc[0] == pytest.approx(approx.pred_df["y"].iloc[-1], abs=0.1)


@pytest.mark.parametrize("n", [2, 57, 500])
def test_length_out(wave, n):
    theta, y = wave
    assert pc.fit_periodic_loess(theta, y, length_out=n).pred_df.shape[0] == n


def test_span_controls_smoothness(wave):
    theta, y = wave
    rough = pc.fit_periodic_loess(theta, y, span=0.05)
    smooth = pc.fit_periodic_loess(theta, y, span=0.9)
    assert np.sum(rough.residual**2) < np.sum(smooth.residual**2)


def test_input_validation(wave):
    theta, y = wave
    with pytest.raises(ValueError, match="same"):
        pc.fit_periodic_loess(theta, y[:-1])
    with pytest.raises(ValueError, match="between 0 and 2"):
        pc.fit_periodic_loess(theta + 1.0, y)
    with pytest.raises(ValueError, match="between 0 and 2"):
        pc.fit_periodic_loess(theta - 1.0, y)
    with pytest.raises(ValueError, match="family"):
        pc.fit_periodic_loess(theta, y, family="poisson")
    with pytest.raises(ValueError, match="iterations"):
        pc.fit_periodic_loess(theta, y, family="symmetric", iterations=0)


def test_symmetric_single_iteration_equals_gaussian(wave):
    theta, y = wave
    a = pc.fit_periodic_loess(theta, y)
    b = pc.fit_periodic_loess(theta, y, family="symmetric", iterations=1)
    np.testing.assert_allclose(a.fitted, b.fitted, atol=1e-12)


def test_symmetric_family_resists_outliers(wave):
    theta, y = wave
    y = y.copy()
    y[::25] += 15.0
    plain = pc.fit_periodic_loess(theta, y)
    robust = pc.fit_periodic_loess(theta, y, family="symmetric")
    truth = np.sin(robust.pred_df["x"])
    assert np.abs(robust.pred_df["y"] - truth).max() < np.abs(plain.pred_df["y"] - truth).max()


def test_loess_fit_predict(wave):
    theta, y = wave
    fit = pc.core.loess_fit(theta, y, span=0.3)
    grid = np.linspace(theta.min(), theta.max(), 11)
    assert fit.predict(grid).shape == (11,)
    with pytest.raises(ValueError):
        pc.core.loess_fit(theta, y[:-1])


# --------------------------------------------------------------------------- #
# diagnose_totalumi
# --------------------------------------------------------------------------- #
def _spread_theta(rng, n):
    """Positions with fewer than half of the cells between 0.5π and 1.8π."""
    g1 = rng.uniform(-0.25 * np.pi, 0.5 * np.pi, int(n * 0.6)) % (2 * np.pi)
    rest = rng.uniform(0.5 * np.pi, 1.75 * np.pi, n - g1.size)
    return np.concatenate([g1, rest])


def test_diagnose_passes_on_cycling_like_signal():
    rng = np.random.default_rng(1)
    theta = _spread_theta(rng, 2000)
    umis = 2 ** (13 + 0.5 * np.cos(theta - np.pi) + rng.normal(0, 0.05, theta.size))
    diag = pc.diagnose_totalumi(theta, umis, plot=False)
    assert diag.passed and diag.difference > 0.4
    assert diag.fraction_s_to_m < 0.5
    assert isinstance(diag, pc.PeriodicLoessFit)


def test_diagnose_warns_on_flat_signal():
    rng = np.random.default_rng(2)
    theta = _spread_theta(rng, 1000)
    with pytest.warns(DiagnosticWarning, match="less than 0.4"):
        diag = pc.diagnose_totalumi(theta, np.full(theta.size, 5000.0), plot=False)
    assert not diag.passed
    assert not np.isfinite(diag.rsquared)  # constant response: no exception, as in R


def test_diagnose_warns_on_concentrated_positions():
    rng = np.random.default_rng(3)
    theta = rng.uniform(0.6 * np.pi, 1.7 * np.pi, 1000)
    umis = 2 ** (13 + 0.5 * np.cos(theta - np.pi))
    with pytest.warns(DiagnosticWarning, match="greater than 50%"):
        diag = pc.diagnose_totalumi(theta, umis, plot=False)
    assert diag.fraction_s_to_m == 1.0


def test_diagnose_length_mismatch():
    with pytest.raises(ValueError, match="same"):
        pc.diagnose_totalumi([0.1, 0.2], [1.0], plot=False)


# --------------------------------------------------------------------------- #
# density and circular correlation
# --------------------------------------------------------------------------- #
def test_vonmises_density_properties():
    rng = np.random.default_rng(4)
    theta = rng.vonmises(np.pi, 2.0, 500) % (2 * np.pi)
    x, y = pc.core.vonmises_density(theta, bw=20)
    assert x.shape == y.shape == (512,)
    assert x[0] == 0 and x[-1] == pytest.approx(2 * np.pi)
    assert y[0] == pytest.approx(y[-1])  # periodic
    assert integrate.trapezoid(y, x) == pytest.approx(1.0, abs=1e-8)
    assert x[np.argmax(y)] == pytest.approx(np.pi, abs=0.3)


def test_vonmises_density_grid_and_validation():
    _, y = pc.core.vonmises_density([0.0, np.nan, np.inf], bw=5, grid=[0.0, np.pi])
    assert y[0] > y[1]
    with pytest.raises(ValueError):
        pc.core.vonmises_density([np.nan])
    with pytest.raises(ValueError):
        pc.core.vonmises_density([1.0], bw=0)
    with pytest.raises(ValueError):
        pc.core.vonmises_density([1.0], n=0)


def test_ccposition_density_weights(theta):
    groups = np.where(np.arange(theta.size) < 100, "a", "b")
    plain = pc.ccposition_density(theta, groups)
    weighted = pc.ccposition_density(theta, groups, weighted=True)
    assert plain.levels == ["a", "b"]
    assert plain.counts == {"a": 100, "b": 300}
    assert weighted.weights == {"a": 0.25, "b": 0.75}
    # weighted group densities sum to the overall density
    total = weighted.stratified.groupby("x", sort=False)["y"].sum().to_numpy()
    np.testing.assert_allclose(total, weighted.overall["y"].to_numpy(), rtol=1e-10)


def test_ccposition_density_validation(theta):
    with pytest.raises(ValueError, match="same"):
        pc.ccposition_density(theta, ["a"])
    with pytest.raises(ValueError, match="between"):
        pc.ccposition_density(theta + 10, ["a"] * theta.size)


def test_circular_correlation_properties():
    rng = np.random.default_rng(5)
    x = rng.uniform(0, 2 * np.pi, 300)
    assert pc.circular_correlation(x, x) == pytest.approx(1.0)
    assert pc.circular_correlation(x, (x + 1.0) % (2 * np.pi)) == pytest.approx(1.0)
    assert pc.circular_correlation(x, (-x) % (2 * np.pi)) == pytest.approx(-1.0)
    assert abs(pc.circular_correlation(x, rng.uniform(0, 2 * np.pi, 300))) < 0.2
    with pytest.raises(ValueError):
        pc.circular_correlation(x, x[:-1])
