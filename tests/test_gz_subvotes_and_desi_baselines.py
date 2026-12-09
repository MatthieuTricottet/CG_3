"""Unit tests for R-2026-17 (GZ DESI sub-votes) and R-2026-18 (Paper IV SDSS baselines)."""

import numpy as np

from analyses.desi_baselines import cohen_kappa, fit_logistic_irls, gapper_sigma, ols_hc3


def test_gapper_sigma_scales_linearly_with_velocity_spread():
    z0 = 0.03
    dv = np.array([-300.0, -100.0, 100.0, 300.0])
    z = z0 + dv * (1.0 + z0) / 299792.458
    sig1 = gapper_sigma(z)
    z2 = z0 + 2.0 * dv * (1.0 + z0) / 299792.458
    sig2 = gapper_sigma(z2)
    assert np.isclose(sig2, 2.0 * sig1, rtol=1e-4)
    assert 200.0 < sig1 < 350.0


def test_fit_logistic_irls_recovers_log_odds_slope():
    rng = np.random.default_rng(7)
    n = 600
    x = rng.normal(size=n)
    p = 1.0 / (1.0 + np.exp(-(0.3 + 1.2 * x)))
    y = rng.binomial(1, p).astype(float)
    X = np.column_stack([np.ones(n), x])
    beta, ok = fit_logistic_irls(X, y)
    assert ok
    assert abs(beta[0] - 0.3) < 0.25
    assert abs(beta[1] - 1.2) < 0.25


def test_cohen_kappa_and_ols_hc3():
    a = np.array([True, True, False, False, True, False])
    assert np.isclose(cohen_kappa(a, a), 1.0)
    rng = np.random.default_rng(11)
    X = np.column_stack([np.ones(100), rng.normal(size=100)])
    y = 1.5 - 2.0 * X[:, 1] + rng.normal(scale=0.5, size=100)
    beta, se = ols_hc3(X, y)
    assert abs(beta[1] + 2.0) < 0.2
    assert np.all(se > 0)


def test_closure_free_gz_ratio_and_zero_denominator():
    mm = np.array([0.0, 0.5, 1.0])
    mmad = np.array([0.1, 0.2, 0.0])
    mmid = np.array([0.2, 0.1, 0.0])
    denom = 1.0 - mm
    ratio = np.divide(mmad + mmid, denom, out=np.full_like(denom, np.nan), where=denom > 0.0)
    assert np.isclose(ratio[0], 0.3)
    assert np.isclose(ratio[1], 0.6)
    assert np.isnan(ratio[2])
