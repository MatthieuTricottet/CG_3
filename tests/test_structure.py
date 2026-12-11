"""Unit tests for cg3.structure (R-2026-09)."""

from __future__ import annotations

import numpy as np
import pandas as pd

from cg3.structure import (
    effective_radius_kpc,
    extract_tractor_shapes,
    host_bootstrap_ols,
    sdss_axis_ratio,
    slope_contrast,
    tractor_axis_ratio,
    unit_mean_radec,
)


def test_tractor_axis_ratio():
    # e = (a - b) / (a + b): round, b/a = 1/3, and the limit of a line.
    assert np.allclose(tractor_axis_ratio([0.0, 0.5, 1.0]), [1.0, 1.0 / 3.0, 0.0])


def test_sdss_axis_ratio_blend_and_invalid():
    q = sdss_axis_ratio([0.8, 0.8, -9999.0, 0.8], [0.4, 0.4, 0.4, 0.4], [0.25, 1.0, 0.5, 1.2])
    assert np.isclose(q[0], 0.25 * 0.8 + 0.75 * 0.4)
    assert np.isclose(q[1], 0.8)
    assert np.isnan(q[2]) and np.isnan(q[3])


def test_effective_radius_kpc_scale():
    # At z = 0.03, D_A ~ 128 Mpc -> 1 arcsec ~ 0.62 kpc.
    re = float(effective_radius_kpc(1.0, 0.03))
    assert 0.58 < re < 0.66


def test_extract_tractor_shapes_filters_and_sersic():
    raw = pd.DataFrame({
        "objid": ["1", "2", "3", "4", "5"],
        "type": ["DEV", "EXP", "SER", "REX", "SER"],
        "shape_r": [3.0, 4.0, 2.5, 2.0, 0.0],
        "shape_e1": [0.3, 0.0, 0.2, 0.0, 0.1],
        "shape_e2": [0.4, 0.5, 0.0, 0.0, 0.1],
        "sersic": [0.0, 0.0, 3.2, 0.0, 2.0],
        "fracflux_r": [0.01, 0.02, 0.03, 0.01, 0.01],
    })
    out = extract_tractor_shapes(raw).set_index("objid")
    assert list(out["free_shape"]) == [True, True, True, False, False]
    assert np.isclose(out.loc["1", "e_tractor"], 0.5)
    assert np.isclose(out.loc["1", "sersic_eff"], 4.0)
    assert np.isclose(out.loc["2", "sersic_eff"], 1.0)
    assert np.isclose(out.loc["3", "sersic_eff"], 3.2)
    assert np.isnan(out.loc["4", "e_tractor"])
    assert np.isnan(out.loc["5", "e_tractor"])


def test_host_bootstrap_ols_recovers_slope():
    rng = np.random.default_rng(123)
    n_hosts = 80
    rows = []
    for h in range(n_hosts):
        x = rng.normal(size=3)
        y = 0.4 - 0.15 * x + rng.normal(scale=0.05, size=3)
        for xi, yi in zip(x, y):
            rows.append({"Group": h, "x": xi, "y": yi})
    df = pd.DataFrame(rows)
    hosts = pd.Index(df["Group"].unique())
    weights = rng.multinomial(len(hosts), np.full(len(hosts), 1.0 / len(hosts)), size=200)
    beta, boots, sing = host_bootstrap_ols(df, "y", ["x"], hosts, weights)
    assert sing == 0
    assert abs(beta[1] + 0.15) < 0.03
    lo, hi = np.nanquantile(boots[:, 1], [0.025, 0.975])
    assert lo < -0.15 < hi


def test_slope_contrast_recovers_arm_slopes():
    rng = np.random.default_rng(7)
    rows = []
    for h in range(120):
        is_cg = float(h < 40)
        for _ in range(3):
            x = rng.normal()
            y = 0.5 + 0.05 * is_cg + (-0.2 + 0.15 * is_cg) * x + rng.normal(scale=0.02)
            rows.append({"Group": h, "is_cg": is_cg, "x": x, "y": y})
    df = pd.DataFrame(rows)
    hosts = pd.Index(df["Group"].unique())
    weights = rng.multinomial(len(hosts), np.full(len(hosts), 1.0 / len(hosts)), size=200)
    r = slope_contrast(df, "y", "x", 0.0, [], hosts, weights)
    assert r["singular"] == 0 and r["n_cg"] == 120 and r["n_ctrl"] == 240
    assert abs(r["diff"][0] - 0.15) < 0.01 and r["diff"][1] < 0.15 < r["diff"][2]
    assert abs(r["slope_ctrl"][0] + 0.2) < 0.01
    assert abs(r["slope_cg"][0] + 0.05) < 0.01
    assert abs(r["level"][0] - 0.05) < 0.01


def test_unit_mean_radec_wraps_ra():
    ra, dec = unit_mean_radec([359.0, 1.0], [10.0, 10.0])
    # The great-circle midpoint of two points at equal Dec lies slightly poleward.
    assert np.isclose(dec, np.rad2deg(np.arctan(np.tan(np.deg2rad(10.0)) / np.cos(np.deg2rad(1.0)))))
    assert min(ra, 360.0 - ra) < 1e-6
