"""Unit tests for cg3.structure (R-2026-09)."""

from __future__ import annotations

import numpy as np
import pandas as pd

from cg3.structure import effective_radius_kpc, extract_tractor_shapes, host_bootstrap_ols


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
