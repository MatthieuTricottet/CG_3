"""Unit tests for R-2026-13 HI validation helpers."""

import numpy as np
import pandas as pd

from analyses.hi_validation import host_bootstrap_tobit


def test_host_bootstrap_tobit_recovers_positive_slope_with_left_censoring():
    rng = np.random.default_rng(123)
    n = 120
    groups = np.arange(n)
    x = rng.normal(0.0, 1.0, size=n)
    y_true = 0.2 + 0.5 * x + rng.normal(0.0, 0.25, size=n)
    limit = -0.1
    det = y_true > limit
    y_obs = np.where(det, y_true, limit)

    df = pd.DataFrame({"Group": groups, "y": y_obs, "det": det, "x": x})
    host_idx = pd.Index(groups)
    draws = rng.multinomial(n, np.full(n, 1.0 / n), size=80)
    est, lo, hi, fail = host_bootstrap_tobit(df, "y", "det", ["x"], draws, host_idx)
    assert fail == 0
    assert 0.35 < est < 0.65
    assert lo < est < hi
