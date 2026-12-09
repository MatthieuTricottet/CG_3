"""Unit tests for cg3.rebuilt_core_pairs (R-2026-20)."""

from __future__ import annotations

import numpy as np
import pandas as pd

from cg3.rebuilt_core_pairs import (
    adjusted_inclusive_difference,
    common_percentile_window,
    measure_quartets_mag,
    paired_rebuild_shift,
    quartet_internal_pairs_mag,
)


def test_quartet_internal_pairs_mag_excludes_bgg_as_target_and_enforces_cuts():
    # At da_kpc = 1e5 kpc/rad, 1 arcsec = 0.4848 kpc -> 20 arcsec ~ 9.7 kpc (<30), 80 arcsec ~ 38.8 kpc (>30)
    arcsec = 1.0 / 3600.0
    members = pd.DataFrame({
        "objid": ["bgg", "s1", "s2", "s3"],
        "ra": [150.0, 150.0 + 20 * arcsec, 150.0 + 90 * arcsec, 150.0 + 95 * arcsec],
        "dec": [0.0, 0.0, 0.0, 0.0],
        "z_hel": [0.0300, 0.0301, 0.0300, 0.0300],
        "da_kpc": [1.0e5, 1.0e5, 1.0e5, 1.0e5],
        "r0": [14.0, 15.0, 14.5, 17.5],  # |r0(s3)-r0(s2)| = 3.0 > 2.5 -> not a pair!
        "has_spec": [True, True, True, True],
    })
    flags, pairs = quartet_internal_pairs_mag(members)
    # s1 pairs with bgg (9.7 kpc, ~30 km/s, 1.0 mag); s2 & s3 are 2.4 kpc apart but 3.0 mag > 2.5 -> False.
    assert list(flags) == [True, False, False]
    assert pairs == {("bgg", "s1")}


def test_measure_quartets_mag_and_percentile_window():
    arcsec = 1.0 / 3600.0
    gal = pd.DataFrame({
        "objid": ["b1", "s1", "s2", "s3", "b2", "t1", "t2", "t3"],
        "ra": [150.0, 150.0 + 15 * arcsec, 150.0 + 100 * arcsec, 150.0 + 200 * arcsec,
               160.0, 160.0 + 100 * arcsec, 160.0 + 200 * arcsec, 160.0 + 300 * arcsec],
        "dec": [0.0] * 8,
        "z_hel": [0.03] * 8,
        "da_kpc": [1.0e5] * 8,
        "r0": [14.0, 15.0, 15.2, 15.4, 14.0, 15.0, 15.2, 15.4],
        "has_spec": [True] * 8,
        "r0_fallback": [False] * 8,
    }).set_index("objid", drop=False)
    rosters = pd.DataFrame([
        dict(uid="cg1", Group=1, is_cg=True, rij=120.0, members=("b1", "s1", "s2", "s3"), changed=False, entered=False),
        dict(uid="p1", Group=1, is_cg=False, rij=120.0, members=("b1", "s1", "s2", "s3"), changed=False, entered=False),
        dict(uid="p2", Group=2, is_cg=False, rij=180.0, members=("b2", "t1", "t2", "t3"), changed=True, entered=True),
    ])
    res = measure_quartets_mag(rosters, gal)
    assert res.loc[res["uid"] == "cg1", "positives"].iloc[0] == 1
    assert res.loc[res["uid"] == "p1", "positives"].iloc[0] == 1
    assert res.loc[res["uid"] == "p2", "positives"].iloc[0] == 0

    lo, hi = common_percentile_window(np.linspace(80, 220, 100), np.linspace(50, 400, 100))
    assert 85 < lo < 95 and 205 < hi < 220


def _rows(parent_fractions):
    rows = [dict(Group=g, is_cg=True, rij=100.0 + 10 * g, fraction=f)
            for g, f in enumerate([1 / 3, 1 / 3, 0.0, 2 / 3, 1 / 3, 0.0])]
    rows += [dict(Group=g, is_cg=False, rij=105.0 + 10 * g, fraction=f) for g, f in enumerate(parent_fractions)]
    return pd.DataFrame(rows)


def test_paired_rebuild_shift_is_zero_for_identical_rosters_and_signed_otherwise():
    base = [0.0, 1 / 3, 0.0, 0.0, 1 / 3, 0.0]
    frozen = _rows(base)
    est, lo, hi, singular = paired_rebuild_shift(frozen, frozen.copy(), n_draws=199)
    assert est == 0.0 and lo == 0.0 and hi == 0.0 and singular == 0
    rebuilt = _rows([1 / 3, 1 / 3, 1 / 3, 0.0, 1 / 3, 1 / 3])  # more internal pairs in the parent arm
    est, lo, hi, _ = paired_rebuild_shift(frozen, rebuilt, n_draws=199)
    assert est < 0.0 and lo <= est <= hi
