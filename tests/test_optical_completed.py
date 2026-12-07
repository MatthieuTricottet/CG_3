"""Unit tests for R-2026-12 completed optical pairs and host-key visual control."""

import numpy as np
import pandas as pd

from cg3.optical_completed import (
    build_appearance_cohort,
    component_interval_keys,
    dedup_absent_against_lim,
)
from cg3.visual_control import match_appearance


def test_dedup_absent_against_lim_drops_close_same_z_only():
    lim = pd.DataFrame({"ra": [180.0], "dec": [10.0], "zcmb": [0.030]})
    absent = pd.DataFrame({
        "objid": ["dup", "bg", "far", "noz"],
        "ra": [180.0005, 180.0005, 180.010, 180.0005],
        "dec": [10.0, 10.0, 10.0, 10.0],
        "z_new": [0.031, 0.220, 0.030, np.nan],
    })
    out = dedup_absent_against_lim(absent, lim)
    assert list(out.objid) == ["bg", "far", "noz"]


def test_component_interval_keys_links_shared_hosts_and_background_neighbours():
    pairs = pd.DataFrame({
        "physical_Group": [1, 1, 2, 3],
        "physical_neighbour_host_key": ["LIM:1", "BG:901", "LIM:2", "LIM:3"],
        "projected_Group": [10, 11, 12, 13],
        "projected_neighbour_host_key": ["BG:500", "BG:501", "BG:502", "BG:502"],
        "physical_disturbance": [0.40, 0.50, 0.30, 0.35],
        "projected_disturbance": [0.10, 0.20, 0.15, 0.20],
    })
    # Pairs 0 & 1 share physical_Group=1; pairs 2 & 3 share projected_neighbour_host_key=BG:502 -> 2 components!
    n_comp, mean_diff, lo, hi = component_interval_keys(pairs, seed=42, n_draws=500)
    assert n_comp == 2
    assert np.isclose(mean_diff, 0.225)
    assert np.isclose(lo, 0.15) and np.isclose(hi, 0.30)


def test_build_appearance_cohort_and_match_strict_calipers():
    df = pd.DataFrame({
        "Group": [1, 2],
        "objid": ["10", "20"],
        "region": ["south", "south"],
        "target_r0": [15.5, 15.6],
        "target_r50": [3.0, 3.1],
        "psf_r_arcsec": [1.2, 1.25],
        "disturbance": [0.45, 0.15],
        "p30_comp": [True, False],
        "proj_comp": [False, True],
        "slow_r0": [16.0, np.nan],
        "slow_theta": [20.0, np.nan],
        "slow_host_key": ["LIM:1", None],
        "slow_objid": ["11", None],
        "slow_src": ["lim", None],
        "projected_r0": [np.nan, 16.1],
        "projected_theta": [np.nan, 21.0],
        "projected_host_key": [None, "BG:21"],
        "projected_objid": [None, "21"],
        "projected_src": [None, "sdss"],
    })
    slow = build_appearance_cohort(df, "p30_comp", "slow")
    proj = build_appearance_cohort(df, "proj_comp", "projected")
    matched = match_appearance(slow, proj)
    assert len(matched) == 1
    assert np.isclose(matched.physical_disturbance.iloc[0] - matched.projected_disturbance.iloc[0], 0.30)


def test_completed_roster_exclusion_skips_core_members_only_below_30_kpc():
    from cg3.optical_completed import completed_companion_roster
    arcsec = 1 / 3600
    # Target 2 at the core centre, its core-mate 1 at 10" and a non-member 9 at 30" (z = 0.03).
    lim = pd.DataFrame({
        "Id": [1, 2, 9], "objid": ["1", "2", "9"], "lim_host": [10, 10, 11],
        "ra": [150.0 + 10 * arcsec, 150.0, 150.0 + 30 * arcsec], "dec": [2.0, 2.0, 2.0],
        "zcmb": [0.0300, 0.0300, 0.0301], "zsrc": [1, 1, 1], "log_mass": [10.5, 10.4, 10.3]})
    phot = pd.DataFrame({"ra": lim.ra, "dec": lim.dec, "r0": [16.0, 16.2, 16.5], "r50": [3.0, 3.0, 3.0]})
    absent = pd.DataFrame({"objid": ["20", "21"], "ra": [150.0 + 12 * arcsec, 150.0 + 22 * arcsec],
                           "dec": [2.0, 2.0], "r0": [16.4, 17.0], "r50": [3.0, 3.0],
                           "z_new": [np.nan, np.nan], "z_new_src": ["", ""]})
    cores = pd.DataFrame({"Group": [10], "RA_c": [150.0], "Dec_c": [2.0], "theta_G_arcsec": [100.0]})
    targets = pd.DataFrame({"Group": [10], "objid": ["2"], "Id": [2], "RA": [150.0], "Dec": [2.0],
                            "z": [0.03], "zobs": [0.03], "da_kpc": [1.27e5], "log_mass": [10.4]})
    base = completed_companion_roster(targets, lim, phot, absent, cores).iloc[0]
    assert base.p30_comp and base.slow_objid == "1" and base.slow_host_key == "LIM:10"
    cut = completed_companion_roster(targets, lim, phot, absent, cores, exclude={"2": {"1"}}).iloc[0]
    assert cut.p30_comp and cut.slow_objid == "9"
    assert base.slow_objids == ("1", "9") and cut.slow_objids == ("9",)
    assert base.noz30_objids == ("20", "21") and not base.noz30_only
    no_known = completed_companion_roster(targets, lim, phot, absent, cores, exclude={"2": {"1", "9"}}).iloc[0]
    assert no_known.noz30_only and no_known.noz30_objids == base.noz30_objids
    assert cut.ref_clean == base.ref_clean and cut.cov100 == base.cov100


def test_screened_reference_tracks_missing_magnitude_and_depth_limit():
    """Distinguish a fully screened reference from missing target_r0 or faint targets (r0 > 15.27)."""
    from cg3.optical_completed import COMPANION_DMAG, completed_companion_roster

    arcsec = 1 / 3600
    lim = pd.DataFrame({
        "Id": [1, 2, 3],
        "objid": ["1", "2", "3"],
        "lim_host": [10, 11, 12],
        "ra": [150.0, 155.0, 160.0],
        "dec": [2.0, 2.0, 2.0],
        "zcmb": [0.03, 0.03, 0.03],
        "zsrc": [1, 1, 1],
        "log_mass": [10.4, 10.4, 10.4],
    })
    # Target 1: bright (r0=14.5 <= 15.27), Target 2: missing phot match, Target 3: faint (r0=16.0 > 15.27)
    phot = pd.DataFrame({
        "ra": [150.0, 160.0],
        "dec": [2.0, 2.0],
        "r0": [14.5, 16.0],
        "r50": [3.0, 3.0],
    })
    # Absent neighbour 15" from Target 2 (missing r0) cannot be screened when target_r0 is NaN
    absent = pd.DataFrame({
        "objid": ["99"],
        "ra": [155.0 + 15 * arcsec],
        "dec": [2.0],
        "r0": [16.5],
        "r50": [3.0],
        "z_new": [np.nan],
        "z_new_src": [""],
    })
    cores = pd.DataFrame({
        "Group": [10, 11, 12],
        "RA_c": [150.0, 155.0, 160.0],
        "Dec_c": [2.0, 2.0, 2.0],
        "theta_G_arcsec": [300.0, 300.0, 300.0],
    })
    targets = pd.DataFrame({
        "Group": [10, 11, 12],
        "objid": ["1", "2", "3"],
        "Id": [1, 2, 3],
        "RA": [150.0, 155.0, 160.0],
        "Dec": [2.0, 2.0, 2.0],
        "z": [0.03, 0.03, 0.03],
        "zobs": [0.03, 0.03, 0.03],
        "da_kpc": [1.27e5, 1.27e5, 1.27e5],
        "log_mass": [10.4, 10.4, 10.4],
    })
    res = completed_companion_roster(targets, lim, phot, absent, cores).set_index("objid")
    assert bool(res.loc["1", "ref_clean"]) and res.loc["1", "target_r0"] <= 17.77 - COMPANION_DMAG
    assert bool(res.loc["2", "ref_clean"]) and pd.isna(res.loc["2", "target_r0"])
    assert bool(res.loc["3", "ref_clean"]) and res.loc["3", "target_r0"] > 17.77 - COMPANION_DMAG
