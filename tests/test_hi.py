"""Unit tests for cg3.hi (R-2026-08)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from cg3.hi import (
    C_KMS,
    expected_log_mhi_member,
    fit_tobit_left,
    flux_limit_jy_kms,
    footprint_and_local_rms,
    hi_mass_from_flux,
    load_fashi_dr2,
    luminosity_distance_mpc,
    match_cores_anchored,
    offset_confusion_rate,
    reverse_kaplan_meier_median,
    union_area_4discs_arcmin2,
)


def test_planck15_luminosity_distance_and_hi_mass():
    # At z = 0.03, Planck15 D_L ~ 135.7 Mpc.
    dl = float(luminosity_distance_mpc(0.03))
    assert 134.0 < dl < 137.5
    m_hi = float(hi_mass_from_flux(1.0, 0.03))
    expected = 2.356e5 * dl * dl / 1.03
    assert np.isclose(m_hi, expected, rtol=1e-10)


def test_flux_limits_match_survey_benchmarks():
    # ALFALFA 5-sigma at rms=2.2 mJy, W50=200 km/s ~ 0.70 Jy km/s (Haynes+18: 0.72).
    assert 0.65 < float(flux_limit_jy_kms(2.2, "alfalfa", 200.0)) < 0.75
    # FASHI DR2 4.5-sigma at rms=1.04 mJy, W50=200 km/s ~ 0.24 Jy km/s (w_smo = W50 / 12.8).
    assert 0.20 < float(flux_limit_jy_kms(1.04, "fashi_dr2", 200.0)) < 0.28
    with pytest.raises(ValueError):
        flux_limit_jy_kms(1.0, "unknown")


def test_load_fashi_dr2_parses_flux_and_velocity(tmp_path):
    csv_file = tmp_path / "fashi_dr2_mini.csv"
    csv_file.write_text(
        "name,fashi_id,ra,dec,v_opt,W_50,S_bf,rms,snr\n"
        "J0000+0526,20260000001,150.0,12.5,9000.0,200.0,500.0,1.0,10.0\n"
        "J0000+0000,20260000002,151.0,13.0,9100.0,180.0,-10.0,1.0,5.0\n",
        encoding="utf-8",
    )
    df = load_fashi_dr2(csv_file)
    assert len(df) == 1
    assert df.loc[0, "radio_id"] == "20260000001"
    assert np.isclose(df.loc[0, "v_hel"], 9000.0)
    assert np.isclose(df.loc[0, "s_int"], 0.5)


def test_union_area_disjoint_and_identical_discs():
    r_arcmin = 1.5
    single = np.pi * r_arcmin ** 2
    # Identical positions -> area of one disc.
    a_same = union_area_4discs_arcmin2(np.zeros(4), np.zeros(4), radius_arcsec=90.0)
    assert np.isclose(a_same, single, rtol=0.02)
    # Widely separated -> area of four discs.
    a_far = union_area_4discs_arcmin2(np.array([0.0, 0.2, 0.4, 0.6]), np.zeros(4), radius_arcsec=90.0)
    assert np.isclose(a_far, 4.0 * single, rtol=0.02)


def test_galaxy_anchored_deduplication_and_ambiguity():
    members = pd.DataFrame({
        "Group": [1, 1, 1, 1],
        "objid": ["a", "b", "c", "d"],
        "RA": [150.0, 150.01, 150.2, 150.3],
        "Dec": [10.0, 10.0, 10.0, 10.0],
        "zobs": [0.03, 0.0301, 0.03, 0.03],
        "zq": [0.03, 0.03, 0.03, 0.03],
    })
    # One source within 90" of BOTH a and b (36" apart), one velocity outlier, one distinct source near c.
    catalog = pd.DataFrame({
        "radio_id": ["R1", "R2", "R3"],
        "ra": [150.005, 150.005, 150.2],
        "dec": [10.0, 10.0, 10.0],
        "v_hel": [C_KMS * 0.03, C_KMS * 0.03 + 600.0, C_KMS * 0.03 + 100.0],
        "w50": [150.0, 150.0, 150.0],
        "s_int": [2.0, 5.0, 1.0],
        "rms": [2.0, 2.0, 2.0],
        "snr": [10.0, 10.0, 8.0],
    })
    res = match_cores_anchored(members, catalog)
    row = res.iloc[0]
    assert bool(row["detected"]) is True
    assert row["n_hi_sources"] == 2  # R1 (deduplicated) + R3; R2 rejected by dv > 300
    assert row["n_ambiguous_sources"] == 1  # R1 matched both a and b
    assert np.isclose(row["s_int_tot_jy_kms"], 3.0)


def test_tobit_left_recovers_synthetic_parameters():
    rng = np.random.default_rng(42)
    n = 400
    x1 = rng.normal(size=n)
    x = np.column_stack([np.ones(n), x1])
    true_beta = np.array([-0.2, 0.65])
    true_sig = 0.35
    y_star = x @ true_beta + rng.normal(scale=true_sig, size=n)
    censor = -0.35
    det = y_star > censor
    y_obs = np.where(det, y_star, censor)
    beta_hat, sig_hat, ok = fit_tobit_left(y_obs, det, x)
    assert ok
    assert abs(beta_hat[0] - true_beta[0]) < 0.08
    assert abs(beta_hat[1] - true_beta[1]) < 0.08
    assert abs(sig_hat - true_sig) < 0.06


def test_reverse_kaplan_meier_median():
    # Uncensored values [1, 2, 3, 4, 5] -> median is 3.
    med, _, _ = reverse_kaplan_meier_median(np.array([1.0, 2.0, 3.0, 4.0, 5.0]), np.ones(5, dtype=bool))
    assert np.isclose(med, 3.0)
    # 2/5 left-censored below lowest detection -> 0.4 < 0.5 remaining tail, median is 0.1.
    med2, _, _ = reverse_kaplan_meier_median(np.array([-1.0, -0.8, 0.1, 0.4, 0.9]), np.array([False, False, True, True, True]))
    assert np.isclose(med2, 0.1)
    # 3/4 left-censored at 0 and 1 detection at 1 -> 0.75 >= 0.5 remaining tail, median unidentifiable.
    med3, _, _ = reverse_kaplan_meier_median(np.array([0.0, 0.0, 0.0, 1.0]), np.array([False, False, False, True]))
    assert np.isnan(med3)
    # 2/4 left-censored at 0 and 2 detections above -> 0.50 remaining tail, median unidentifiable.
    med4, _, _ = reverse_kaplan_meier_median(np.array([0.0, 0.0, 1.0, 2.0]), np.array([False, False, True, True]))
    assert np.isnan(med4)
    # Tie between censoring and detection at 0.0: censored point remains at risk at t = 0.
    med_tie, _, curve_tie = reverse_kaplan_meier_median(
        np.array([0.0, 0.0, 1.0, 2.0]), np.array([False, True, True, True])
    )
    assert np.isclose(med_tie, 0.0)
    assert np.isclose(curve_tie.loc[curve_tie["value"] == 0.0, "cdf"].iloc[0], 0.5)


def test_footprint_and_offset_confusion():
    rng = np.random.default_rng(7)
    # Dense mock catalog around (180, 15) inside ALFALFA spring footprint.
    cat = pd.DataFrame({
        "radio_id": [f"A{i}" for i in range(60)],
        "ra": 180.0 + rng.uniform(-1.5, 1.5, size=60),
        "dec": 15.0 + rng.uniform(-1.5, 1.5, size=60),
        "v_hel": np.full(60, 9000.0),
        "w50": np.full(60, 200.0),
        "s_int": np.full(60, 1.0),
        "rms": np.full(60, 2.1),
        "snr": np.full(60, 8.0),
    })
    cores = pd.DataFrame({"Group": [1, 2], "RA_c": [180.0, 280.0], "Dec_c": [15.0, 50.0]})
    fp = footprint_and_local_rms(cores, cat, "alfalfa")
    assert bool(fp.loc[fp["Group"] == 1, "in_footprint"].iloc[0]) is True
    assert bool(fp.loc[fp["Group"] == 2, "in_footprint"].iloc[0]) is False
    assert np.isclose(fp.loc[fp["Group"] == 1, "local_rms_mjy"].iloc[0], 2.1)

    members = pd.DataFrame({
        "Group": [1, 1, 1, 1],
        "objid": ["a", "b", "c", "d"],
        "RA": [180.0, 180.01, 180.02, 180.03],
        "Dec": [15.0, 15.01, 15.0, 15.01],
        "zobs": [9000.0 / C_KMS] * 4,
        "zq": [0.03] * 4,
    })
    conf = offset_confusion_rate(members, np.array([1]), cat)
    assert 0.0 <= float(conf["conf_rate"].iloc[0]) <= 1.0


def test_expected_hi_mass_monotone_in_sf():
    m_q = float(expected_log_mhi_member(10.5, 0.0))
    m_sf = float(expected_log_mhi_member(10.5, 1.0))
    assert np.isclose(m_sf - m_q, 1.0, atol=1e-6)
