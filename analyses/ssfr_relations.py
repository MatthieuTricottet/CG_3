"""Registered exploratory sSFR relations of CG4 and Control4C satellites (R-2026-26).

(1) Does the slope of the Tractor axis ratio b/a with log sSFR differ between
satellites of exact CG4 and Control4C cores of the 94-219 kpc window?
(2) Does the gradient of sSFR (all satellites; quenched fraction; star-forming
satellites only) with projected distance to the BGG or to the quartet
isobarycentre differ between the two arms? Same host bootstrap as R-2026-24/25.
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from cg3 import paths
from cg3.latex_values import ValueStore, write_text_atomic
from cg3.structure import host_bootstrap_ols, slope_contrast

sys.path.insert(0, str(paths.ANALYSES_DIR))
from shape_distance import CONTROLS, add_core_distances  # noqa: E402
from size_shape import ARMS, COVARIATES, MDD_FACTOR, N_BOOT, SEED, fmt, load_sample  # noqa: E402

DISTANCES = (("bgg", "R_BGG", "x_bgg"), ("cen", "R_cen", "x_cen"))
HALVING = -np.log10(2.0)  # change of log R when R is halved


def interval(beta: np.ndarray, boots: np.ndarray, idx: int, scale: float = 1.0) -> tuple[float, float, float]:
    lo, hi = np.nanquantile(boots[:, idx], [0.025, 0.975])
    return float(beta[idx]) * scale, float(lo) * scale, float(hi) * scale


def record(values: ValueStore, key: str, label: str, r: dict, decimals: int, scale: float, unit: str) -> None:
    values.add_count(f"{key}_n_cg", r["n_cg"])
    values.add_count(f"{key}_n_ctrl", r["n_ctrl"])
    for part, what in (("diff", "slope CG4 - Control4C"), ("slope_ctrl", "Control4C slope"),
                       ("slope_cg", "CG4 slope"), ("level", "CG4 - Control4C at centre")):
        est, lo, hi = r[part]
        values.add_estimate(f"{key}_{part}", est, lo, hi, decimals, scale=scale, note=f"{label}: {what} {unit}")


def print_row(label: str, r: dict, scale: float = 1.0, d: int = 3) -> None:
    def s(t):
        return fmt(tuple(v * scale for v in t), d)
    print(f"{label:34s} {r['n_cg']:4d}/{r['n_ctrl']:<5d}  {s(r['diff']):>26s}  {s(r['slope_ctrl']):>24s}  "
          f"{s(r['slope_cg']):>24s}  {s(r['level']):>24s}   singular={r['singular']}")


def main() -> None:
    values = ValueStore("claude_ssfr_relations", source=__file__)
    df, _ = add_core_distances(load_sample())
    df["ssfr"] = df["sSFR"]

    hosts = pd.Index(df["Group"].unique())
    rng = np.random.default_rng(SEED)
    weights = rng.multinomial(len(hosts), np.full(len(hosts), 1.0 / len(hosts)), size=N_BOOT)
    in_arms = df["in_window"] & df["sample"].isin(ARMS)

    # Question 1 sample: that of R-2026-24.
    shape_ok = (
        df["free_shape"] & df["ssfr_valid"] & np.isfinite(df["q_tr"]) & np.isfinite(df["x_tr"])
        & df[COVARIATES].notna().all(axis=1)
    )
    parent1 = df[shape_ok].copy()
    win1 = df[shape_ok & in_arms].copy()
    # Question 2 sample: no shape requirement.
    sfr_ok = df["ssfr_valid"] & df[CONTROLS].notna().all(axis=1) & np.isfinite(df["x_bgg"])
    parent2 = df[sfr_ok].copy()
    win2 = df[sfr_ok & in_arms].copy()
    if not np.isfinite(win2["x_cen"]).all():
        raise ValueError("a window satellite has no isobarycentre distance")

    print("R-2026-26 - b/a versus sSFR, and sSFR versus distance, CG4 and Control4C satellites (exploratory)")
    print("=" * 96)
    print(f"Host bootstrap: {N_BOOT} draws over {len(hosts)} Lim hosts, seed {SEED}; 95% percentile intervals.")
    print()
    for arm, tag in (("CG4", "cg"), ("Control4C", "ctrl")):
        s1, s2 = win1[win1["sample"].eq(arm)], win2[win2["sample"].eq(arm)]
        values.add_count(f"sfrel_q1_n_{tag}", len(s1))
        values.add_count(f"sfrel_q2_n_{tag}", len(s2))
        values.add_count(f"sfrel_q2_hosts_{tag}", s2["Group"].nunique())
        values.add_percent(f"sfrel_q2_fq_{tag}", float(s2["quenched"].mean()), 1, note=f"{arm} quenched fraction")
        values.add(f"sfrel_q2_med_ssfr_sf_{tag}", float(s2.loc[s2["star_forming"], "ssfr"].median()), 2,
                   signed=True, note=f"{arm} median log sSFR of star-forming satellites")
        print(f"  {arm:9s}: question 1 {len(s1):4d} satellites; question 2 {len(s2):4d} satellites in "
              f"{s2['Group'].nunique():3d} cores, {100 * s2['quenched'].mean():.1f}% quenched, median log sSFR of "
              f"star-forming {s2.loc[s2['star_forming'], 'ssfr'].median():+.2f}")
    print()

    # --- Positive controls --------------------------------------------------------------
    b1, bo1, _ = host_bootstrap_ols(parent1, "q_tr", ["ssfr", *COVARIATES], hosts, weights)
    pc1 = interval(b1, bo1, 1)
    b2, bo2, _ = host_bootstrap_ols(parent2, "q_flag", ["x_bgg", *CONTROLS], hosts, weights)
    pc2 = interval(b2, bo2, 1, 100.0)
    values.add_count("sfrel_posctrl1_n", len(parent1))
    values.add_count("sfrel_posctrl2_n", len(parent2))
    values.add_estimate("sfrel_posctrl1_slope", *pc1, 3, note="d(b/a)/dlog sSFR, all parent satellites")
    values.add_estimate("sfrel_posctrl2_slope", *pc2, 1, note="quenched fraction, points per dex of R_BGG, parent")
    pass1, pass2 = pc1[2] < 0, pc2[2] < 0
    print(f"(i)  Positive control 1, {len(parent1)} parent satellites: d(b/a)/dlog sSFR = {fmt(pc1)}  -> "
          f"{'PASSED' if pass1 else 'FAILED'} (expected < 0)")
    print(f"(ii) Positive control 2, {len(parent2)} parent satellites: quenched fraction per dex of R_BGG = "
          f"{fmt(pc2, 1)} points  -> {'PASSED' if pass2 else 'FAILED'} (expected < 0); "
          f"per halving of R_BGG {pc2[0] * HALVING:+.1f} points")
    print()

    header = (f"{'model':34s} {'N CG/Ctrl':>10s}  {'b3 = slope CG - Ctrl':>26s}  {'slope Ctrl':>24s}  "
              f"{'slope CG':>24s}  {'b1 (level at centre)':>24s}")
    mdd, primary = {}, {}

    # --- Question 1 --------------------------------------------------------------------
    print("Question 1: b/a = b0 + b1 CG + b2 s + b3 CG s + R-2026-09 covariates, s = log sSFR - centre")
    print(header)
    x0 = float(win1["ssfr"].median())
    for ftag, label, frame in (("all", "(1a) all satellites", win1),
                               ("sf", "(1b) star-forming only", win1[win1["star_forming"]])):
        r = slope_contrast(frame, "q_tr", "ssfr", x0, COVARIATES, hosts, weights)
        record(values, f"sfrel_q1_{ftag}", label, r, 3, 1.0, "per dex of sSFR")
        print_row(label, r)
        if ftag == "all":
            mdd["q1"], primary["q1"] = MDD_FACTOR * r["diff_sd"], r
    values.add("sfrel_q1_centre", x0, 2, signed=True, note="median log sSFR, question 1 window sample")
    print(f"  centre: median log sSFR = {x0:+.2f}")
    for arm, tag in (("CG4", "cg"), ("Control4C", "ctrl")):
        sub = win1[win1["sample"].eq(arm)]
        rho = float(spearmanr(sub["q_tr"], sub["ssfr"]).statistic)
        values.add(f"sfrel_q1_rho_{tag}", rho, 2, signed=True, note=f"{arm} Spearman b/a vs sSFR")
        print(f"  {arm:9s}: Spearman rho(b/a, sSFR) = {rho:+.3f}")
    print()

    # --- Question 2 --------------------------------------------------------------------
    print("Question 2: y = b0 + b1 CG + b2 x + b3 CG x + R-2026-25 controls, x = log max(R, 1 kpc) - centre")
    print("            (2a) y = log sSFR, (2b) y = quenched indicator in points, (2c) y = log sSFR of star-forming")
    print(header)
    for dtag, dname, xcol in DISTANCES:
        x0 = float(win2[xcol].median())
        sf = win2[win2["star_forming"]]
        fits = (
            ("ssfr", f"(2a) {dname}: log sSFR", win2, "ssfr", 1.0, 3, "dex per dex"),
            ("fq", f"(2b) {dname}: quenched (points)", win2, "q_flag", 100.0, 1, "points per dex"),
            ("ssfr_sf", f"(2c) {dname}: log sSFR, SF only", sf, "ssfr", 1.0, 3, "dex per dex"),
        )
        for ftag, label, frame, ycol, scale, dec, unit in fits:
            r = slope_contrast(frame, ycol, xcol, x0, CONTROLS, hosts, weights)
            record(values, f"sfrel_{dtag}_{ftag}", label, r, dec, scale, unit)
            print_row(label, r, scale, dec)
            if ftag == "ssfr":
                mdd[dtag], primary[dtag] = MDD_FACTOR * r["diff_sd"], r
            if ftag == "fq":
                print(f"{'':34s} per halving of {dname}: Control4C {r['slope_ctrl'][0] * 100 * HALVING:+.1f}, "
                      f"CG4 {r['slope_cg'][0] * 100 * HALVING:+.1f} points")
        print(f"  centre: median {dname} = {10 ** x0:.1f} kpc")
        for arm, tag in (("CG4", "cg"), ("Control4C", "ctrl")):
            sub = win2[win2["sample"].eq(arm)]
            rho = float(spearmanr(sub["ssfr"], sub[xcol]).statistic)
            values.add(f"sfrel_{dtag}_rho_{tag}", rho, 2, signed=True, note=f"{arm} Spearman sSFR vs {dname}")
            print(f"  {arm:9s}: Spearman rho(sSFR, {dname}) = {rho:+.3f}")
    print()

    # --- Sensitivity and decision rule ----------------------------------------------------
    for key, label, unit in (("q1", "(1a) b/a vs sSFR", "per dex of sSFR"),
                             ("bgg", "(2a) sSFR vs R_BGG", "dex per dex"),
                             ("cen", "(2a) sSFR vs R_cen", "dex per dex")):
        values.add(f"sfrel_mdd_{key}", mdd[key], 3, note=f"minimum detectable slope difference, {label}")
        print(f"(iii) {label}: minimum detectable slope difference = {mdd[key]:.3f} {unit}")
    print()
    print("Decision rule (registered), primary contrasts (1a) and (2a):")
    for key, label in (("q1", "(1a) b/a vs sSFR"), ("bgg", "(2a) sSFR vs R_BGG"), ("cen", "(2a) sSFR vs R_cen")):
        lo, hi = primary[key]["diff"][1:]
        verdict = ("interval excludes zero -> exploratory hint, to be tested only in a pre-registered DESI test"
                   if lo > 0 or hi < 0 else f"interval includes zero -> minimum detectable difference {mdd[key]:.3f}")
        print(f"  {label}: {verdict}")
    print()
    if not pass1:
        print("WARNING: positive control 1 failed; question 1 is not interpreted.")
    if not pass2:
        print("WARNING: positive control 2 failed; question 2 is not interpreted.")

    keep = ["Group", "objid", "sample", "quenched", "star_forming", "ssfr", "q_tr", "rij", "rbgg_kpc", "rcen_kpc"]
    roster = win2[keep].copy()
    roster["in_q1"] = roster["objid"].isin(win1["objid"])
    write_text_atomic(paths.SSFR_RELATIONS_ROSTER, roster.to_csv(index=False))
    values.write()


if __name__ == "__main__":
    main()
