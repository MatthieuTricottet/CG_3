"""Registered exploratory size-shape relation of CG4 and Control4C satellites (R-2026-24).

Does the slope of the projected axis ratio b/a with log R_e differ between the
satellites of exact CG4 and Control4C cores in the common 94-219 kpc window?
Asked after a talk on the b/a - R_e anticorrelation at z > 6.5 (Westcott et al.
2024, arXiv:2412.14970). Primary measures: DR9 Tractor b/a = (1 - e) / (1 + e)
and R_e = shape_r (half-light radius along the major axis) in proper kpc;
replication with SDSS fracDeV-weighted model b/a and Petrosian R50.
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from cg3 import paths
from cg3.latex_values import ValueStore, write_text_atomic
from cg3.structure import (
    effective_radius_kpc,
    host_bootstrap_ols,
    sdss_axis_ratio,
    slope_contrast,
    tractor_axis_ratio,
)

sys.path.insert(0, str(paths.ANALYSES_DIR))
from structure_isolation import load_parent_satellites_structure  # noqa: E402

COVARIATES = ["log_rij", "log_rbgg", "log_mass", "log_nelig", "logM180", "z"]
ARMS = ("CG4", "Control4C")
N_BOOT = 3999
SEED = 20261211
MDD_FACTOR = 2.8  # 80 % power at 5 % two-sided


def load_sample() -> pd.DataFrame:
    """Parent satellites with Tractor and SDSS axis ratios and sizes."""
    df = load_parent_satellites_structure()
    photo = pd.read_csv(paths.WP0_FETCHED / "sdss_photo_shape.csv", dtype={"objid": str})
    photo = photo.drop_duplicates("objid")[["objid", "deVAB_r", "expAB_r", "fracDeV_r", "petroR50_r"]]
    df = df.merge(photo, on="objid", how="left", validate="1:1")

    df["q_tr"] = tractor_axis_ratio(df["e_tractor"])
    df["x_tr"] = np.log10(df["re_kpc"].where(df["re_kpc"] > 0))
    df["q_sdss"] = sdss_axis_ratio(df["deVAB_r"], df["expAB_r"], df["fracDeV_r"])
    r50 = df["petroR50_r"].where(df["petroR50_r"] > 0)
    df["r50_kpc"] = effective_radius_kpc(r50, df["z"])
    df["x_sdss"] = np.log10(df["r50_kpc"])
    df["q_flag"] = df["quenched"].astype(float)
    return df


def raw_slope(frame: pd.DataFrame, y_col: str, x_col: str) -> float:
    """Unadjusted OLS slope of y on x."""
    x = frame[x_col].to_numpy(dtype=float)
    y = frame[y_col].to_numpy(dtype=float)
    return float(np.polyfit(x, y, 1)[0])


def fmt(t: tuple[float, float, float], d: int = 3) -> str:
    return f"{t[0]:+.{d}f} [{t[1]:+.{d}f}, {t[2]:+.{d}f}]"


def main() -> None:
    values = ValueStore("claude_size_shape", source=__file__)
    df = load_sample()

    hosts = pd.Index(df["Group"].unique())
    rng = np.random.default_rng(SEED)
    weights = rng.multinomial(len(hosts), np.full(len(hosts), 1.0 / len(hosts)), size=N_BOOT)

    usable = (
        df["free_shape"] & df["ssfr_valid"] & np.isfinite(df["q_tr"]) & np.isfinite(df["x_tr"])
        & df[COVARIATES].notna().all(axis=1)
    )
    parent = df[usable].copy()
    in_arms = df["in_window"] & df["sample"].isin(ARMS)
    win = parent[parent["in_window"] & parent["sample"].isin(ARMS)].copy()
    x0 = float(win["x_tr"].median())
    df["in_primary"] = usable & in_arms

    print("R-2026-24 - b/a versus log R_e of CG4 and Control4C satellites (exploratory)")
    print("=" * 78)
    print(f"Host bootstrap: {N_BOOT} draws over {len(hosts)} Lim hosts, seed {SEED}; 95% percentile intervals.")
    print()

    # --- Sample ---------------------------------------------------------------
    print("Sample (window 94-219 kpc, exact cores, satellites, free Tractor shape, valid sSFR)")
    for arm, tag in (("CG4", "cg"), ("Control4C", "ctrl")):
        sub = win[win["sample"].eq(arm)]
        matched = df[in_arms & df["sample"].eq(arm) & df["tractor_matched"]]
        n_rex_psf = int(matched["tractor_type"].isin(["REX", "PSF"]).sum())
        values.add_count(f"szsh_n_{tag}", len(sub))
        values.add_count(f"szsh_hosts_{tag}", sub["Group"].nunique())
        values.add_count(f"szsh_rex_psf_{tag}", n_rex_psf, note=f"{arm} window satellites typed REX or PSF")
        values.add_count(f"szsh_matched_{tag}", len(matched))
        values.add(f"szsh_med_re_{tag}", float(sub["re_kpc"].median()), 2, note=f"{arm} median R_e [kpc]")
        values.add(f"szsh_med_q_{tag}", float(sub["q_tr"].median()), 2, note=f"{arm} median Tractor b/a")
        print(f"  {arm:9s}: {len(sub):4d} satellites in {sub['Group'].nunique():3d} cores "
              f"({int(sub['quenched'].sum())} quenched); REX/PSF excluded {n_rex_psf}/{len(matched)} "
              f"({100 * n_rex_psf / len(matched):.1f}%); median R_e = {sub['re_kpc'].median():.2f} kpc, "
              f"median b/a = {sub['q_tr'].median():.3f}")
    print(f"  Centre of log R_e: median of the window sample, {x0:+.3f} (R_e = {10 ** x0:.2f} kpc)")
    values.add("szsh_re_centre", 10 ** x0, 2, note="R_e [kpc] at which the level difference is evaluated")
    print()

    # --- Convention check (iii): shape_r is a major-axis radius ------------------
    conv = df[df["free_shape"] & np.isfinite(df["q_tr"]) & df["petroR50_r"].gt(0)].copy()
    conv["ratio"] = conv["shape_r"] / conv["petroR50_r"]
    conv["q_bin"] = pd.qcut(conv["q_tr"], 5)
    rho_conv = float(spearmanr(conv["q_tr"], conv["ratio"]).statistic)
    values.add("szsh_conv_rho", rho_conv, 2, signed=True, note="Spearman b/a vs shape_r/petroR50_r, parent")
    print(f"(iii) Convention check, {len(conv)} parent satellites: median shape_r / petroR50_r by b/a quintile")
    for interval_, med in conv.groupby("q_bin", observed=True)["ratio"].median().items():
        print(f"      b/a in {interval_}: {med:.3f}")
    print(f"      Spearman rho(b/a, ratio) = {rho_conv:+.3f}  (expected < 0 if shape_r is a major-axis radius)")
    print()

    # --- Positive control (i): negative slope across the parent ------------------
    b_pc, boot_pc, _ = host_bootstrap_ols(parent, "q_tr", ["x_tr", *COVARIATES], hosts, weights)
    b_pcq, boot_pcq, _ = host_bootstrap_ols(parent, "q_tr", ["x_tr", "q_flag", *COVARIATES], hosts, weights)
    pc = (float(b_pc[1]), *map(float, np.nanquantile(boot_pc[:, 1], [0.025, 0.975])))
    pcq = (float(b_pcq[1]), *map(float, np.nanquantile(boot_pcq[:, 1], [0.025, 0.975])))
    values.add_count("szsh_parent_n", len(parent))
    values.add_estimate("szsh_posctrl_slope", *pc, 3, note="d(b/a)/dlog R_e, all parent satellites, R-2026-09 covariates")
    values.add_estimate("szsh_posctrl_slope_q", *pcq, 3, note="same, with the quenched indicator")
    passed = pc[2] < 0
    print(f"(i) Positive control, {len(parent)} parent satellites in {parent['Group'].nunique()} cores:")
    print(f"    d(b/a)/dlog R_e at fixed covariates     = {fmt(pc)}  -> {'PASSED' if passed else 'FAILED'} (expected < 0)")
    print(f"    same with the quenched indicator          = {fmt(pcq)}  (descriptive)")
    print()

    # --- Descriptive: raw slopes and Spearman by arm -----------------------------
    print("Descriptive, by arm (no covariates)")
    for arm, tag in (("CG4", "cg"), ("Control4C", "ctrl")):
        sub = win[win["sample"].eq(arm)]
        s_raw = raw_slope(sub, "q_tr", "x_tr")
        rho = float(spearmanr(sub["q_tr"], sub["x_tr"]).statistic)
        values.add(f"szsh_raw_slope_{tag}", s_raw, 3, signed=True, note=f"{arm} raw d(b/a)/dlog R_e")
        values.add(f"szsh_rho_{tag}", rho, 2, signed=True, note=f"{arm} Spearman b/a vs R_e")
        print(f"  {arm:9s}: raw slope d(b/a)/dlog R_e = {s_raw:+.3f}, Spearman rho = {rho:+.3f}")
    print()

    # --- Primary contrast and declared variants -----------------------------------
    clean = win[win["fracflux_r"].lt(0.05)]
    sdss = win[np.isfinite(win["q_sdss"]) & np.isfinite(win["x_sdss"])]
    x0_sdss = float(sdss["x_sdss"].median())
    fits = [
        ("primary", "Primary (Tractor, all, + Q)", win, "q_tr", "x_tr", x0, ["q_flag"]),
        ("quenched", "Quenched only (Tractor)", win[win["quenched"]], "q_tr", "x_tr", x0, []),
        ("sf", "Star-forming only (Tractor)", win[win["star_forming"]], "q_tr", "x_tr", x0, []),
        ("clean", "fracflux_r < 0.05 (Tractor, + Q)", clean, "q_tr", "x_tr", x0, ["q_flag"]),
        ("sdss", "SDSS b/a and Petrosian R50 (+ Q)", sdss, "q_sdss", "x_sdss", x0_sdss, ["q_flag"]),
    ]
    print("Contrast: b/a = b0 + b1 CG + b2 x + b3 CG x [+ g Q] + covariates, x = log R_e - centre")
    print(f"{'model':34s} {'N CG/Ctrl':>10s}  {'b3 = slope CG - Ctrl':>26s}  {'slope Ctrl':>24s}  "
          f"{'slope CG':>24s}  {'b1 (level at centre)':>24s}")
    results = {}
    for tag, label, frame, ycol, xcol, centre, extra in fits:
        r = slope_contrast(frame, ycol, xcol, centre, [*extra, *COVARIATES], hosts, weights)
        results[tag] = r
        values.add_count(f"szsh_{tag}_n_cg", r["n_cg"])
        values.add_count(f"szsh_{tag}_n_ctrl", r["n_ctrl"])
        values.add_estimate(f"szsh_{tag}_diff", *r["diff"], 3, note=f"{label}: slope CG4 - Control4C per dex R_e")
        values.add_estimate(f"szsh_{tag}_slope_ctrl", *r["slope_ctrl"], 3, note=f"{label}: Control4C slope")
        values.add_estimate(f"szsh_{tag}_slope_cg", *r["slope_cg"], 3, note=f"{label}: CG4 slope")
        values.add_estimate(f"szsh_{tag}_level", *r["level"], 3, note=f"{label}: CG4 - Control4C b/a at centre")
        print(f"{label:34s} {r['n_cg']:4d}/{r['n_ctrl']:<5d}  {fmt(r['diff']):>26s}  {fmt(r['slope_ctrl']):>24s}  "
              f"{fmt(r['slope_cg']):>24s}  {fmt(r['level']):>24s}   singular={r['singular']}")
    print(f"  SDSS centre: R50 = {10 ** x0_sdss:.2f} kpc")
    print()

    # --- Sensitivity (ii): minimum detectable difference -------------------------
    mdd = MDD_FACTOR * results["primary"]["diff_sd"]
    values.add("szsh_primary_mdd", mdd, 3, note="2.8 x bootstrap SD of the primary slope difference")
    values.add_count("szsh_singular", max(r["singular"] for r in results.values()))
    p = results["primary"]["diff"]
    excludes_zero = p[1] > 0 or p[2] < 0
    print(f"(ii) Minimum detectable slope difference (80% power, 5% two-sided): {mdd:.3f} per dex of R_e")
    print()
    print("Decision rule (registered): "
          + ("primary interval excludes zero -> exploratory hint, to be tested only in a pre-registered DESI test."
             if excludes_zero else
             f"primary interval includes zero -> no slope difference larger than ~{mdd:.2f} per dex is detectable."))
    if not passed:
        print("WARNING: positive control failed; the contrast is not interpreted.")

    keep = ["Group", "objid", "sample", "in_window", "in_primary", "quenched", "star_forming", "log_mass", "z",
            "tractor_type", "shape_r", "re_kpc", "e_tractor", "q_tr", "fracflux_r",
            "petroR50_r", "r50_kpc", "q_sdss"]
    write_text_atomic(paths.SIZE_SHAPE_ROSTER, df.loc[in_arms, keep].to_csv(index=False))
    values.write()


if __name__ == "__main__":
    main()
