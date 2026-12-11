"""Registered exploratory b/a gradient with distance to the BGG and to the core isobarycentre (R-2026-25).

Does the gradient of the Tractor axis ratio b/a of satellites with projected
distance, to the BGG or to the unweighted isobarycentre of the four core
members (RA_Bary, Dec_Bary of the Paper II CG4 and Control4C group tables),
differ between exact CG4 and Control4C cores of the 94-219 kpc window?
Same satellites, axis ratio and host bootstrap as R-2026-24.
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from cg3 import paths
from cg3.latex_values import ValueStore, write_text_atomic
from cg3.structure import host_bootstrap_ols, slope_contrast, unit_mean_radec

sys.path.insert(0, str(paths.ANALYSES_DIR))
sys.path.insert(0, str(paths.BRAINSTORM_DIR / "gemini_tests"))
from size_shape import ARMS, COVARIATES as SIZE_SHAPE_COVARIATES, MDD_FACTOR, N_BOOT, SEED, fmt, load_sample  # noqa: E402
from verif_donnees_gemini import ang_sep_rad, da_kpc  # noqa: E402

CONTROLS = ["log_rij", "log_mass", "log_nelig", "logM180", "z"]  # R-2026-09 set without log R_BGG
MEMBER_COLUMNS = ["bgg_objid", "sat1_objid", "sat2_objid", "sat3_objid"]
DISTANCES = (("bgg", "R_BGG", "x_bgg"), ("cen", "R_cen", "x_cen"))


def quartet_barycentres() -> pd.DataFrame:
    """RA_Bary, Dec_Bary of the Paper II quartet tables, keyed by exact_uid."""
    frames = []
    for arm in ARMS:
        table = pd.read_csv(paths.PAPER2_DATA / f"{arm}_Groups.csv", usecols=["Group", "RA_Bary", "Dec_Bary"])
        if table["Group"].duplicated().any():
            raise ValueError(f"{arm}_Groups.csv has duplicated Group identifiers")
        table["exact_uid"] = arm + "_" + table["Group"].astype(str)
        frames.append(table[["exact_uid", "RA_Bary", "Dec_Bary"]])
    return pd.concat(frames, ignore_index=True)


def barycentre_check(cores: pd.DataFrame, galaxies: pd.DataFrame) -> pd.Series:
    """Separation (arcsec) between RA_Bary and the isobarycentre of the four frozen members."""
    pos = galaxies.set_index(["Group", "objid"])[["RA", "Dec"]]
    seps = {}
    for _, core in cores.iterrows():
        members = pos.loc[[(core["Group"], core[c]) for c in MEMBER_COLUMNS]]
        ra, dec = unit_mean_radec(members["RA"], members["Dec"])
        seps[core["Group"]] = float(np.rad2deg(ang_sep_rad(ra, dec, core["RA_Bary"], core["Dec_Bary"])) * 3600.0)
    return pd.Series(seps, name="sep_arcsec")


def add_core_distances(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series]:
    """Add the distance to the quartet isobarycentre for the exact window cores.

    Adds ``rcen_kpc`` (NaN outside the exact CG4 and Control4C window cores),
    ``x_bgg`` = log max(R_BGG, 1 kpc) and ``x_cen`` = log max(R_cen, 1 kpc).
    Also returns the separation (arcsec) between the Paper II isobarycentre and
    that of the four frozen members, per core.
    """
    cores = pd.read_csv(paths.PARENT_CORES, dtype={c: str for c in [*MEMBER_COLUMNS, "exact_uid"]},
                        usecols=["Group", "exact_uid", "sample", "in_window", *MEMBER_COLUMNS])
    cores = cores[cores["in_window"] & cores["sample"].isin(ARMS)].merge(
        quartet_barycentres(), on="exact_uid", how="left", validate="1:1")
    galaxies = pd.read_csv(paths.PARENT_GALAXIES, dtype={"objid": str}, usecols=["Group", "objid", "RA", "Dec"])
    galaxies = galaxies.drop_duplicates(["Group", "objid"])
    seps = barycentre_check(cores, galaxies)

    df = df.merge(cores[["Group", "RA_Bary", "Dec_Bary"]], on="Group", how="left", validate="m:1")
    df["rcen_kpc"] = ang_sep_rad(df["RA"], df["Dec"], df["RA_Bary"], df["Dec_Bary"]) * da_kpc(df["zq"])
    df["x_bgg"] = df["log_rbgg"]
    df["x_cen"] = np.log10(np.maximum(df["rcen_kpc"], 1.0))
    return df, seps


def main() -> None:
    values = ValueStore("claude_shape_distance", source=__file__)
    df, seps = add_core_distances(load_sample())

    hosts = pd.Index(df["Group"].unique())
    rng = np.random.default_rng(SEED)
    weights = rng.multinomial(len(hosts), np.full(len(hosts), 1.0 / len(hosts)), size=N_BOOT)

    # Same satellites as R-2026-24.
    usable = (
        df["free_shape"] & df["ssfr_valid"] & np.isfinite(df["q_tr"]) & np.isfinite(df["x_tr"])
        & df[SIZE_SHAPE_COVARIATES].notna().all(axis=1)
    )
    parent = df[usable].copy()
    win = parent[parent["in_window"] & parent["sample"].isin(ARMS)].copy()
    if not np.isfinite(win["x_cen"]).all():
        raise ValueError("a window satellite has no isobarycentre distance")

    print("R-2026-25 - b/a versus distance to the BGG and to the core isobarycentre (exploratory)")
    print("=" * 86)
    print(f"Host bootstrap: {N_BOOT} draws over {len(hosts)} Lim hosts, seed {SEED}; 95% percentile intervals.")
    print()
    print(f"Isobarycentre check, {len(seps)} exact window cores: RA_Bary/Dec_Bary vs isobarycentre of the four "
          f"frozen members, max separation {seps.max():.4f} arcsec")
    values.add("shdist_bary_check_max_arcsec", float(seps.max()), 4, note="max separation, Paper II vs frozen members")
    print()

    # --- Sample and geometry --------------------------------------------------------
    print("Sample (same as R-2026-24) and geometry")
    rho_dist = float(spearmanr(win["x_bgg"], win["x_cen"]).statistic)
    values.add("shdist_rho_bgg_cen", rho_dist, 2, signed=True, note="Spearman log R_BGG vs log R_cen, window")
    for arm, tag in (("CG4", "cg"), ("Control4C", "ctrl")):
        sub = win[win["sample"].eq(arm)]
        rb = float((sub["rbgg_kpc"] / sub["rij"]).median())
        rc = float((sub["rcen_kpc"] / sub["rij"]).median())
        values.add_count(f"shdist_n_{tag}", len(sub))
        values.add(f"shdist_med_rbgg_rij_{tag}", rb, 2, note=f"{arm} median R_BGG / <R_ij>")
        values.add(f"shdist_med_rcen_rij_{tag}", rc, 2, note=f"{arm} median R_cen / <R_ij>")
        rho_b = float(spearmanr(sub["q_tr"], sub["x_bgg"]).statistic)
        rho_c = float(spearmanr(sub["q_tr"], sub["x_cen"]).statistic)
        values.add(f"shdist_rho_bgg_{tag}", rho_b, 2, signed=True, note=f"{arm} Spearman b/a vs R_BGG")
        values.add(f"shdist_rho_cen_{tag}", rho_c, 2, signed=True, note=f"{arm} Spearman b/a vs R_cen")
        print(f"  {arm:9s}: {len(sub):4d} satellites in {sub['Group'].nunique():3d} cores; median R_BGG = "
              f"{sub['rbgg_kpc'].median():5.1f} kpc ({rb:.2f} <R_ij>), median R_cen = {sub['rcen_kpc'].median():5.1f} kpc "
              f"({rc:.2f} <R_ij>); Spearman b/a vs R_BGG {rho_b:+.3f}, vs R_cen {rho_c:+.3f}")
    print(f"  Spearman log R_BGG vs log R_cen (window, both arms): {rho_dist:+.3f}")
    print()

    # --- Positive control (i) ---------------------------------------------------------
    pq = parent[parent["quenched"]]
    b_pc, boot_pc, _ = host_bootstrap_ols(pq, "q_tr", ["x_bgg", *CONTROLS], hosts, weights)
    pc = (float(b_pc[1]), *map(float, np.nanquantile(boot_pc[:, 1], [0.025, 0.975])))
    values.add_count("shdist_posctrl_n", len(pq))
    values.add_estimate("shdist_posctrl_slope", *pc, 3, note="d(b/a)/dlog R_BGG, quenched parent satellites")
    passed = pc[2] < 0
    print(f"(i) Positive control, {len(pq)} quenched parent satellites in {pq['Group'].nunique()} cores:")
    print(f"    d(b/a)/dlog R_BGG = {fmt(pc)}  -> {'PASSED' if passed else 'FAILED'} (expected < 0, rounder inward)")
    print()

    # --- Contrasts ------------------------------------------------------------------------
    print("Contrast: b/a = b0 + b1 CG + b2 x + b3 CG x [+ g Q] + controls, x = log max(R, 1 kpc) - centre")
    print(f"{'model':30s} {'N CG/Ctrl':>10s}  {'b3 = slope CG - Ctrl':>26s}  {'slope Ctrl':>24s}  "
          f"{'slope CG':>24s}  {'b1 (level at centre)':>24s}")
    results = {}
    for dtag, dname, xcol in DISTANCES:
        x0 = float(win[xcol].median())
        values.add(f"shdist_{dtag}_centre_kpc", 10 ** x0, 1, note=f"median {dname} [kpc], window")
        fits = [
            ("all", f"{dname}: all (+ Q)", win, ["q_flag"]),
            ("q", f"{dname}: quenched", win[win["quenched"]], []),
            ("sf", f"{dname}: star-forming", win[win["star_forming"]], []),
        ]
        for ftag, label, frame, extra in fits:
            r = slope_contrast(frame, "q_tr", xcol, x0, [*extra, *CONTROLS], hosts, weights)
            results[(dtag, ftag)] = r
            key = f"shdist_{dtag}_{ftag}"
            values.add_count(f"{key}_n_cg", r["n_cg"])
            values.add_count(f"{key}_n_ctrl", r["n_ctrl"])
            values.add_estimate(f"{key}_diff", *r["diff"], 3, note=f"{label}: slope CG4 - Control4C per dex")
            values.add_estimate(f"{key}_slope_ctrl", *r["slope_ctrl"], 3, note=f"{label}: Control4C slope")
            values.add_estimate(f"{key}_slope_cg", *r["slope_cg"], 3, note=f"{label}: CG4 slope")
            values.add_estimate(f"{key}_level", *r["level"], 3, note=f"{label}: CG4 - Control4C b/a at centre")
            print(f"{label:30s} {r['n_cg']:4d}/{r['n_ctrl']:<5d}  {fmt(r['diff']):>26s}  {fmt(r['slope_ctrl']):>24s}  "
                  f"{fmt(r['slope_cg']):>24s}  {fmt(r['level']):>24s}   singular={r['singular']}")
        print(f"  centre: median {dname} = {10 ** x0:.1f} kpc")
    values.add_count("shdist_singular", max(r["singular"] for r in results.values()))
    print()

    # --- Sensitivity (ii) and decision rule ---------------------------------------------
    hints = []
    for dtag, dname, _ in DISTANCES:
        mdd = MDD_FACTOR * results[(dtag, "all")]["diff_sd"]
        values.add(f"shdist_{dtag}_mdd", mdd, 3, note=f"2.8 x bootstrap SD of the {dname} slope difference")
        lo, hi = results[(dtag, "all")]["diff"][1:]
        print(f"(ii) {dname}: minimum detectable slope difference (80% power, 5% two-sided) = {mdd:.3f} per dex")
        if lo > 0 or hi < 0:
            hints.append(dname)
    print()
    print("Decision rule (registered): "
          + (f"interval excludes zero for {', '.join(hints)} -> exploratory hint (two distances, no correction), "
             "to be tested only in a pre-registered DESI test." if hints else
             "both primary intervals include zero -> report the minimum detectable differences."))
    if not passed:
        print("WARNING: positive control failed; the contrasts are not interpreted.")

    keep = ["Group", "objid", "sample", "quenched", "star_forming", "rij", "rbgg_kpc", "rcen_kpc", "q_tr"]
    write_text_atomic(paths.SHAPE_DISTANCE_ROSTER, win[keep].to_csv(index=False))
    values.write()


if __name__ == "__main__":
    main()
