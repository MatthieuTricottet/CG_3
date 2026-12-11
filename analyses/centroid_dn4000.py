"""Registered SDSS reference for the proposed Paper IV test (iv) (R-2026-27).

Design calibration only, on the frozen SDSS window cores:
(a) common gradient of the fibre Dn4000 of satellites with log distance to the
    BGG, shared by CG4 and Control4C; half of it sets the minimum effect of
    interest (EMI) of test (iv);
(b) CG4 - Control4C difference of the Dn4000 slope with log distance to the
    quartet isobarycentre, with its host-bootstrap SD (the SE used for power).
Same host bootstrap, seed and controls as R-2026-25/26.
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import ValueStore
from cg3.structure import host_bootstrap_ols, slope_contrast

sys.path.insert(0, str(paths.ANALYSES_DIR))
from shape_distance import CONTROLS, add_core_distances  # noqa: E402
from size_shape import ARMS, MDD_FACTOR, N_BOOT, SEED, fmt, load_sample  # noqa: E402

EMI_SSFR_PROVISIONAL = 0.27  # dex per dex, provisional EMI of test (iv) in log sSFR (draft v0.3)


def interval(beta: np.ndarray, boots: np.ndarray, idx: int) -> tuple[float, float, float]:
    lo, hi = np.nanquantile(boots[:, idx], [0.025, 0.975])
    return float(beta[idx]), float(lo), float(hi)


def main() -> None:
    values = ValueStore("claude_centroid_dn4000", source=__file__)
    df, _ = add_core_distances(load_sample())
    df["d4"] = df["d4000_n"]

    hosts = pd.Index(df["Group"].unique())
    rng = np.random.default_rng(SEED)
    weights = rng.multinomial(len(hosts), np.full(len(hosts), 1.0 / len(hosts)), size=N_BOOT)

    ok = df["dn4000_valid"] & df[CONTROLS].notna().all(axis=1) & np.isfinite(df["x_bgg"])
    parent = df[ok].copy()
    win = df[ok & df["in_window"] & df["sample"].isin(ARMS)].copy()
    if not np.isfinite(win["x_cen"]).all():
        raise ValueError("a window satellite has no isobarycentre distance")

    print("=" * 96)
    print("R-2026-27 - SDSS reference of the proposed Paper IV test (iv): fibre Dn4000 versus distance")
    print("=" * 96)
    print(f"Host bootstrap: {N_BOOT} draws over {len(hosts)} Lim hosts, seed {SEED}; 95% percentile intervals.")
    print(f"Controls (R-2026-25): {', '.join(CONTROLS)}")
    print()
    for arm, tag in (("CG4", "cg"), ("Control4C", "ctrl")):
        sub = win[win["sample"].eq(arm)]
        values.add_count(f"cdn_n_{tag}", len(sub))
        values.add_count(f"cdn_cores_{tag}", sub["Group"].nunique())
        values.add(f"cdn_med_d4_{tag}", float(sub["d4"].median()), 2, note=f"{arm} median Dn4000")
        print(f"  {arm:9s}: {len(sub):4d} satellites in {sub['Group'].nunique():3d} cores, "
              f"median Dn4000 {sub['d4'].median():.3f}, fraction Dn4000 >= 1.6 {100 * sub['d4'].ge(1.6).mean():.1f}%")
    print()

    # --- Positive control: older satellites near the BGG across the parent ----------------
    b, bo, sing = host_bootstrap_ols(parent, "d4", ["x_bgg", *CONTROLS], hosts, weights)
    pc = interval(b, bo, 1)
    values.add_count("cdn_posctrl_n", len(parent))
    values.add_estimate("cdn_posctrl_slope", *pc, 3, note="Dn4000 per dex of R_BGG, all parent satellites")
    pass_pc = pc[2] < 0
    print(f"Positive control, {len(parent)} parent satellites: dDn4000/dlog R_BGG = {fmt(pc)}  -> "
          f"{'PASSED' if pass_pc else 'FAILED'} (expected < 0); singular draws {sing}")
    print()

    # --- (a) common gradient toward the BGG in the window -------------------------------
    xb0 = float(win["x_bgg"].median())
    win["xb"] = win["x_bgg"] - xb0
    b, bo, sing = host_bootstrap_ols(win, "d4", ["is_cg", "xb", *CONTROLS], hosts, weights)
    common = interval(b, bo, 2)
    values.add_estimate("cdn_bgg_common", *common, 3, note="(a) common Dn4000 slope per dex of R_BGG, window")
    print(f"(a) Common gradient toward the BGG (window, both arms): {fmt(common)} Dn4000 per dex; "
          f"singular draws {sing}")
    anchored = pass_pc and (common[2] < 0 or common[1] > 0)
    if anchored:
        emi = 0.5 * abs(common[0])
        print(f"    EMI of test (iv) = half of |common gradient| = {emi:.4f} Dn4000 per dex")
    else:
        sub = win[win["ssfr_valid"]]
        bs, _, _ = host_bootstrap_ols(sub, "d4", ["sSFR"], hosts, weights[:1])
        conv = abs(float(bs[1]))
        emi = EMI_SSFR_PROVISIONAL * conv
        values.add("cdn_conversion_slope", float(bs[1]), 3, signed=True, note="OLS Dn4000 per dex of sSFR")
        print(f"    Gradient not anchored (registered fallback): |dDn4000/dlog sSFR| = {conv:.3f} "
              f"({len(sub)} satellites); EMI = {EMI_SSFR_PROVISIONAL} x {conv:.3f} = {emi:.4f} Dn4000 per dex")
    values.add("cdn_emi", emi, 3, note="EMI of test (iv), Dn4000 per dex")
    values.add_text("cdn_emi_source", "common gradient" if anchored else "sSFR conversion")
    print()

    # --- (b) test (iv) contrast in Dn4000 -------------------------------------------------
    xc0 = float(win["x_cen"].median())
    r = slope_contrast(win, "d4", "x_cen", xc0, CONTROLS, hosts, weights)
    for part, what in (("diff", "slope CG4 - Control4C"), ("slope_ctrl", "Control4C slope"),
                       ("slope_cg", "CG4 slope"), ("level", "CG4 - Control4C at centre")):
        values.add_estimate(f"cdn_cen_{part}", *r[part], 3, note=f"(b) Dn4000 vs R_cen: {what}")
    values.add("cdn_cen_sd", r["diff_sd"], 3, note="(b) bootstrap SD of the slope difference")
    values.add("cdn_cen_mdd", MDD_FACTOR * r["diff_sd"], 3, note="(b) minimum detectable slope difference")
    values.add("cdn_cen_centre_kpc", 10 ** xc0, 1, note="median R_cen of the window sample")
    print("(b) Dn4000 = b0 + b1 CG + b2 x + b3 CG x + controls, x = log max(R_cen, 1 kpc) - centre")
    print(f"    N CG4 / Control4C = {r['n_cg']} / {r['n_ctrl']}; centre median R_cen = {10 ** xc0:.1f} kpc")
    print(f"    b3 (slope CG4 - Control4C) = {fmt(r['diff'])} Dn4000 per dex; bootstrap SD {r['diff_sd']:.4f}; "
          f"minimum detectable difference {MDD_FACTOR * r['diff_sd']:.3f}")
    print(f"    Control4C slope {fmt(r['slope_ctrl'])}; CG4 slope {fmt(r['slope_cg'])}; "
          f"b1 at centre {fmt(r['level'])}; singular draws {r['singular']}")
    print(f"    Direction of the SDSS sSFR hint corresponds to b3 < 0; test (iv) statistic would be "
          f"z = -b3/SE = {-r['diff'][0] / r['diff_sd']:+.2f} (descriptive, not a test)")
    print()
    print("Registered use: the EMI and the bootstrap SD replace the provisional values of the Paper IV draft")
    print("(sections 3 and 12); (b) is reported without test value. The Paper III manuscript is not modified.")
    if not pass_pc:
        print("WARNING: positive control failed; the EMI uses the registered sSFR conversion.")
    values.write()


if __name__ == "__main__":
    main()
