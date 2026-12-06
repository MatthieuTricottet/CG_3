"""R-2026-13: ALFALFA vs FASHI DR2 cross-survey validation and H I Tobit sensitivity audit.

Uses only the frozen tables already produced by R-2026-08/10 (zero network queries):
  1. Direct cross-telescope mass calibration on the 483 cores in ALFALFA ∩ FASHI DR2
     (260 mutual detections) and empirical censoring validation on the 38 ALFALFA
     non-detections newly detected by deeper FASHI DR2.
  2. Pre-specified Tobit sensitivity suite (separately in ALFALFA and FASHI DR2):
     W50 = 150 km/s, W50 = 300 km/s, adding halo mass log10(M180), excluding
     intra-quartet ambiguous detections, and compactness slope in Control4C alone.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from cg3 import paths
from cg3.hi import fit_tobit_left
from cg3.latex_values import ValueStore, write_text_atomic

N_BOOT = 3999
SEED = 20261205


def host_bootstrap_tobit(
    frame: pd.DataFrame,
    y_col: str,
    det_col: str,
    predictors: list[str],
    draws: np.ndarray,
    host_index: pd.Index,
) -> tuple[float, float, float, int]:
    """Host-weighted left-censored Tobit estimate and 95% percentile CI on predictors[0]."""
    sub = frame[[y_col, det_col, "Group", *predictors]].dropna().reset_index(drop=True)
    X = np.column_stack([np.ones(len(sub)), sub[predictors].to_numpy(dtype=float)])
    y = sub[y_col].to_numpy(dtype=float)
    det = sub[det_col].to_numpy(dtype=bool)

    beta0, sigma0, ok0 = fit_tobit_left(y, det, X)
    if not ok0:
        raise RuntimeError(f"Primary Tobit fit failed on {predictors[0]}")
    est = float(beta0[1])

    host_pos = host_index.get_indexer(sub["Group"].to_numpy())
    if np.any(host_pos < 0):
        raise ValueError("Host missing from host_index")

    boots = np.full(len(draws), np.nan)
    n_fail = 0
    for b in range(len(draws)):
        w = draws[b, host_pos].astype(float)
        if np.sum(w > 0) <= X.shape[1] + 2:
            n_fail += 1
            continue
        beta, _, ok = fit_tobit_left(y, det, X, sample_weight=w, init=np.append(beta0, np.log(sigma0)))
        if ok:
            boots[b] = beta[1]
        else:
            n_fail += 1
    lo, hi = np.nanquantile(boots, [0.025, 0.975])
    return est, float(lo), float(hi), n_fail


def main() -> None:
    values = ValueStore("gemini_hi_validation", source=__file__)

    hi = pd.read_csv(paths.HI_ROSTER)
    cores = pd.read_csv(paths.PARENT_CORES, usecols=["Group", "logM180", "n_elig", "zq"])
    # Attach log_aunion from core geometry? Wait: check if log_aunion is in HI_ROSTER or recompute cleanly
    # Let's check exact covariates from hi_cores.py!
    from cg3.hi import union_area_4discs_arcmin2

    sats = pd.read_csv(paths.PARENT_GALAXIES, usecols=["Group", "RA", "Dec", "objid"], dtype={"objid": str})
    pcores = pd.read_csv(paths.PARENT_CORES, dtype={c: str for c in ("bgg_objid", "sat1_objid", "sat2_objid", "sat3_objid")})
    # Compute exact union area per core (same as hi_cores.py)
    pos_map = sats.drop_duplicates("objid").set_index("objid")[["RA", "Dec"]]
    aunion = {}
    for row in pcores.itertuples(index=False):
        ids = [row.bgg_objid, row.sat1_objid, row.sat2_objid, row.sat3_objid]
        ras = np.array([pos_map.at[i, "RA"] for i in ids], dtype=float)
        decs = np.array([pos_map.at[i, "Dec"] for i in ids], dtype=float)
        aunion[int(row.Group)] = union_area_4discs_arcmin2(ras, decs, 90.0)

    hi = hi.merge(cores, on="Group", how="left", validate="m:1")
    hi["log_rij"] = np.log10(hi["rij"].to_numpy(dtype=float))
    hi["log_nelig"] = np.log10(hi["n_elig"].to_numpy(dtype=float))
    hi["log_aunion"] = np.log10(hi["Group"].map(aunion).to_numpy(dtype=float))
    hi["is_cg"] = hi["sample"].eq("CG4").astype(float)

    # ------------------------------------------------------------------ Part 1: Cross-survey overlap
    alf = hi[hi.survey == "alfalfa"].set_index("Group")
    fas = hi[hi.survey == "fashi_dr2"].set_index("Group")
    ov_mask = alf.in_footprint & fas.in_footprint
    ov_groups = alf.index[ov_mask]
    a_ov = alf.loc[ov_groups]
    f_ov = fas.loc[ov_groups]

    both_det = a_ov.detected & f_ov.detected
    both_det_unamb = both_det & (~a_ov.has_ambiguous) & (~f_ov.has_ambiguous)
    alf_undet_fas_det = (~a_ov.detected) & f_ov.detected
    alf_det_fas_undet = a_ov.detected & (~f_ov.detected)
    both_undet = (~a_ov.detected) & (~f_ov.detected)

    values.add_count("hiv_ov_cores", int(len(ov_groups)))
    values.add_count("hiv_ov_both_det", int(both_det.sum()))
    values.add_count("hiv_ov_both_det_unamb", int(both_det_unamb.sum()))
    values.add_count("hiv_ov_alf_undet_fas_det", int(alf_undet_fas_det.sum()))
    values.add_count("hiv_ov_alf_det_fas_undet", int(alf_det_fas_undet.sum()))
    values.add_count("hiv_ov_both_undet", int(both_undet.sum()))

    # Mass agreement on mutual detections
    diff_all = (f_ov.loc[both_det, "log_mhi_obs"] - a_ov.loc[both_det, "log_mhi_obs"]).to_numpy(dtype=float)
    med_all = float(np.median(diff_all))
    mad_all = float(1.4826 * np.median(np.abs(diff_all - med_all)))
    rho_all = float(spearmanr(a_ov.loc[both_det, "log_mhi_obs"], f_ov.loc[both_det, "log_mhi_obs"]).statistic)

    diff_unamb = (f_ov.loc[both_det_unamb, "log_mhi_obs"] - a_ov.loc[both_det_unamb, "log_mhi_obs"]).to_numpy(dtype=float)
    med_unamb = float(np.median(diff_unamb))
    mad_unamb = float(1.4826 * np.median(np.abs(diff_unamb - med_unamb)))
    rho_unamb = float(
        spearmanr(a_ov.loc[both_det_unamb, "log_mhi_obs"], f_ov.loc[both_det_unamb, "log_mhi_obs"]).statistic
    )

    values.add("hiv_mass_diff_med", med_all, 3, signed=True)
    values.add("hiv_mass_diff_mad", mad_all, 3)
    values.add("hiv_mass_rho", rho_all, 3)
    values.add("hiv_mass_diff_unamb_med", med_unamb, 3, signed=True)
    values.add("hiv_mass_diff_unamb_mad", mad_unamb, 3)
    values.add("hiv_mass_unamb_rho", rho_unamb, 3)

    # Empirical censoring validation: ALFALFA non-detections detected by FASHI DR2
    lim_ratio = (
        f_ov.loc[alf_undet_fas_det, "log_mhi_obs"] - a_ov.loc[alf_undet_fas_det, "log_mhi_lim"]
    ).to_numpy(dtype=float)
    n_below = int(np.sum(lim_ratio <= 0.0))
    n_within_015 = int(np.sum(lim_ratio <= 0.15))
    q25, med_r, q75 = [float(x) for x in np.quantile(lim_ratio, [0.25, 0.50, 0.75])]

    values.add_count("hiv_lim_below_n", n_below)
    values.add_percent("hiv_lim_below_pct", n_below / len(lim_ratio), 1)
    values.add_percent("hiv_lim_within015_pct", n_within_015 / len(lim_ratio), 1)
    values.add("hiv_lim_ratio_med", med_r, 2, signed=True)
    values.add("hiv_lim_ratio_q25", q25, 2, signed=True)
    values.add("hiv_lim_ratio_q75", q75, 2, signed=True)

    print("=== Part 1: ALFALFA vs FASHI DR2 Cross-Survey Validation ===")
    print(f"Overlap footprint cores: {len(ov_groups)} | both det={int(both_det.sum())} "
          f"(both unamb={int(both_det_unamb.sum())}), ALF-undet/FAS-det={int(alf_undet_fas_det.sum())}, "
          f"ALF-det/FAS-undet={int(alf_det_fas_undet.sum())}, both undet={int(both_undet.sum())}")
    print(f"Mutual detections (N={len(diff_all)}): median(log M_FAS - log M_ALF) = {med_all:+.3f} dex, "
          f"sigma_MAD = {mad_all:.3f} dex, Spearman rho = {rho_all:.3f}")
    print(f"Mutual unambiguous (N={len(diff_unamb)}): median = {med_unamb:+.3f} dex, "
          f"sigma_MAD = {mad_unamb:.3f} dex, Spearman rho = {rho_unamb:.3f}")
    print(f"Censoring test (N={len(lim_ratio)} ALF undet -> FAS det): "
          f"M_FAS <= M_lim_ALF: {n_below}/{len(lim_ratio)} ({n_below/len(lim_ratio):.1%}), "
          f"<= +0.15 dex: {n_within_015}/{len(lim_ratio)} ({n_within_015/len(lim_ratio):.1%}), "
          f"median log(M_FAS/M_lim_ALF) = {med_r:+.2f} dex [IQR {q25:+.2f}, {q75:+.2f}]")

    # Save overlap diagnostics table
    ov_df = pd.DataFrame({
        "Group": ov_groups,
        "sample": a_ov["sample"].to_numpy(),
        "in_window": a_ov["in_window"].to_numpy(),
        "alf_det": a_ov["detected"].to_numpy(),
        "fas_det": f_ov["detected"].to_numpy(),
        "alf_amb": a_ov["has_ambiguous"].to_numpy(),
        "fas_amb": f_ov["has_ambiguous"].to_numpy(),
        "alf_log_mhi_obs": a_ov["log_mhi_obs"].to_numpy(),
        "fas_log_mhi_obs": f_ov["log_mhi_obs"].to_numpy(),
        "alf_log_mhi_lim": a_ov["log_mhi_lim"].to_numpy(),
        "fas_log_mhi_lim": f_ov["log_mhi_lim"].to_numpy(),
    })
    paths.HI_VALIDATION_ROSTER.parent.mkdir(parents=True, exist_ok=True)
    write_text_atomic(paths.HI_VALIDATION_ROSTER, ov_df.to_csv(index=False))

    # ------------------------------------------------------------------ Part 2: Tobit sensitivity suite
    print("\n=== Part 2: Pre-specified Tobit Sensitivity Audit ===")
    base_covs = ["f_sf", "log_mstar_tot", "log_nelig", "zq", "log_aunion"]
    all_hosts = pd.Index(pcores["Group"].unique())
    rng = np.random.default_rng(SEED)
    draws = rng.multinomial(len(all_hosts), np.full(len(all_hosts), 1.0 / len(all_hosts)), size=N_BOOT)

    n_models = 0
    w50_cg_shifts: list[float] = []
    for survey, tag in (("alfalfa", "alf"), ("fashi_dr2", "fas")):
        df = hi[(hi.survey == survey) & hi.in_footprint].copy().reset_index(drop=True)
        # Recompute shifted delta_log_mhi for W50 = 150 and W50 = 300 km/s (only undetected cores shift!)
        shift_150 = 0.5 * np.log10(150.0 / 200.0)
        shift_300 = 0.5 * np.log10(300.0 / 200.0)
        df["delta_w150"] = np.where(df.detected, df.delta_log_mhi, df.delta_log_mhi + shift_150)
        df["delta_w300"] = np.where(df.detected, df.delta_log_mhi, df.delta_log_mhi + shift_300)

        df_win = df[df.in_window & df["sample"].isin(["CG4", "Control4C"])].copy()
        df_unamb = df[~(df.detected & df.has_ambiguous)].copy()
        df_win_unamb = df_win[~(df_win.detected & df_win.has_ambiguous)].copy()
        df_ctrl = df[df["sample"].eq("Control4C")].copy()

        # Exact baseline W50 = 200 km/s CG4-Control4C contrast for computing W50 shift bounds
        w_base = df_win[["delta_log_mhi", "detected", "is_cg", "log_rij", *base_covs]].dropna()
        X_wbase = np.column_stack([np.ones(len(w_base)), w_base[["is_cg", "log_rij", *base_covs]].to_numpy(dtype=float)])
        beta_wbase, _, ok_wb = fit_tobit_left(
            w_base["delta_log_mhi"].to_numpy(dtype=float),
            w_base["detected"].to_numpy(dtype=bool),
            X_wbase,
        )
        if not ok_wb:
            raise RuntimeError(f"Baseline window Tobit fit failed ({survey})")
        base_cg_est = float(beta_wbase[1])

        print(f"\n--- {survey} ---")
        specs = [
            ("w150_rij", df, "delta_w150", ["log_rij", *base_covs]),
            ("w150_cg", df_win, "delta_w150", ["is_cg", "log_rij", *base_covs]),
            ("w300_rij", df, "delta_w300", ["log_rij", *base_covs]),
            ("w300_cg", df_win, "delta_w300", ["is_cg", "log_rij", *base_covs]),
            ("m180_rij", df, "delta_log_mhi", ["log_rij", *base_covs, "logM180"]),
            ("m180_cg", df_win, "delta_log_mhi", ["is_cg", "log_rij", *base_covs, "logM180"]),
            ("unamb_rij", df_unamb, "delta_log_mhi", ["log_rij", *base_covs]),
            ("unamb_cg", df_win_unamb, "delta_log_mhi", ["is_cg", "log_rij", *base_covs]),
            ("ctrl_rij", df_ctrl, "delta_log_mhi", ["log_rij", *base_covs]),
        ]
        n_models += len(specs)
        survey_w50_shifts: list[float] = []
        for sname, sub, ycol, preds in specs:
            est, lo, hi_v, fail = host_bootstrap_tobit(sub, ycol, "detected", preds, draws, all_hosts)
            values.add_estimate(f"hiv_{tag}_{sname}", est, lo, hi_v, 2)
            values.add_count(f"hiv_{tag}_{sname}_fail", fail)
            print(f"  {sname:10s}: {est:+.2f} [{lo:+.2f}, {hi_v:+.2f}] dex (fail={fail})")
            if sname in ("w150_cg", "w300_cg"):
                survey_w50_shifts.append(abs(est - base_cg_est))
        max_survey_shift = max(survey_w50_shifts)
        w50_cg_shifts.append(max_survey_shift)
        values.add(f"hiv_{tag}_w50_max_cg_shift", max_survey_shift, 2, note="max |Delta_CG(W50) - Delta_CG(200)| (dex)")
        print(f"  Max W50 shift in CG4-Control4C ({survey}): {max_survey_shift:.4f} dex")

        # Share of the all-footprint log Rij slope removed by adding log M180: ratio of the two
        # point estimates on the same cores (descriptive; no interval is attached to the ratio).
        both = df[["delta_log_mhi", "detected", "Group", "log_rij", *base_covs, "logM180"]].dropna()
        y_b, det_b = both["delta_log_mhi"].to_numpy(dtype=float), both["detected"].to_numpy(dtype=bool)
        slopes = []
        for preds in (["log_rij", *base_covs], ["log_rij", *base_covs, "logM180"]):
            X_b = np.column_stack([np.ones(len(both)), both[preds].to_numpy(dtype=float)])
            beta_b, _, ok_b = fit_tobit_left(y_b, det_b, X_b)
            if not ok_b:
                raise RuntimeError(f"Tobit fit failed for the M180 attenuation ({survey})")
            slopes.append(float(beta_b[1]))
        atten = 1.0 - slopes[1] / slopes[0]
        values.add_percent(f"hiv_{tag}_m180_atten", atten, 0)
        print(f"  M180 attenuation of the log Rij slope (N={len(both)}): "
              f"{slopes[0]:+.3f} -> {slopes[1]:+.3f} dex/dex ({atten:.1%})")

    values.add_count("hiv_n_models", n_models)
    values.add("hiv_w50_max_cg_shift", max(w50_cg_shifts), 2, note="max |Delta_CG(W50) - Delta_CG(200)| across both surveys (dex)")
    values.write()


if __name__ == "__main__":
    main()
