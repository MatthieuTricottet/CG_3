"""Registered secondary HI analysis of the 764 frozen SDSS parent cores (R-2026-08 / R-2026-10).

Treats ALFALFA alpha.100 and FASHI DR2 (Zhang et al. 2026) strictly separately,
uses heliocentric velocities (cz_obs), galaxy-anchored matching (<=90", |dv|<=300 km/s),
local annulus rms upper limits, geometry-preserving offset confusion checks, and
left-censored Tobit + binary detection models with joint physical-host bootstrap.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.hi import (
    expected_log_mhi_member,
    flux_limit_jy_kms,
    footprint_and_local_rms,
    hi_mass_from_flux,
    host_bootstrap_hi,
    load_alfalfa,
    load_fashi_dr2,
    match_cores_anchored,
    offset_confusion_rate,
    reverse_kaplan_meier_median,
    union_area_4discs_arcmin2,
)
from cg3.latex_values import ValueStore, write_text_atomic


def build_core_members() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Assemble the 4 exact frozen members per parent core with heliocentric zobs and optical composition."""
    cores = pd.read_csv(
        paths.PARENT_CORES,
        dtype={"bgg_objid": str, "sat1_objid": str, "sat2_objid": str, "sat3_objid": str},
    )
    pc = pd.read_csv(
        paths.PARENT_GALAXIES,
        dtype={"objid": str},
        usecols=["Group", "objid", "RA", "Dec", "z", "zobs", "lgm_tot_p50", "sSFR"],
    )
    # Deduplicate PC rows per (Group, objid) keeping the first row if any duplicate exists.
    pc = pc.drop_duplicates(["Group", "objid"])

    id_rows = []
    for r in cores.itertuples(index=False):
        for rank, oid in enumerate((r.bgg_objid, r.sat1_objid, r.sat2_objid, r.sat3_objid), start=1):
            id_rows.append((int(r.Group), rank, str(oid), float(r.zq)))
    roster = pd.DataFrame(id_rows, columns=["Group", "core_rank", "objid", "zq"])
    members = roster.merge(pc, on=["Group", "objid"], how="left", validate="1:1")
    if members["RA"].isna().any() or members["zobs"].isna().any():
        raise ValueError("Missing coordinates or heliocentric zobs for a frozen parent member")

    # Optical composition and expected HI mass per core.
    members["mass_valid"] = members["lgm_tot_p50"].gt(0) & np.isfinite(members["lgm_tot_p50"])
    members["ssfr_valid"] = members["sSFR"].gt(-90) & np.isfinite(members["sSFR"])
    members["is_sf"] = members["ssfr_valid"] & members["sSFR"].ge(-11.0)

    summary_rows = []
    for g, grp in members.groupby("Group", sort=True):
        n_mass = int(grp["mass_valid"].sum())
        n_ssfr = int(grp["ssfr_valid"].sum())
        f_sf = float(grp.loc[grp["ssfr_valid"], "is_sf"].mean()) if n_ssfr >= 1 else np.nan
        a_union = union_area_4discs_arcmin2(grp["RA"].to_numpy(), grp["Dec"].to_numpy(), radius_arcsec=90.0)

        if n_mass >= 3 and np.isfinite(f_sf):
            m_valid = grp[grp["mass_valid"]]
            m_star_sum = float(np.sum(10.0 ** m_valid["lgm_tot_p50"].to_numpy())) * (4.0 / n_mass)
            log_mstar_tot = float(np.log10(m_star_sum))
            p_sf = np.where(m_valid["ssfr_valid"], m_valid["is_sf"].astype(float), f_sf)
            log_mhi_m = expected_log_mhi_member(m_valid["lgm_tot_p50"].to_numpy(), p_sf)
            mhi_exp_sum = float(np.sum(10.0 ** log_mhi_m)) * (4.0 / n_mass)
            log_mhi_exp = float(np.log10(mhi_exp_sum))
        else:
            log_mstar_tot = np.nan
            log_mhi_exp = np.nan

        summary_rows.append({
            "Group": int(g),
            "n_mass_valid": n_mass,
            "n_ssfr_valid": n_ssfr,
            "f_sf": f_sf,
            "log_mstar_tot": log_mstar_tot,
            "log_mhi_exp": log_mhi_exp,
            "a_union_arcmin2": a_union,
            "log_a_union": float(np.log10(a_union)),
        })

    opt = pd.DataFrame(summary_rows)
    cores_full = cores.merge(opt, on="Group", validate="1:1")
    cores_full["log_rij"] = np.log10(cores_full["rij"])
    cores_full["log_nelig"] = np.log10(cores_full["n_elig"])
    cores_full["is_cg"] = cores_full["sample"].eq("CG4").astype(float)
    return cores_full, members


def analyse_survey(
    survey: str,
    tag: str,
    catalog: pd.DataFrame,
    cores: pd.DataFrame,
    members: pd.DataFrame,
    values: ValueStore,
) -> tuple[pd.DataFrame, list[dict[str, object]], list[dict[str, object]]]:
    """Run the full registered HI protocol for one survey."""
    fp = footprint_and_local_rms(cores, catalog, survey)
    matched = match_cores_anchored(members, catalog, radius_arcsec=90.0, dv_kms=300.0)
    df = cores.merge(fp, on="Group", validate="1:1").merge(matched, on="Group", validate="1:1")

    s_lim = flux_limit_jy_kms(df["local_rms_mjy"].to_numpy(), survey, w50_kms=200.0)
    df["s_lim_jy_kms"] = s_lim
    df["log_mhi_lim"] = np.log10(hi_mass_from_flux(s_lim, df["zq"].to_numpy()))
    df["log_mhi_eff"] = np.where(df["detected"], df["log_mhi_obs"], df["log_mhi_lim"])
    df["delta_log_mhi"] = df["log_mhi_eff"] - df["log_mhi_exp"]
    df["det_float"] = df["detected"].astype(float)

    # Offset-position confusion test on all footprint cores.
    fp_groups = df.loc[df["in_footprint"], "Group"].to_numpy()
    conf = offset_confusion_rate(members, fp_groups, catalog, offset_deg=0.5, n_angles=8)
    df = df.merge(conf, on="Group", how="left", validate="1:1")

    # Complete-covariate footprint sample.
    covs = ["log_rij", "f_sf", "log_mstar_tot", "log_nelig", "zq", "log_a_union"]
    sub_all = df[df["in_footprint"] & df[[*covs, "delta_log_mhi"]].notna().all(axis=1)].copy()
    sub_win = sub_all[sub_all["in_window"] & sub_all["sample"].isin(["CG4", "Control4C"])].copy()

    # Record counts, footprint, local rms, ambiguity, and beam confusion.
    n_fp_all = len(sub_all)
    n_det_all = int(sub_all["detected"].sum())
    n_amb_all = int(sub_all["has_ambiguous"].sum())
    med_rms = float(sub_all["local_rms_mjy"].median())
    conf_all_pct = float(sub_all["conf_rate"].mean())
    conf_win_pct = float(sub_win["conf_rate"].mean())

    values.add_count(f"hic_{tag}_fp_all", n_fp_all)
    values.add_count(f"hic_{tag}_det_all", n_det_all)
    values.add_count(f"hic_{tag}_amb_all", n_amb_all)
    values.add_percent(f"hic_{tag}_det_rate_all", n_det_all / n_fp_all, 1)
    values.add_percent(f"hic_{tag}_amb_frac_all", n_amb_all / max(n_det_all, 1), 1)
    values.add(f"hic_{tag}_med_rms", med_rms, 2, note=f"{survey} median local rms (mJy)")
    values.add_percent(f"hic_{tag}_conf_all", conf_all_pct, 1, note="offset-position confusion rate")
    values.add_percent(f"hic_{tag}_conf_win", conf_win_pct, 1, note="offset confusion rate in 94-219 kpc")

    for arm, arm_tag in (("CG4", "cg"), ("Control4C", "ctrl")):
        arm_df = sub_win[sub_win["sample"].eq(arm)]
        n_a = len(arm_df)
        d_a = int(arm_df["detected"].sum())
        amb_a = int(arm_df["has_ambiguous"].sum())
        values.add_count(f"hic_{tag}_win_{arm_tag}_n", n_a)
        values.add_count(f"hic_{tag}_win_{arm_tag}_det", d_a)
        values.add_count(f"hic_{tag}_win_{arm_tag}_amb", amb_a)
        if n_a > 0:
            values.add_percent(f"hic_{tag}_win_{arm_tag}_rate", d_a / n_a, 1)

    # Joint physical-host bootstrap (3,999 draws, fixed seed 20261204).
    rng = np.random.default_rng(20261204)
    hosts_all = pd.Index(sub_all["Group"].unique())
    w_all = rng.multinomial(len(hosts_all), np.full(len(hosts_all), 1.0 / len(hosts_all)), size=3999)

    hosts_win = pd.Index(sub_win["Group"].unique())
    w_win = rng.multinomial(len(hosts_win), np.full(len(hosts_win), 1.0 / len(hosts_win)), size=3999)

    # 1. All-footprint slope models (Tobit censored Delta log M_HI & OLS detection probability).
    b_tob_all, boot_tob_all, fail_tob_all = host_bootstrap_hi(
        sub_all, covs, hosts_all, w_all, mode="tobit", y_col="delta_log_mhi",
    )
    b_det_all, boot_det_all, fail_det_all = host_bootstrap_hi(
        sub_all, covs, hosts_all, w_all, mode="ols", y_col="det_float",
    )

    # Record log_rij slope (index 1) and positive control f_sf slope (index 2).
    for idx, cname in ((1, "rij"), (2, "fsf")):
        est_t = float(b_tob_all[idx])
        lo_t, hi_t = np.nanquantile(boot_tob_all[:, idx], [0.025, 0.975])
        values.add_estimate(f"hic_{tag}_tobit_{cname}_slope", est_t, lo_t, hi_t, 2,
                            note=f"{survey} Tobit slope of Delta log M_HI on {cname}")

        est_d = float(b_det_all[idx])
        lo_d, hi_d = np.nanquantile(boot_det_all[:, idx], [0.025, 0.975])
        values.add_estimate(f"hic_{tag}_det_{cname}_slope", est_d, lo_d, hi_d, 1, scale=100,
                            note=f"{survey} detection slope (pts) on {cname}")
    values.add_count(f"hic_{tag}_tobit_all_fail", fail_tob_all)

    # 2. Common-window CG4 - Control4C contrast (Tobit & OLS detection).
    win_preds = ["is_cg", *covs]
    b_tob_win, boot_tob_win, fail_tob_win = host_bootstrap_hi(
        sub_win, win_preds, hosts_win, w_win, mode="tobit", y_col="delta_log_mhi",
    )
    b_det_win, boot_det_win, fail_det_win = host_bootstrap_hi(
        sub_win, win_preds, hosts_win, w_win, mode="ols", y_col="det_float",
    )
    lo_tw, hi_tw = np.nanquantile(boot_tob_win[:, 1], [0.025, 0.975])
    values.add_estimate(f"hic_{tag}_tobit_cg_delta", float(b_tob_win[1]), lo_tw, hi_tw, 2,
                        note=f"{survey} CG4-Control4C Tobit Delta log M_HI (dex)")
    values.add_count(f"hic_{tag}_tobit_win_fail", fail_tob_win)

    lo_dw, hi_dw = np.nanquantile(boot_det_win[:, 1], [0.025, 0.975])
    values.add_estimate(f"hic_{tag}_det_cg_delta", float(b_det_win[1]), lo_dw, hi_dw, 1, scale=100,
                        note=f"{survey} CG4-Control4C detection contrast (pts)")

    # Reverse-KM censored medians in common window (descriptive).
    for arm, arm_tag in (("CG4", "cg"), ("Control4C", "ctrl")):
        arm_df = sub_win[sub_win["sample"].eq(arm)]
        med_km, _, _ = reverse_kaplan_meier_median(
            arm_df["delta_log_mhi"].to_numpy(), arm_df["detected"].to_numpy(),
        )
        if np.isfinite(med_km):
            values.add(f"hic_{tag}_km_med_{arm_tag}", med_km, 2, signed=True,
                       note=f"{survey} reverse-KM median Delta log M_HI ({arm})")

    print(
        f"[{survey.upper()}] fp={n_fp_all} (det={n_det_all}, amb={n_amb_all}, med_rms={med_rms:.2f} mJy, "
        f"conf={conf_all_pct*100:.1f}%)\n"
        f"  All-fp Tobit  : log_rij={b_tob_all[1]:+.2f} [{np.nanquantile(boot_tob_all[:,1],0.025):+.2f}, {np.nanquantile(boot_tob_all[:,1],0.975):+.2f}] dex/dex; "
        f"f_sf={b_tob_all[2]:+.2f} [{np.nanquantile(boot_tob_all[:,2],0.025):+.2f}, {np.nanquantile(boot_tob_all[:,2],0.975):+.2f}] (fail={fail_tob_all})\n"
        f"  All-fp Det    : log_rij={b_det_all[1]*100:+.1f} [{np.nanquantile(boot_det_all[:,1],0.025)*100:+.1f}, {np.nanquantile(boot_det_all[:,1],0.975)*100:+.1f}] pts/dex; "
        f"f_sf={b_det_all[2]*100:+.1f} [{np.nanquantile(boot_det_all[:,2],0.025)*100:+.1f}, {np.nanquantile(boot_det_all[:,2],0.975)*100:+.1f}]\n"
        f"  Window (94-219): CG4 {sub_win[sub_win['sample']=='CG4']['detected'].sum()}/{sub_win['sample'].eq('CG4').sum()} vs "
        f"Ctrl {sub_win[sub_win['sample']=='Control4C']['detected'].sum()}/{sub_win['sample'].eq('Control4C').sum()} | "
        f"Tobit CG4-Ctrl={b_tob_win[1]:+.2f} [{lo_tw:+.2f}, {hi_tw:+.2f}] dex (fail={fail_tob_win}) | "
        f"Det CG4-Ctrl={b_det_win[1]*100:+.1f} [{lo_dw*100:+.1f}, {hi_dw*100:+.1f}] pts"
    )

    # Binned profile for Figure 2 (panel a: detection rate & confusion rate vs R_ij; CG4 overlaid).
    bins = [(0.0, 94.0, "lt94"), (94.0, 150.0, "94_150"), (150.0, 219.0, "150_219"),
            (219.0, 350.0, "219_350"), (350.0, 1e6, "gt350")]
    profile_rows: list[dict[str, object]] = []
    ctrl_all = sub_all[sub_all["sample"].eq("Control4C")]
    for lo_r, hi_r, bname in bins:
        b = ctrl_all[(ctrl_all["rij"] >= lo_r) & (ctrl_all["rij"] < hi_r)]
        if len(b) < 5:
            continue
        p = float(b["detected"].mean())
        se = float(np.sqrt(p * (1.0 - p) / len(b)))
        # Composition-adjusted detection probability evaluated at f_sf = 0.50 using full-footprint OLS slope on f_sf.
        p_adj = float(np.clip(p + b_det_all[2] * (0.50 - float(b["f_sf"].mean())), 0.0, 1.0))
        profile_rows.append({
            "survey": tag, "group_type": "ctrl", "bin": bname,
            "rij_med": float(b["rij"].median()), "n": len(b),
            "det_pct": 100.0 * p, "det_err": 100.0 * 1.96 * se,
            "det_adj_pct": 100.0 * p_adj,
            "conf_pct": 100.0 * float(b["conf_rate"].mean()),
        })
    cg_win = sub_win[sub_win["sample"].eq("CG4")]
    if len(cg_win) >= 5:
        p = float(cg_win["detected"].mean())
        se = float(np.sqrt(p * (1.0 - p) / len(cg_win)))
        p_adj = float(np.clip(p + b_det_all[2] * (0.50 - float(cg_win["f_sf"].mean())), 0.0, 1.0))
        profile_rows.append({
            "survey": tag, "group_type": "cg4", "bin": "window",
            "rij_med": float(cg_win["rij"].median()), "n": len(cg_win),
            "det_pct": 100.0 * p, "det_err": 100.0 * 1.96 * se,
            "det_adj_pct": 100.0 * p_adj,
            "conf_pct": 100.0 * float(cg_win["conf_rate"].mean()),
        })

    contrast_rows = [
        {
            "survey": tag, "metric": "cg_tobit",
            "est": float(b_tob_win[1]),
            "minus": float(b_tob_win[1] - lo_tw),
            "plus": float(hi_tw - b_tob_win[1]),
        },
        {
            "survey": tag, "metric": "rij_tobit",
            "est": float(b_tob_all[1]),
            "minus": float(b_tob_all[1] - np.nanquantile(boot_tob_all[:, 1], 0.025)),
            "plus": float(np.nanquantile(boot_tob_all[:, 1], 0.975) - b_tob_all[1]),
        },
        {
            "survey": tag, "metric": "fsf_tobit",
            "est": float(b_tob_all[2]),
            "minus": float(b_tob_all[2] - np.nanquantile(boot_tob_all[:, 2], 0.025)),
            "plus": float(np.nanquantile(boot_tob_all[:, 2], 0.975) - b_tob_all[2]),
        },
    ]

    keep_cols = [
        "Group", "sample", "in_window", "rij", "f_sf", "log_mstar_tot", "log_mhi_exp",
        "in_footprint", "n_annulus", "local_rms_mjy", "detected", "n_hi_sources",
        "n_ambiguous_sources", "has_ambiguous", "log_mhi_obs", "log_mhi_lim",
        "delta_log_mhi", "conf_rate",
    ]
    return df[keep_cols].assign(survey=survey), profile_rows, contrast_rows


def main() -> None:
    values = ValueStore("gemini_hi_cores", source=__file__)
    cores, members = build_core_members()
    alf_cat = load_alfalfa(paths.ALFALFA_FULL)
    fas_cat = load_fashi_dr2(paths.FASHI_DR2_FULL)
    values.add_count("hic_alf_catalog_n", len(alf_cat))
    values.add_count("hic_fas_catalog_n", len(fas_cat))

    alf_df, alf_prof, alf_con = analyse_survey("alfalfa", "alf", alf_cat, cores, members, values)
    fas_df, fas_prof, fas_con = analyse_survey("fashi_dr2", "fas", fas_cat, cores, members, values)

    roster = pd.concat([alf_df, fas_df], ignore_index=True)
    write_text_atomic(paths.HI_ROSTER, roster.to_csv(index=False))

    prof_df = pd.DataFrame([*alf_prof, *fas_prof])
    write_text_atomic(paths.HI_FIG_DATA, prof_df.to_csv(sep=" ", index=False, float_format="%.4f"))

    con_df = pd.DataFrame([*alf_con, *fas_con])
    # Assign plotting rows: CG4-Ctrl (ALF=5, FAS=4), log R_ij slope (ALF=3, FAS=2), f_SF pos. ctrl (ALF=1, FAS=0)
    row_map = {
        ("alf", "cg_tobit"): 5.15, ("fas", "cg_tobit"): 4.85,
        ("alf", "rij_tobit"): 3.15, ("fas", "rij_tobit"): 2.85,
        ("alf", "fsf_tobit"): 1.15, ("fas", "fsf_tobit"): 0.85,
    }
    con_df["row"] = [row_map[(r["survey"], r["metric"])] for _, r in con_df.iterrows()]
    write_text_atomic(paths.HI_CONTRAST_FIG_DATA, con_df.to_csv(sep=" ", index=False, float_format="%.4f"))
    values.write()


if __name__ == "__main__":
    main()
