"""Registered exploratory structural isolation diagnostic on the 764 SDSS parent cores (R-2026-09).

Completes Week-3 draft R-2026-03: tests whether simultaneously deblended DR9 Tractor
ellipticity (e_Tractor) and effective Sérsic index (sersic_eff) of quenched satellites
depend on core isolation at fixed R_BGG and <R_ij>, and provides frozen-parent
exact-match and DESI-transportable reference contrasts in the 94-219 kpc window.
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import ValueStore, write_text_atomic
from cg3.structure import effective_radius_kpc, extract_tractor_shapes, host_bootstrap_ols

sys.path.insert(0, str(paths.BRAINSTORM_DIR / "gemini_tests"))
from verif_donnees_gemini import ang_sep_rad, da_kpc


def load_parent_satellites_structure() -> pd.DataFrame:
    s = pd.read_csv(
        paths.PARENT_SATELLITES,
        dtype={"objid": str, "specobjid": str},
        usecols=["Group", "core_rank", "sample", "in_window", "objid", "specobjid",
                 "RA", "Dec", "M_r", "z", "has_spec_z", "log_mass", "es_label"],
    )
    cores = pd.read_csv(
        paths.PARENT_CORES,
        usecols=[
            "Group", "rij", "zq", "n_elig", "logM180", "theta_ratio_dv",
            "internal", "external", "in_isolation_domain",
        ],
    )
    pc = pd.read_csv(
        paths.PARENT_GALAXIES,
        dtype={"objid": str},
        usecols=["Group", "objid", "RA_BGG", "Dec_BGG", "sSFR"],
    ).drop_duplicates(["Group", "objid"])
    tractor_raw = pd.read_csv(paths.TRACTOR_PARENT, dtype={"objid": str})
    tractor = extract_tractor_shapes(tractor_raw)
    indx = pd.read_csv(
        paths.PAPER2_DATA / "galspecindx_dr12.csv",
        dtype={"specobjid": str},
        usecols=["specobjid", "d4000_n", "d4000_n_err"],
    ).drop_duplicates("specobjid")

    df = s.merge(cores, on="Group", validate="m:1")
    df = df.merge(pc, on=["Group", "objid"], how="left", validate="1:1")
    df = df.merge(tractor, on="objid", how="left", validate="1:1")
    df = df.merge(indx, on="specobjid", how="left", validate="m:1")

    df["free_shape"] = df["free_shape"].astype("boolean").fillna(False).to_numpy(dtype=bool)
    df["tractor_matched"] = df["tractor_type"].notna()
    df["re_kpc"] = effective_radius_kpc(df["shape_r"], df["z"])
    df["log_rij"] = np.log10(df["rij"])
    df["log_nelig"] = np.log10(df["n_elig"])
    rbgg = ang_sep_rad(df["RA"], df["Dec"], df["RA_BGG"], df["Dec_BGG"]) * da_kpc(df["zq"])
    df["rbgg_kpc"] = rbgg
    df["log_rbgg"] = np.log10(np.maximum(rbgg, 1.0))

    df["ssfr_valid"] = df["sSFR"].gt(-90) & np.isfinite(df["sSFR"])
    df["quenched"] = df["ssfr_valid"] & df["sSFR"].lt(-11.0)
    df["star_forming"] = df["ssfr_valid"] & df["sSFR"].ge(-11.0)
    df["dn4000_valid"] = (
        df["d4000_n"].gt(0.5) & df["d4000_n"].lt(4.0)
        & df["d4000_n_err"].gt(0) & np.isfinite(df["d4000_n"])
    )
    df["old_dn4000"] = df["dn4000_valid"] & df["d4000_n"].ge(1.6)
    df["young_dn4000"] = df["dn4000_valid"] & df["d4000_n"].lt(1.6)

    # Isolation indicators
    df["is_isolated"] = (df["internal"].eq(0) & df["external"].eq(0)).astype(float)
    df["cell_00"] = (df["internal"].eq(0) & df["external"].eq(0)).astype(float)
    df["cell_01"] = (df["internal"].eq(0) & df["external"].eq(1)).astype(float)
    df["cell_10"] = (df["internal"].eq(1) & df["external"].eq(0)).astype(float)
    df["cell_11"] = (df["internal"].eq(1) & df["external"].eq(1)).astype(float)
    df["log_theta_ratio"] = np.log10(np.clip(df["theta_ratio_dv"].fillna(10.0), 0.1, 10.0))
    df["is_cg"] = df["sample"].eq("CG4").astype(float)
    return df


def record_param(
    values: ValueStore,
    key: str,
    beta: np.ndarray,
    boots: np.ndarray,
    idx: int,
    decimals: int = 3,
    note: str = "",
) -> tuple[float, float, float]:
    est = float(beta[idx])
    lo, hi = np.nanquantile(boots[:, idx], [0.025, 0.975])
    values.add_estimate(key, est, float(lo), float(hi), decimals, note=note)
    return est, float(lo), float(hi)


def main() -> None:
    values = ValueStore("gemini_structure_isolation", source=__file__)
    df = load_parent_satellites_structure()

    covs = ["log_rij", "log_rbgg", "log_mass", "log_nelig", "logM180", "z"]
    base = df[df["free_shape"] & df[[*covs, "e_tractor", "sersic_eff"]].notna().all(axis=1)].copy()

    values.add_count("striso_total_sats", len(df))
    values.add_count("striso_tractor_matched", int(df["tractor_matched"].sum()))
    values.add_count("striso_free_shape", int(df["free_shape"].sum()))
    values.add_count("striso_base_n", len(base))

    # Common host bootstrap weights across all 764 parent hosts (3,999 draws, seed 20261204).
    hosts_all = pd.Index(df["Group"].unique())
    rng = np.random.default_rng(20261204)
    w_all = rng.multinomial(len(hosts_all), np.full(len(hosts_all), 1.0 / len(hosts_all)), size=3999)

    # --- 1. Positive controls across all parent satellites with valid sSFR ---
    base_ssfr = base[base["ssfr_valid"]].copy()
    base_ssfr["q_flag"] = base_ssfr["quenched"].astype(float)
    b_pc_e, boot_pc_e, _ = host_bootstrap_ols(base_ssfr, "e_tractor", ["q_flag", *covs], hosts_all, w_all)
    b_pc_n, boot_pc_n, _ = host_bootstrap_ols(base_ssfr, "sersic_eff", ["q_flag", *covs], hosts_all, w_all)
    pc_e = record_param(values, "striso_posctrl_q_minus_sf_e", b_pc_e, boot_pc_e, 1, 3,
                        note="Q minus SF e_Tractor across all parent cores")
    pc_n = record_param(values, "striso_posctrl_q_minus_sf_n", b_pc_n, boot_pc_n, 1, 2,
                        note="Q minus SF sersic across all parent cores")

    base_q = base[base["quenched"]].copy()
    base_sf = base[base["star_forming"]].copy()
    values.add_count("striso_all_q_n", len(base_q))
    values.add_count("striso_all_sf_n", len(base_sf))

    # Radial gradient of e_Tractor with log R_BGG (positive control) and continuous isolation across all 764 cores.
    b_cont_e, boot_cont_e, _ = host_bootstrap_ols(base_q, "e_tractor", ["log_theta_ratio", *covs], hosts_all, w_all)
    b_cont_n, boot_cont_n, _ = host_bootstrap_ols(base_q, "sersic_eff", ["log_theta_ratio", *covs], hosts_all, w_all)
    rad_e = record_param(values, "striso_all_q_rbgg_slope_e", b_cont_e, boot_cont_e, 3, 3,
                         note="Quenched e_Tractor slope per dex log R_BGG (all parent)")
    cont_e = record_param(values, "striso_all_q_cont_iso_e", b_cont_e, boot_cont_e, 1, 3,
                          note="Quenched e_Tractor slope per dex log(theta_nn/theta_G) (all parent)")
    cont_n = record_param(values, "striso_all_q_cont_iso_n", b_cont_n, boot_cont_n, 1, 2,
                          note="Quenched sersic slope per dex log(theta_nn/theta_G) (all parent)")

    # --- 2. Pre-specified Isolation Domain (R_ij <= 450 kpc, N_elig >= 5) ---
    iso_q = base_q[base_q["in_isolation_domain"]].copy()
    iso_sf = base_sf[base_sf["in_isolation_domain"]].copy()
    iso_q_clean = iso_q[iso_q["fracflux_r"].lt(0.05)].copy()

    values.add_count("striso_iso_q_n", len(iso_q))
    values.add_count("striso_iso_q_hosts", iso_q["Group"].nunique())
    values.add_count("striso_iso_sf_n", len(iso_sf))
    values.add_count("striso_iso_q_clean_n", len(iso_q_clean))

    # Binary isolated (0/0) minus non-isolated
    b_iso_e, boot_iso_e, fail_iso_e = host_bootstrap_ols(iso_q, "e_tractor", ["is_isolated", *covs], hosts_all, w_all)
    b_iso_n, boot_iso_n, _ = host_bootstrap_ols(iso_q, "sersic_eff", ["is_isolated", *covs], hosts_all, w_all)
    b_iso_ec, boot_iso_ec, _ = host_bootstrap_ols(iso_q_clean, "e_tractor", ["is_isolated", *covs], hosts_all, w_all)
    b_iso_sfe, boot_iso_sfe, _ = host_bootstrap_ols(iso_sf, "e_tractor", ["is_isolated", *covs], hosts_all, w_all)
    b_iso_sfn, boot_iso_sfn, _ = host_bootstrap_ols(iso_sf, "sersic_eff", ["is_isolated", *covs], hosts_all, w_all)

    iso_e = record_param(values, "striso_iso_bin_q_e", b_iso_e, boot_iso_e, 1, 3,
                         note="Isolated minus non-isolated quenched e_Tractor (R_ij<=450, N>=5)")
    iso_n = record_param(values, "striso_iso_bin_q_n", b_iso_n, boot_iso_n, 1, 2,
                         note="Isolated minus non-isolated quenched sersic (R_ij<=450, N>=5)")
    iso_ec = record_param(values, "striso_iso_bin_q_clean_e", b_iso_ec, boot_iso_ec, 1, 3,
                          note="Isolated minus non-isolated quenched e_Tractor (fracflux_r<0.05)")
    iso_sfe = record_param(values, "striso_iso_bin_sf_e", b_iso_sfe, boot_iso_sfe, 1, 3,
                           note="Isolated minus non-isolated SF e_Tractor")
    iso_sfn = record_param(values, "striso_iso_bin_sf_n", b_iso_sfn, boot_iso_sfn, 1, 2,
                           note="Isolated minus non-isolated SF sersic")
    values.add_count("striso_iso_bin_fail", fail_iso_e)

    # Four-cell model with Internal-only (cell_10) as baseline: predictors cell_00, cell_01, cell_11.
    cell_preds = ["cell_00", "cell_01", "cell_11", *covs]
    b_c4_e, boot_c4_e, _ = host_bootstrap_ols(iso_q, "e_tractor", cell_preds, hosts_all, w_all)
    b_c4_n, boot_c4_n, _ = host_bootstrap_ols(iso_q, "sersic_eff", cell_preds, hosts_all, w_all)

    c00_e = record_param(values, "striso_cell_00_vs_10_e", b_c4_e, boot_c4_e, 1, 3,
                         note="Isolated (0/0) minus Internal-only (1/0) quenched e_Tractor")
    c01_e = record_param(values, "striso_cell_01_vs_10_e", b_c4_e, boot_c4_e, 2, 3,
                         note="External-only (0/1) minus Internal-only (1/0) quenched e_Tractor")
    c11_e = record_param(values, "striso_cell_11_vs_10_e", b_c4_e, boot_c4_e, 3, 3,
                         note="Both (1/1) minus Internal-only (1/0) quenched e_Tractor")
    c00_n = record_param(values, "striso_cell_00_vs_10_n", b_c4_n, boot_c4_n, 1, 2,
                         note="Isolated (0/0) minus Internal-only (1/0) quenched sersic")
    c01_n = record_param(values, "striso_cell_01_vs_10_n", b_c4_n, boot_c4_n, 2, 2,
                         note="External-only (0/1) minus Internal-only (1/0) quenched sersic")

    # Per-cell quenched counts and raw means.
    for code, col in (("00", "cell_00"), ("01", "cell_01"), ("10", "cell_10"), ("11", "cell_11")):
        sub_c = iso_q[iso_q[col].eq(1.0)]
        values.add_count(f"striso_cell_{code}_q_n", len(sub_c))
        values.add(f"striso_cell_{code}_q_mean_e", float(sub_c["e_tractor"].mean()), 3)
        values.add(f"striso_cell_{code}_q_mean_n", float(sub_c["sersic_eff"].mean()), 2)

    # --- 3. Frozen-parent exact-match common window (94-219 kpc: 38 CG4 vs 205 Control4C) ---
    win = base[base["in_window"] & base["sample"].isin(["CG4", "Control4C"])].copy()
    win_ssfr = win[win["ssfr_valid"]].copy()
    win_ssfr["q_flag"] = win_ssfr["quenched"].astype(float)
    win_ssfr["q_x_cg"] = win_ssfr["q_flag"] * win_ssfr["is_cg"]

    values.add_count("striso_win_q_cg", int((win_ssfr["quenched"] & win_ssfr["sample"].eq("CG4")).sum()))
    values.add_count("striso_win_q_ctrl", int((win_ssfr["quenched"] & win_ssfr["sample"].eq("Control4C")).sum()))
    values.add_count("striso_win_sf_cg", int((win_ssfr["star_forming"] & win_ssfr["sample"].eq("CG4")).sum()))
    values.add_count("striso_win_sf_ctrl", int((win_ssfr["star_forming"] & win_ssfr["sample"].eq("Control4C")).sum()))

    # Saturated interaction: y ~ is_cg + q_flag + q_x_cg + covs
    # Here beta[1] = SF CG4-Ctrl, beta[3] = Q:CG4 interaction, beta[1]+beta[3] = Q CG4-Ctrl.
    win_preds = ["is_cg", "q_flag", "q_x_cg", *covs]
    b_we, boot_we, _ = host_bootstrap_ols(win_ssfr, "e_tractor", win_preds, hosts_all, w_all)
    b_wn, boot_wn, _ = host_bootstrap_ols(win_ssfr, "sersic_eff", win_preds, hosts_all, w_all)

    w_sf_e = record_param(values, "striso_win_sf_cg_e", b_we, boot_we, 1, 3, note="Window SF CG4-Ctrl e_Tractor")
    w_int_e = record_param(values, "striso_win_int_e", b_we, boot_we, 3, 3, note="Window Q:CG4 interaction e_Tractor")
    q_est_e = float(b_we[1] + b_we[3])
    q_boot_e = boot_we[:, 1] + boot_we[:, 3]
    q_lo_e, q_hi_e = np.nanquantile(q_boot_e, [0.025, 0.975])
    values.add_estimate("striso_win_q_cg_e", q_est_e, float(q_lo_e), float(q_hi_e), 3,
                        note="Window quenched CG4-Ctrl e_Tractor")

    w_int_n = record_param(values, "striso_win_int_n", b_wn, boot_wn, 3, 2, note="Window Q:CG4 interaction sersic")
    q_est_n = float(b_wn[1] + b_wn[3])
    q_boot_n = boot_wn[:, 1] + boot_wn[:, 3]
    q_lo_n, q_hi_n = np.nanquantile(q_boot_n, [0.025, 0.975])
    values.add_estimate("striso_win_q_cg_n", q_est_n, float(q_lo_n), float(q_hi_n), 2,
                        note="Window quenched CG4-Ctrl sersic")

    # Optically unblended check (fracflux_r < 0.05) in exact-match window
    win_q_clean = win_ssfr[win_ssfr["quenched"] & win_ssfr["fracflux_r"].lt(0.05)].copy()
    b_wqc, boot_wqc, _ = host_bootstrap_ols(win_q_clean, "e_tractor", ["is_cg", *covs], hosts_all, w_all)
    w_qc_e = record_param(values, "striso_win_q_clean_cg_e", b_wqc, boot_wqc, 1, 3,
                          note="Window quenched CG4-Ctrl e_Tractor (fracflux_r<0.05)")

    # --- 4. DESI-transportable reference (D_n4000 >= 1.6, R_e >= 1.85 kpc, M_r <= -19.31) ---
    desi_ref = win[
        win["dn4000_valid"] & win["re_kpc"].ge(1.85) & win["M_r"].le(-19.31)
    ].copy()
    desi_ref["old_flag"] = desi_ref["old_dn4000"].astype(float)
    desi_ref["old_x_cg"] = desi_ref["old_flag"] * desi_ref["is_cg"]
    values.add_count("striso_desi_ref_n", len(desi_ref))
    values.add_count("striso_desi_ref_old_cg", int((desi_ref["old_dn4000"] & desi_ref["sample"].eq("CG4")).sum()))
    values.add_count("striso_desi_ref_old_ctrl", int((desi_ref["old_dn4000"] & desi_ref["sample"].eq("Control4C")).sum()))

    b_dr, boot_dr, _ = host_bootstrap_ols(desi_ref, "e_tractor", ["is_cg", "old_flag", "old_x_cg", *covs], hosts_all, w_all)
    dr_int = record_param(values, "striso_desi_ref_int_e", b_dr, boot_dr, 3, 3,
                          note="DESI-transportable Old:CG4 interaction on e_Tractor")
    dr_old_est = float(b_dr[1] + b_dr[3])
    dr_old_boot = boot_dr[:, 1] + boot_dr[:, 3]
    dr_old_lo, dr_old_hi = np.nanquantile(dr_old_boot, [0.025, 0.975])
    values.add_estimate("striso_desi_ref_old_cg_e", dr_old_est, float(dr_old_lo), float(dr_old_hi), 3,
                        note="DESI-transportable old-satellite CG4-Ctrl e_Tractor")

    # Figure 3 data (contrast forest plot for e_Tractor: isolation diagnostic + window CG4-Ctrl).
    fig_rows = [
        {"row": 6, "group": "iso", "label": "Isolated_vs_noniso_Q", "est": iso_e[0], "minus": iso_e[0] - iso_e[1], "plus": iso_e[2] - iso_e[0]},
        {"row": 5, "group": "iso", "label": "ExtOnly_vs_IntOnly_Q", "est": c01_e[0], "minus": c01_e[0] - c01_e[1], "plus": c01_e[2] - c01_e[0]},
        {"row": 4, "group": "iso", "label": "Both_vs_IntOnly_Q", "est": c11_e[0], "minus": c11_e[0] - c11_e[1], "plus": c11_e[2] - c11_e[0]},
        {"row": 3, "group": "iso", "label": "Isolated_vs_noniso_SF", "est": iso_sfe[0], "minus": iso_sfe[0] - iso_sfe[1], "plus": iso_sfe[2] - iso_sfe[0]},
        {"row": 2, "group": "win", "label": "CG4_vs_Ctrl_Q", "est": q_est_e, "minus": q_est_e - float(q_lo_e), "plus": float(q_hi_e) - q_est_e},
        {"row": 1, "group": "win", "label": "CG4_vs_Ctrl_SF", "est": w_sf_e[0], "minus": w_sf_e[0] - w_sf_e[1], "plus": w_sf_e[2] - w_sf_e[0]},
        {"row": 0, "group": "win", "label": "CG4_vs_Ctrl_DESI_old", "est": dr_old_est, "minus": dr_old_est - float(dr_old_lo), "plus": float(dr_old_hi) - dr_old_est},
    ]
    write_text_atomic(paths.STRUCTURE_FIG_DATA, pd.DataFrame(fig_rows).to_csv(sep=" ", index=False, float_format="%.5f"))

    keep_cols = [
        "Group", "objid", "sample", "in_window", "in_isolation_domain", "rij", "rbgg_kpc",
        "log_mass", "M_r", "z", "sSFR", "quenched", "d4000_n", "internal", "external",
        "theta_ratio_dv", "tractor_type", "shape_r", "re_kpc", "e_tractor", "sersic_eff",
        "fracflux_r", "free_shape",
    ]
    write_text_atomic(paths.STRUCTURE_ROSTER, df[keep_cols].to_csv(index=False))
    values.write()

    print(
        f"[R-2026-09] Parent sats={len(df)}, Tractor matched={df['tractor_matched'].sum()}, free_shape={df['free_shape'].sum()}\n"
        f"  Pos. controls : Q-SF e={pc_e[0]:+.3f} [{pc_e[1]:+.3f}, {pc_e[2]:+.3f}], n={pc_n[0]:+.2f} [{pc_n[1]:+.2f}, {pc_n[2]:+.2f}]; "
        f"R_BGG slope (Q)={rad_e[0]:+.3f} [{rad_e[1]:+.3f}, {rad_e[2]:+.3f}]\n"
        f"  All-parent cont. iso (Q): e={cont_e[0]:+.3f} [{cont_e[1]:+.3f}, {cont_e[2]:+.3f}], n={cont_n[0]:+.2f} [{cont_n[1]:+.2f}, {cont_n[2]:+.2f}]\n"
        f"  Iso domain (n_Q={len(iso_q)}, n_SF={len(iso_sf)}):\n"
        f"    Iso vs non-iso Q  : e={iso_e[0]:+.3f} [{iso_e[1]:+.3f}, {iso_e[2]:+.3f}] (clean={iso_ec[0]:+.3f} [{iso_ec[1]:+.3f}, {iso_ec[2]:+.3f}]), "
        f"n={iso_n[0]:+.2f} [{iso_n[1]:+.2f}, {iso_n[2]:+.2f}]\n"
        f"    Iso vs non-iso SF : e={iso_sfe[0]:+.3f} [{iso_sfe[1]:+.3f}, {iso_sfe[2]:+.3f}], n={iso_sfn[0]:+.2f} [{iso_sfn[1]:+.2f}, {iso_sfn[2]:+.2f}]\n"
        f"    Cells vs Int-only : 00={c00_e[0]:+.3f} [{c00_e[1]:+.3f}, {c00_e[2]:+.3f}], 01={c01_e[0]:+.3f} [{c01_e[1]:+.3f}, {c01_e[2]:+.3f}], "
        f"11={c11_e[0]:+.3f} [{c11_e[1]:+.3f}, {c11_e[2]:+.3f}]\n"
        f"  Exact-match window (94-219 kpc):\n"
        f"    CG4-Ctrl Q={q_est_e:+.3f} [{q_lo_e:+.3f}, {q_hi_e:+.3f}] (clean={w_qc_e[0]:+.3f} [{w_qc_e[1]:+.3f}, {w_qc_e[2]:+.3f}]), "
        f"SF={w_sf_e[0]:+.3f} [{w_sf_e[1]:+.3f}, {w_sf_e[2]:+.3f}], Int={w_int_e[0]:+.3f} [{w_int_e[1]:+.3f}, {w_int_e[2]:+.3f}]\n"
        f"    DESI-transportable (n={len(desi_ref)}): Old CG4-Ctrl={dr_old_est:+.3f} [{dr_old_lo:+.3f}, {dr_old_hi:+.3f}], "
        f"Old:CG4 Int={dr_int[0]:+.3f} [{dr_int[1]:+.3f}, {dr_int[2]:+.3f}]"
    )


if __name__ == "__main__":
    main()
