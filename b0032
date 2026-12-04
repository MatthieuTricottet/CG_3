"""Analyse statistique complète du WP0 multi-longueurs d'onde (Gemini, 30 novembre 2026).

Croise les tables maîtresses (62 CG4 + 16 splits + 703 Control4C) avec tous les
catalogues externes rapatriés dans gemini_tests/wp0_fetched/ :
  1. AllWISE (IRSA allwise_p3as_psd) : canyon mi-IR (W2 - W3)
  2. Simard+2011 Table 1 ((B/T)_r, inclinaison i) + SDSS PhotoObjAll (deVAB_r, expAB_r, fracDeV_r)
     + rondeur GZ DESI (RR, RIB, RCS) : test direct du signal Δe et de H2 vs H3
  3. Galaxy Zoo DESI (Walmsley+2023) : perturbations/fusions (MMiD, MMaD, MM) et bulbe (BSD+BSL)
     avec contrôle de θ_nn et comparaison aux 16 splits
  4. Gaz H I au niveau quartet (ALFALFA α.100 + FASHI VizieR) : taux de détection et déficience H I
  5. Horloge [α/Fe] (SDSS galSpecIndx : Mgb/<Fe> et [MgFe]')
  6. Recouvrement exact MaNGA DR16 (mangaDrpAll)

Exécution depuis la racine de CG_3 (hors ligne) : python -m cg3 --only gemini_analyse_wp0_complete
Les valeurs citées dans l'article sont écrites dans paper/values/gemini_analyse_wp0_complete.tex,
seulement par main() : load_all_merged() et ols_cluster_boot() sont réutilisés par d'autres scripts.
"""

from pathlib import Path
import sys
import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import ValueStore

sys.path.insert(0, str(Path(__file__).resolve().parent))
import verif_donnees_gemini as vg

BASE = Path(__file__).resolve().parent
FETCH = paths.WP0_FETCHED
RNG = np.random.default_rng(20261130)


def ols_cluster_boot(df, ycol, xcols, cluster_col="host_uid", nboot=1500):
    """Régression OLS avec IC 95 % par bootstrap de grappes (hôtes) ; retourne coeff sur xcols[0]."""
    sub = df.dropna(subset=[ycol, *xcols]).copy()
    if len(sub) < 15 or sub[xcols[0]].nunique() < 2:
        return np.nan, np.nan, np.nan, 0, 0
    X = np.column_stack([np.ones(len(sub))] + [sub[c].to_numpy(float) for c in xcols])
    y = sub[ycol].to_numpy(float)
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    hids = sub[cluster_col].unique()
    gidx = [np.where(sub[cluster_col].to_numpy() == h)[0] for h in hids]
    bs = []
    for _ in range(nboot):
        idx = np.concatenate([gidx[i] for i in RNG.integers(len(hids), size=len(hids))])
        if len(np.unique(X[idx, 1])) < 2:
            continue
        bs.append(np.linalg.lstsq(X[idx], y[idx], rcond=None)[0][1])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    n1 = int((sub[xcols[0]] == 1).sum())
    n0 = int((sub[xcols[0]] == 0).sum())
    return float(b[1]), float(lo), float(hi), n1, n0


def load_all_merged():
    gals = pd.read_csv(paths.WP0_GALAXIES_MASTER, dtype={"objid": str, "specobjid": str, "dr7objid": str})
    quarts = pd.read_csv(paths.WP0_QUARTETS_MASTER)
    gkey = pd.read_csv(FETCH / "gal_coord_key.tsv", sep="\t", dtype=str)
    qkey = pd.read_csv(FETCH / "quartet_coord_key.tsv", sep="\t", dtype=str)

    # Ajouter R_sat-BGG, theta_nn intra-quartet et host_uid
    gals["host_uid"] = np.where(gals["host_pc"].notna(), "H_" + gals["host_pc"].fillna(-1).astype(int).astype(str), gals["quartet_uid"])
    # Calculer theta_nn et R_sat-BGG (via membre rank_dist == 1 du quartet)
    nn_map, rbgg_map = {}, {}
    for quid, g in gals.groupby("quartet_uid"):
        ra, dec = g["RA"].to_numpy(float), g["Dec"].to_numpy(float)
        objs = g["objid"].to_numpy()
        bgg = g.loc[g["rank_dist"].idxmin()]
        da = vg.da_kpc(float(g["z"].mean()))
        for i in range(len(g)):
            seps = [vg.ang_sep_rad(ra[i], dec[i], ra[j], dec[j]) * 206264.8 for j in range(len(g)) if j != i]
            nn_map[(quid, objs[i])] = min(seps) if seps else np.nan
            rbgg_map[(quid, objs[i])] = vg.ang_sep_rad(ra[i], dec[i], float(bgg["RA"]), float(bgg["Dec"])) * da
    gals["theta_nn"] = [nn_map[(r.quartet_uid, r.objid)] for r in gals.itertuples()]
    gals["rbgg_kpc"] = [rbgg_map[(r.quartet_uid, r.objid)] for r in gals.itertuples()]

    # 1. Simard Table 1 (B/T, inclinaison i) — garder le plus proche _r par coord_key
    s1 = pd.read_csv(FETCH / "simard_t1_BT.tsv", sep="\t")
    s1["_r"] = pd.to_numeric(s1["_r"], errors="coerce")
    s1 = s1.sort_values("_r").drop_duplicates("_1").merge(gkey, left_on="_1", right_on="coord_key", how="inner")
    for c in ["(B/T)g", "(B/T)r", "e", "i", "nb", "S2r"]:
        s1[c] = pd.to_numeric(s1[c], errors="coerce")
    s1 = s1.rename(columns={"(B/T)r": "BT_r", "(B/T)g": "BT_g", "e": "e_bulge_t1", "i": "inc_disk_t1"})
    gals = gals.merge(s1[["objid", "BT_r", "BT_g", "e_bulge_t1", "inc_disk_t1"]], on="objid", how="left")

    # 2. Galaxy Zoo DESI (Walmsley+2023)
    gz = pd.read_csv(FETCH / "gz_desi.tsv", sep="\t")
    gz["_r"] = pd.to_numeric(gz["_r"], errors="coerce")
    gz = gz.sort_values("_r").drop_duplicates("_1").merge(gkey, left_on="_1", right_on="coord_key", how="inner")
    gz_num_cols = ["SFSM", "SFFDF", "SFAF", "BSD", "BSL", "BSM", "BSS", "BSNo", "RR", "RIB", "RCS", "MNo", "MMiD", "MMaD", "MM"]
    for c in gz_num_cols:
        gz[c] = pd.to_numeric(gz[c], errors="coerce")
    gz["gzd_disturbed"] = 1.0 - gz["MNo"]  # = MMiD + MMaD + MM
    gz["gzd_maj_merger"] = gz["MMaD"] + gz["MM"]
    gz["gzd_bulge_dom"] = gz["BSD"] + gz["BSL"]
    gals = gals.merge(gz[["objid", *gz_num_cols, "gzd_disturbed", "gzd_maj_merger", "gzd_bulge_dom"]], on="objid", how="left")

    # 3. AllWISE (IRSA) — plus proche correspondance par objid
    w = pd.read_csv(FETCH / "irsa_allwise.csv", dtype={"objid": str, "cc_flags": str})
    w["sep_w"] = vg.ang_sep_rad(w["in_ra"], w["in_dec"], w["ra"], w["dec"]) * 206264.8
    w = w.sort_values("sep_w").drop_duplicates("objid")
    for c in ["w1mpro", "w2mpro", "w3mpro", "w4mpro", "w1snr", "w2snr", "w3snr", "w1gmag", "w2gmag", "w3gmag", "ext_flg"]:
        w[c] = pd.to_numeric(w[c], errors="coerce")
    w["W2_W3"] = w["w2mpro"] - w["w3mpro"]
    w["W1_W2"] = w["w1mpro"] - w["w2mpro"]
    w["W2_W3_ext"] = np.where(w["w2gmag"].notna() & w["w3gmag"].notna(), w["w2gmag"] - w["w3gmag"], w["W2_W3"])
    gals = gals.merge(
        w[["objid", "sep_w", "w1mpro", "w2mpro", "w3mpro", "w2snr", "w3snr", "W2_W3", "W1_W2", "W2_W3_ext", "cc_flags", "ext_flg"]],
        on="objid",
        how="left",
    )

    # 4. SDSS PhotoObjAll (deVAB_r, expAB_r, fracDeV_r)
    ph = pd.read_csv(FETCH / "sdss_photo_shape.csv", dtype={"objid": str}).drop_duplicates("objid")
    for c in ["deVAB_r", "expAB_r", "fracDeV_r", "petroR90_r", "petroR50_r"]:
        ph[c] = pd.to_numeric(ph[c], errors="coerce")
    ph["e_dev"] = 1.0 - ph["deVAB_r"]
    ph["e_exp"] = 1.0 - ph["expAB_r"]
    ph["e_sdss_blend"] = ph["fracDeV_r"] * ph["e_dev"] + (1.0 - ph["fracDeV_r"]) * ph["e_exp"]
    ph["C_petro_all"] = ph["petroR90_r"] / ph["petroR50_r"]
    gals = gals.merge(ph[["objid", "deVAB_r", "expAB_r", "fracDeV_r", "e_dev", "e_exp", "e_sdss_blend", "C_petro_all"]], on="objid", how="left")

    # 5. SDSS galSpecIndx (Mgb, Fe5270, Fe5335 -> [α/Fe] proxy + d4000_n + lick_hd_a complets incl. splits)
    gi = pd.read_csv(FETCH / "sdss_galspecindx.csv", dtype={"specobjid": str}).drop_duplicates("specobjid")
    for c in ["d4000_n", "lick_hd_a", "lick_mgb", "lick_mgb_err", "lick_fe5270", "lick_fe5270_err", "lick_fe5335", "lick_fe5335_err"]:
        gi[c] = pd.to_numeric(gi[c], errors="coerce")
    gi["fe_mean"] = 0.5 * (gi["lick_fe5270"] + gi["lick_fe5335"])
    valid_afe = (gi["lick_mgb"] > 0.5) & (gi["fe_mean"] > 0.5) & (gi["lick_mgb_err"] < 1.0) & (gi["lick_fe5270_err"] < 1.0) & (gi["lick_fe5335_err"] < 1.0)
    gi["mgb_over_fe"] = np.where(valid_afe, gi["lick_mgb"] / gi["fe_mean"], np.nan)
    gi["mgfe_prime"] = np.where(valid_afe, np.sqrt(gi["lick_mgb"] * (0.72 * gi["lick_fe5270"] + 0.28 * gi["lick_fe5335"])), np.nan)
    gals = gals.merge(
        gi[["specobjid", "lick_mgb", "fe_mean", "mgb_over_fe", "mgfe_prime"]].rename(columns={"lick_mgb": "mgb"}),
        on="specobjid",
        how="left",
    )

    # 6. MaNGA DR16 overlap (rayon 3")
    mg = pd.read_csv(FETCH / "sdss_manga_drpall.csv")
    mra, mdec = mg["objra"].to_numpy(float), mg["objdec"].to_numpy(float)
    in_manga = []
    for r in gals.itertuples():
        ddec = np.abs(mdec - r.Dec)
        cand = np.where(ddec < 0.01)[0]
        if len(cand) == 0:
            in_manga.append(False)
        else:
            sep = vg.ang_sep_rad(r.RA, r.Dec, mra[cand], mdec[cand]) * 206264.8
            in_manga.append(bool(sep.min() <= 3.0))
    gals["in_manga"] = in_manga

    # Variables log pour OLS
    gals["is_cg"] = np.where(gals["sample"] == "CG4", 1.0, np.where(gals["sample"] == "Control4C", 0.0, np.nan))
    gals["lrij"] = np.log10(gals["rij"])
    gals["lnel"] = np.log10(gals["n_elig"])
    gals["lrbgg"] = np.log10(np.maximum(gals["rbgg_kpc"], 1.0))
    gals["ltnn"] = np.log10(np.maximum(gals["theta_nn"], 1.0))

    # 7. H I au niveau quartet (ALFALFA α.100 et FASHI)
    alf = pd.read_csv(FETCH / "alfalfa_quartets.tsv", sep="\t")
    fsh = pd.read_csv(FETCH / "fashi_quartets.tsv", sep="\t")
    for df_hi in (alf, fsh):
        df_hi["_r"] = pd.to_numeric(df_hi["_r"], errors="coerce")
    alf = alf.merge(qkey, left_on="_1", right_on="coord_key", how="inner")
    fsh = fsh.merge(qkey, left_on="_1", right_on="coord_key", how="inner")
    for c in ["Vhel", "logMHI", "W50"]:
        alf[c] = pd.to_numeric(alf[c], errors="coerce")
    for c in ["cz", "logMass", "W50", "SNR"]:
        fsh[c] = pd.to_numeric(fsh[c], errors="coerce")

    # Calculer log M*_quartet et masse H I attendue du quartet (xGASS/Catinella+2018 scaling moyen log(MHI/M*) = -0.68*(logM* - 10) - 0.50 sur SF+Q global,
    # plus simple et sans modèle : on compare aussi directement log(M_HI / M*_quartet) et le taux de détection à log M*_quartet et z_q fixés !)
    q_mstar = gals.groupby("quartet_uid")["lgm"].apply(lambda s: np.log10(np.sum(10.0 ** s.dropna())) if s.notna().any() else np.nan).rename("logMstar_q")
    q_n_sf = gals[gals["rank_dist"] > 1].groupby("quartet_uid")["sSFR"].apply(lambda s: (s >= -11.0).sum()).rename("n_sf_sat")
    quarts = quarts.merge(q_mstar, on="quartet_uid", how="left").merge(q_n_sf, on="quartet_uid", how="left")
    quarts["host_uid"] = np.where(quarts["host_pc"].notna(), "H_" + quarts["host_pc"].fillna(-1).astype(int).astype(str), quarts["quartet_uid"])

    def agg_hi(hi_df, vcol, mcol, prefix, beam_arcsec=180.0, dv_max=500.0):
        rows = []
        grouped = {k: g for k, g in hi_df.groupby("quartet_uid")}
        for r in quarts.itertuples():
            vq = vg.C_KMS * r.zq
            rmax = max(beam_arcsec, 1.2 * r.theta_G_arcsec)
            g = grouped.get(r.quartet_uid)
            if g is None:
                rows.append((r.quartet_uid, 0, np.nan))
                continue
            m = (g["_r"] <= rmax) & (np.abs(g[vcol] - vq) <= dv_max) & g[mcol].notna()
            if m.any():
                mtot = float(np.sum(10.0 ** g.loc[m, mcol]))
                rows.append((r.quartet_uid, int(m.sum()), np.log10(mtot)))
            else:
                rows.append((r.quartet_uid, 0, np.nan))
        return pd.DataFrame(rows, columns=["quartet_uid", f"n_{prefix}", f"logMHI_{prefix}"])

    quarts = quarts.merge(agg_hi(alf, "Vhel", "logMHI", "alf"), on="quartet_uid", how="left")
    quarts = quarts.merge(agg_hi(fsh, "cz", "logMass", "fsh"), on="quartet_uid", how="left")
    quarts["det_alf"] = (quarts["n_alf"] > 0).astype(float)
    quarts["det_fsh"] = (quarts["n_fsh"] > 0).astype(float)
    quarts["det_any_hi"] = ((quarts["n_alf"] > 0) | (quarts["n_fsh"] > 0)).astype(float)
    quarts["logMHI_best"] = quarts["logMHI_fsh"].fillna(quarts["logMHI_alf"])
    quarts["log_fHI_q"] = quarts["logMHI_best"] - quarts["logMstar_q"]
    quarts["is_cg"] = np.where(quarts["sample"] == "CG4", 1.0, np.where(quarts["sample"] == "Control4C", 0.0, np.nan))
    quarts["lrij"] = np.log10(quarts["rij"])
    quarts["lnel"] = np.log10(quarts["n_elig"])
    return gals, quarts


def main():
    values = ValueStore("gemini_analyse_wp0_complete", source=__file__)

    def record(key, est, lo, hi, decimals=3, scale=1.0, note=""):
        """Estimation et IC (les contrastes non calculables, NaN, ne sont pas enregistrés)."""
        if np.isfinite([est, lo, hi]).all():
            values.add_estimate(key, est, lo, hi, decimals, scale=scale, note=note)

    # Abréviations des clés de valeurs
    subset_keys = {"Tous satellites (94–219 kpc)": "all", "Satellites éteints sSFR < -11": "quenched",
                   "Satellites GZ1 Elliptical": "elliptical", "Satellites GZ1 Elliptical & éteints": "elliptical_quenched",
                   "Satellites SF sSFR >= -11 [témoin]": "sf", "Satellites sans voisin < 55\" (θ_nn >= 55\")": "wide",
                   "Satellites éteints (sSFR < -11)": "quenched", "Satellites SF (sSFR >= -11)": "sf"}
    column_keys = {"BT_r": "bt", "inc_disk_t1": "inc", "e": "esimard", "e_dev": "edev", "e_exp": "eexp",
                   "e_sdss_blend": "eblend", "fracDeV_r": "fracdev", "RR": "rr", "RCS": "rcs",
                   "gzd_bulge_dom": "bulge", "gzd_disturbed": "disturbed", "MMiD": "mmid",
                   "gzd_maj_merger": "major", "MM": "mm", "SFSM": "smooth", "wise_passive": "passive",
                   "wise_canyon": "canyon", "wise_canyon_zucker": "canyonz", "wise_sf": "sf",
                   "W2_W3_det": "colourdet", "W2_W3": "colour"}

    gals, quarts = load_all_merged()
    sat = gals[gals["rank_dist"] > 1].copy()
    sat_w = sat[sat["rij"].between(94, 219) & sat["sample"].isin(["CG4", "Control4C"])].copy()
    sat_sp = sat[sat["sample"] == "CG4_Split"].copy()
    sat_t = sat[(sat["rij"] < 94) & sat["sample"].isin(["CG4", "Control4C"])].copy()

    print("=== COUVERTURE DES CROISEMENTS WP0 (satellites) ===")
    for sample_key, sname, df in [("cg4", "CG4 (62, N_sat=186)", sat[sat["sample"] == "CG4"]),
                                  ("splits", "CG4_Split (16, N_sat=48)", sat_sp),
                                  ("control", "Control4C (703, N_sat=2109)", sat[sat["sample"] == "Control4C"])]:
        values.add_count(f"coverage_{sample_key}_satellites", len(df))
        for column, short in (("BT_r", "bt"), ("MNo", "gzd"), ("W2_W3", "wise"), ("e_dev", "shape"),
                              ("mgb_over_fe", "alphafe")):
            values.add_percent(f"coverage_{sample_key}_{short}", df[column].notna().mean(), 1)
        print(
            f"  {sname:28s} : Simard_T1(B/T)={df['BT_r'].notna().mean():.1%}, "
            f"GZ-DESI={df['MNo'].notna().mean():.1%}, AllWISE={df['W2_W3'].notna().mean():.1%}, "
            f"SDSS_shape={df['e_dev'].notna().mean():.1%}, [α/Fe]={df['mgb_over_fe'].notna().mean():.1%}, "
            f"MaNGA={df['in_manga'].sum()}/{len(df)}"
        )

    covs_base = ["is_cg", "lrij", "lgm", "lnel", "logM180", "lrbgg", "z"]
    covs_full = [*covs_base, "ltnn"]

    # =========================================================================
    # 1. SIMARD TABLE 1 (B/T, i) + SDSS (deVAB_r, expAB_r, fracDeV_r) + GZ DESI (RR)
    # =========================================================================
    print("\n=== 1. STRUCTURE INTERNE : B/T (Simard T1), inclinaison i, SDSS e_dev/e_exp/fracDeV, GZ DESI RR (94–219 kpc) ===")
    for sub_lbl, m in [
        ("Tous satellites (94–219 kpc)", np.ones(len(sat_w), bool)),
        ("Satellites éteints sSFR < -11", sat_w["sSFR"] < -11),
        ("Satellites GZ1 Elliptical", sat_w["morphology"] == "Elliptical"),
        ("Satellites GZ1 Elliptical & éteints", (sat_w["morphology"] == "Elliptical") & (sat_w["sSFR"] < -11)),
        ("Satellites SF sSFR >= -11 [témoin]", sat_w["sSFR"] >= -11),
    ]:
        sub = sat_w[m]
        print(f"\n  -- {sub_lbl} --")
        for col, scale, desc in [
            ("BT_r", 1.0, "(B/T)_r Simard Table 1"),
            ("inc_disk_t1", 1.0, "Inclinaison disque i (deg, Simard T1)"),
            ("e", 1.0, "Ellipticité Simard T3 (rappel)"),
            ("e_dev", 1.0, "Ellipticité SDSS 1 - deVAB_r"),
            ("e_exp", 1.0, "Ellipticité SDSS 1 - expAB_r"),
            ("e_sdss_blend", 1.0, "Ellipticité SDSS pondérée fracDeV"),
            ("fracDeV_r", 1.0, "Fraction deVaucouleurs fracDeV_r"),
            ("RR", 100.0, "GZ DESI 'Completely round' RR (pts)"),
            ("RCS", 100.0, "GZ DESI 'Cigar-shaped' RCS (pts)"),
            ("gzd_bulge_dom", 100.0, "GZ DESI Bulbe dom.+large BSD+BSL (pts)"),
        ]:
            est, lo, hi, n1, n0 = ols_cluster_boot(sub, col, covs_full)
            m1 = sub.loc[sub["is_cg"] == 1, col].median()
            m0 = sub.loc[sub["is_cg"] == 0, col].median()
            print(f"  {desc:40s} (n={n1:3d},{n0:3d}) med={m1:6.3f}/{m0:6.3f} | Δ={scale*est:+7.3f} [{scale*lo:+7.3f};{scale*hi:+7.3f}]")
            record(f"wp0_{subset_keys[sub_lbl]}_{column_keys[col]}", est, lo, hi, 2 if scale == 100 else 3,
                   scale=scale, note=f"{desc}, CG4 - Control4C, n = {n1}, {n0}")

    # Comparaison directe des 16 splits sur e_dev, e_exp, BT_r, RR (pour tester un biais d'encombrement)
    sp_q = sat_sp[sat_sp["sSFR"] < -11]
    print("\n  -- Contrôle d'encombrement sur les 16 splits (satellites éteints sSFR < -11, N=%d) --" % len(sp_q))
    for col, desc in [("e_dev", "SDSS 1 - deVAB_r"), ("e_exp", "SDSS 1 - expAB_r"), ("e_sdss_blend", "SDSS e pondérée"),
                      ("BT_r", "(B/T)_r Simard T1"), ("inc_disk_t1", "Inclinaison i (deg)"), ("RR", "GZ DESI RR")]:
        mc = sat_w.loc[(sat_w["is_cg"] == 1) & (sat_w["sSFR"] < -11), col].median()
        m4 = sat_w.loc[(sat_w["is_cg"] == 0) & (sat_w["sSFR"] < -11), col].median()
        ms = sp_q[col].median()
        print(f"    {desc:24s} : CG4={mc:.3f} | Control4C={m4:.3f} | 16 Splits={ms:.3f} (n={sp_q[col].notna().sum()})")

    # =========================================================================
    # 2. GALAXY ZOO DESI : PERTURBATIONS ET FUSIONS (WP0 de Claude !)
    # =========================================================================
    print("\n=== 2. GALAXY ZOO DESI : PERTURBATIONS & FUSIONS (94–219 kpc + contrôle θ_nn + 16 splits) ===")
    for sub_lbl, sub in [
        ("Tous satellites (94–219 kpc)", sat_w),
        ("Satellites sans voisin < 55\" (θ_nn >= 55\")", sat_w[sat_w["theta_nn"] >= 55]),
        ("Satellites éteints (sSFR < -11)", sat_w[sat_w["sSFR"] < -11]),
        ("Satellites SF (sSFR >= -11)", sat_w[sat_w["sSFR"] >= -11]),
    ]:
        print(f"\n  -- {sub_lbl} --")
        for col, desc in [
            ("gzd_disturbed", "Vote perturbé+fusion (1 - MNo) [pts]"),
            ("MMiD", "Perturbation mineure MMiD [pts]"),
            ("gzd_maj_merger", "Perturb. majeure + fusion (MMaD+MM) [pts]"),
            ("MM", "Fusion MM seule [pts]"),
            ("SFSM", "Lisse (Smooth SFSM) [pts]"),
        ]:
            e1, l1, h1, n1, n0 = ols_cluster_boot(sub, col, covs_base)
            e2, l2, h2, _, _ = ols_cluster_boot(sub, col, covs_full)
            m1 = sub.loc[sub["is_cg"] == 1, col].mean() * 100
            m0 = sub.loc[sub["is_cg"] == 0, col].mean() * 100
            print(f"  {desc:42s} (n={n1:3d},{n0:3d}) moy={m1:4.1f}%/{m0:4.1f}% | "
                  f"sans θ_nn: {100*e1:+5.2f} [{100*l1:+5.2f};{100*h1:+5.2f}] | +θ_nn: {100*e2:+5.2f} [{100*l2:+5.2f};{100*h2:+5.2f}]")
            prefix = f"gzd_{subset_keys[sub_lbl]}_{column_keys[col]}"
            record(prefix, e1, l1, h1, 2, scale=100, note=f"vote points without theta_nn, n = {n1}, {n0}")
            record(f"{prefix}_tnn", e2, l2, h2, 2, scale=100, note="vote points with theta_nn")

    # Fraction binaire perturbée (1-MNo > 0.35 et MMaD+MM > 0.20) + 16 splits + < 94 kpc
    for df_ in (sat_w, sat_sp, sat_t):
        df_["flag_dist35"] = np.where(df_["gzd_disturbed"].notna(), (df_["gzd_disturbed"] > 0.35).astype(float), np.nan)
        df_["flag_maj20"] = np.where(df_["gzd_maj_merger"].notna(), (df_["gzd_maj_merger"] > 0.20).astype(float), np.nan)
    print("\n  -- Comparaison directe fractions GZ DESI (94–219 kpc vs 16 splits vs < 94 kpc) --")
    for lbl, df_ in [
        ("CG4 (94–219 kpc)", sat_w[sat_w["is_cg"] == 1]),
        ("Control4C (94–219 kpc)", sat_w[sat_w["is_cg"] == 0]),
        ("16 Splits (étalon projection)", sat_sp),
        ("CG4 (< 94 kpc)", sat_t[sat_t["is_cg"] == 1]),
        ("Control4C (< 94 kpc)", sat_t[sat_t["is_cg"] == 0]),
    ]:
        print(
            f"    {lbl:30s} (n={df_['gzd_disturbed'].notna().sum():3d}) : "
            f"<1-MNo>={df_['gzd_disturbed'].mean()*100:4.1f}%, <MMaD+MM>={df_['gzd_maj_merger'].mean()*100:4.1f}%, "
            f"frac(1-MNo>0,35)={df_['flag_dist35'].mean()*100:4.1f}%, frac(MMaD+MM>0,20)={df_['flag_maj20'].mean()*100:4.1f}%"
        )

    # =========================================================================
    # 3. ALLWISE : CANYON MI-IR (W2 - W3)
    # =========================================================================
    print("\n=== 3. ALLWISE : CANYON MI-INFRAROUGE (W2 - W3) (94–219 kpc + < 94 kpc + 16 splits) ===")
    # Définitions standard (Alatalo+2014 / Zucker+2016 / Cluver+2020) :
    #   Passif : W2-W3 < 1.5 (ou non détecté en W3 : w3snr < 2)
    #   Canyon (transition mi-IR) : 1.5 <= W2-W3 < 3.0 ET w3snr >= 2
    #   Actif SF : W2-W3 >= 3.0 ET w3snr >= 2
    for df_ in (sat_w, sat_sp, sat_t):
        valid_w = df_["W2_W3"].notna()
        det_w3 = valid_w & (df_["w3snr"] >= 2.0)
        df_["wise_passive"] = np.where(valid_w, ((~det_w3) | (df_["W2_W3"] < 1.5)).astype(float), np.nan)
        df_["wise_canyon"] = np.where(valid_w, (det_w3 & (df_["W2_W3"] >= 1.5) & (df_["W2_W3"] < 3.0)).astype(float), np.nan)
        df_["wise_canyon_zucker"] = np.where(valid_w, (det_w3 & (df_["W2_W3"] >= 1.2) & (df_["W2_W3"] < 2.8)).astype(float), np.nan)
        df_["wise_sf"] = np.where(valid_w, (det_w3 & (df_["W2_W3"] >= 3.0)).astype(float), np.nan)
        df_["W2_W3_det"] = np.where(det_w3, df_["W2_W3"], np.nan)

    for col, sc, desc in [
        ("wise_passive", 100.0, "Fraction passive WISE (W2-W3<1,5 ou S/N<2) [pts]"),
        ("wise_canyon", 100.0, "Fraction canyon (1,5<=W2-W3<3,0, S/N>=2) [pts]"),
        ("wise_canyon_zucker", 100.0, "Fraction canyon (1,2<=W2-W3<2,8, S/N>=2) [pts]"),
        ("wise_sf", 100.0, "Fraction active WISE (W2-W3>=3,0, S/N>=2) [pts]"),
        ("W2_W3_det", 1.0, "Couleur W2 - W3 (détections W3 S/N>=2) [mag]"),
        ("W2_W3", 1.0, "Couleur W2 - W3 (tous, incl. bornes sup.) [mag]"),
    ]:
        e1, l1, h1, n1, n0 = ols_cluster_boot(sat_w, col, covs_full)
        m1 = sat_w.loc[sat_w["is_cg"] == 1, col].mean() * sc
        m0 = sat_w.loc[sat_w["is_cg"] == 0, col].mean() * sc
        print(f"  {desc:48s} (n={n1:3d},{n0:3d}) moy={m1:5.1f}/{m0:5.1f} | Δ={sc*e1:+6.2f} [{sc*l1:+6.2f};{sc*h1:+6.2f}]")
        record(f"wise_{column_keys[col]}", e1, l1, h1, 2, scale=sc, note=f"{desc}, n = {n1}, {n0}")

    print("\n  -- Distribution brute WISE (94–219 kpc vs 16 splits vs < 94 kpc) --")
    for lbl, df_ in [
        ("CG4 (94–219 kpc)", sat_w[sat_w["is_cg"] == 1]),
        ("Control4C (94–219 kpc)", sat_w[sat_w["is_cg"] == 0]),
        ("16 Splits", sat_sp),
        ("CG4 (< 94 kpc)", sat_t[sat_t["is_cg"] == 1]),
        ("Control4C (< 94 kpc)", sat_t[sat_t["is_cg"] == 0]),
    ]:
        print(
            f"    {lbl:24s} (n={df_['W2_W3'].notna().sum():3d}) : "
            f"Passif={df_['wise_passive'].mean()*100:4.1f}%, Canyon(1.5-3)={df_['wise_canyon'].mean()*100:4.1f}%, "
            f"SF(>=3)={df_['wise_sf'].mean()*100:4.1f}%, médiane W2-W3(det)={df_['W2_W3_det'].median():.2f}"
        )

    # =========================================================================
    # 4. GAZ H I AU NIVEAU QUARTET : ALFALFA α.100 & FASHI
    # =========================================================================
    print("\n=== 4. GAZ H I AU NIVEAU QUARTET (ALFALFA α.100 & FASHI VizieR) ===")
    qw = quarts[quarts["rij"].between(94, 219) & quarts["sample"].isin(["CG4", "Control4C"])].copy()
    qsp = quarts[quarts["sample"] == "CG4_Split"].copy()
    qt = quarts[(quarts["rij"] < 94) & quarts["sample"].isin(["CG4", "Control4C"])].copy()
    q_all = quarts[quarts["sample"].isin(["CG4", "Control4C"])].copy()

    # Vérifier le taux brut par empreinte
    for survey_key, survey, fp_col, det_col, m_col in [
        ("alfalfa", "ALFALFA α.100 (empreinte 0<=δ<=36, 7.5h-16.5h)", "in_alfalfa", "det_alf", "logMHI_alf"),
        ("fashi", "FASHI VizieR (zone δ -14..+66)", "in_fashi_dec", "det_fsh", "logMHI_fsh"),
        ("union", "Union ALFALFA + FASHI (zone δ -14..+66)", "in_fashi_dec", "det_any_hi", "logMHI_best"),
    ]:
        print(f"\n  -- {survey} --")
        for lbl_key, (lbl, df_) in zip(("cg4", "control", "cg4all", "splits", "cg4tight", "controltight"), [
            ("CG4 (94–219 kpc)", qw[(qw["is_cg"] == 1) & qw[fp_col]]),
            ("Control4C (94–219 kpc)", qw[(qw["is_cg"] == 0) & qw[fp_col]]),
            ("CG4 (tous, 62)", q_all[(q_all["is_cg"] == 1) & q_all[fp_col]]),
            ("16 Splits", qsp[qsp[fp_col]]),
            ("CG4 (< 94 kpc)", qt[(qt["is_cg"] == 1) & qt[fp_col]]),
            ("Control4C (< 94 kpc)", qt[(qt["is_cg"] == 0) & qt[fp_col]]),
        ]):
            ndet = int(df_[det_col].sum())
            ntot = len(df_)
            fdet = ndet / ntot * 100 if ntot else np.nan
            m_med = df_[m_col].median()
            fhi_med = (df_[m_col] - df_["logMstar_q"]).median()
            print(f"    {lbl:26s} : {ndet:3d}/{ntot:3d} ({fdet:5.1f}%) ; médiane logM_HI={m_med:5.2f}, log(M_HI/M*_q)={fhi_med:+5.2f}")
            values.add_count(f"hiq_{survey_key}_{lbl_key}_detected", ndet)
            values.add_count(f"hiq_{survey_key}_{lbl_key}_quartets", ntot)

        # Contraste ajusté dans 94-219 kpc (contrôlant lrij, logMstar_q, lnel, zq)
        sub_hi = qw[qw[fp_col]].copy()
        sub_hi["log_fhi_s"] = sub_hi[m_col] - sub_hi["logMstar_q"]
        e_d, l_d, h_d, n1, n0 = ols_cluster_boot(sub_hi, det_col, ["is_cg", "lrij", "logMstar_q", "lnel", "zq"])
        e_m, l_m, h_m, m1, m0 = ols_cluster_boot(sub_hi, "log_fhi_s", ["is_cg", "lrij", "logMstar_q", "lnel", "zq"])
        print(f"    Contraste ajusté 94–219 kpc : Δ(détection)={100*e_d:+5.1f} [{100*l_d:+5.1f};{100*h_d:+5.1f}] pts (n={n1},{n0}) ; "
              f"Δlog(M_HI/M*_q) [détectés]={e_m:+.3f} [{l_m:+.3f};{h_m:+.3f}] dex (n={m1},{m0})")
        record(f"hiq_{survey_key}_contrast", e_d, l_d, h_d, 1, scale=100, note="detection points, 94-219 kpc")
        record(f"hiq_{survey_key}_gas_fraction", e_m, l_m, h_m, 3, note="dex, detected quartets")

    # =========================================================================
    # 5. HORLOGE [α/Fe] (SDSS galSpecIndx : Mgb/<Fe> et [MgFe]')
    # =========================================================================
    print("\n=== 5. HORLOGE [α/Fe] (SDSS galSpecIndx : Mgb/<Fe> et [MgFe]') (94–219 kpc) ===")
    for sub_lbl, m in [
        ("Tous satellites (94–219 kpc)", np.ones(len(sat_w), bool)),
        ("Satellites éteints (sSFR < -11)", sat_w["sSFR"] < -11),
        ("Satellites GZ1 Elliptical", sat_w["morphology"] == "Elliptical"),
    ]:
        sub = sat_w[m]
        e1, l1, h1, n1, n0 = ols_cluster_boot(sub, "mgb_over_fe", covs_base)
        e2, l2, h2, _, _ = ols_cluster_boot(sub, "mgb_over_fe", [*covs_base, "mgfe_prime"])
        e3, l3, h3, _, _ = ols_cluster_boot(sub, "mgfe_prime", covs_base)
        m1 = sub.loc[sub["is_cg"] == 1, "mgb_over_fe"].median()
        m0 = sub.loc[sub["is_cg"] == 0, "mgb_over_fe"].median()
        print(f"  {sub_lbl:34s} (n={n1:3d},{n0:3d}) med Mgb/<Fe>={m1:.3f}/{m0:.3f} | "
              f"Δ(Mgb/<Fe>)={e1:+.3f} [{l1:+.3f};{h1:+.3f}] | à [MgFe]' fixé={e2:+.3f} [{l2:+.3f};{h2:+.3f}] | "
              f"Δ[MgFe]'={e3:+.3f} [{l3:+.3f};{h3:+.3f}]")
        alpha_key = {"Tous satellites (94–219 kpc)": "all", "Satellites éteints (sSFR < -11)": "quenched",
                     "Satellites GZ1 Elliptical": "elliptical"}[sub_lbl]
        record(f"alphafe_{alpha_key}", e1, l1, h1)
        record(f"alphafe_{alpha_key}_at_mgfe", e2, l2, h2)
        record(f"mgfe_{alpha_key}", e3, l3, h3)

    # =========================================================================
    # 6. RECOUVREMENT EXACT MaNGA DR16
    # =========================================================================
    print("\n=== 6. RECOUVREMENT EXACT MaNGA DR16 ===")
    for manga_key, (lbl, df_) in zip(("cg4", "cg4window", "cg4tight", "splits", "control", "controlwindow"), [
        ("CG4 (62) — tous membres / satellites", gals[gals["sample"] == "CG4"]),
        ("CG4 (94–219 kpc) — tous / satellites", gals[(gals["sample"] == "CG4") & gals["rij"].between(94, 219)]),
        ("CG4 (< 94 kpc) — tous / satellites", gals[(gals["sample"] == "CG4") & (gals["rij"] < 94)]),
        ("16 Splits — tous / satellites", gals[gals["sample"] == "CG4_Split"]),
        ("Control4C (703) — tous / satellites", gals[gals["sample"] == "Control4C"]),
        ("Control4C (94–219 kpc) — tous / sat.", gals[(gals["sample"] == "Control4C") & gals["rij"].between(94, 219)]),
    ]):
        n_all = int(df_["in_manga"].sum())
        n_sat = int(df_.loc[df_["rank_dist"] > 1, "in_manga"].sum())
        n_sat_q = int(df_.loc[(df_["rank_dist"] > 1) & (df_["sSFR"] < -11), "in_manga"].sum())
        print(f"  {lbl:40s} : {n_all:3d} galaxies (dont {n_sat:3d} satellites, {n_sat_q:3d} satellites éteints)")
        values.add_count(f"manga_{manga_key}_galaxies", n_all)
        values.add_count(f"manga_{manga_key}_satellites", n_sat)
        values.add_count(f"manga_{manga_key}_quenched", n_sat_q)
    values.write()


if __name__ == "__main__":
    main()
