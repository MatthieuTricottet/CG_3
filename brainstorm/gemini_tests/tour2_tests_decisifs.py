"""Tour 2 (Gemini, 30 novembre 2026) : quatre tests confirmatoires/discriminants en réponse à Codex et Claude.

Respecte les 3 règles proposées par Claude :
  1. Parent-first (reconstruit les 764 cœurs parents de Codex avant toute étiquette CG).
  2. Contrôles positifs pour chaque nul WP0 (paires serrées < 30 kpc pour WISE, Hδ_A, Hα ;
     gradients en log M_180 et R_ij dans le parent pour H I ALFALFA & FASHI).
  3. Statut confirmatoire vs exploratoire déclaré explicitement pour chaque test.

Tests exécutés :
  1. [CONFIRMATOIRE — Claude §3] Formes Tractor simultanément déblendées de Legacy Surveys DR9
     (ls_dr9_tractor.csv : e_Tractor, sersic, fracflux_r, unWISE forcé W2-W3) sur l'anomalie
     d'ellipticité Δe et l'interaction Δe_Q - Δe_SF (4 définitions de Q de Codex + contrôle
     de fracflux_r et du flux de surface du plus proche voisin brillant L_nn / θ_nn²).
  2. [CONFIRMATOIRE — Claude §2] Contrôles positifs sur les mêmes paires physiques serrées
     (P30 < 30 kpc, P60 30-60 kpc, J60 projetées) pour AllWISE W2-W3, Hα EW, Hδ_A, PSB,
     plus sensibilité H I (ALFALFA & FASHI) à log M_180 et R_ij dans les 764 cœurs parents,
     et audit de la couverture ciel FASHI DR1 (anneau 0,2°-2,0°, fashi_sky_density.csv).
  3. [CONFIRMATOIRE — Codex §2 & Claude §4] Nature du halo disqualifiant externe dans les
     22 cœurs « voisin externe seul » de Codex (masse log M_h,ext, richesse N_ext, |Δv_ext|,
     distance R_ext/r_200,ext dans SDSS(L) group.dat, et corrélation f_E vs log M_h,ext).

Exécution depuis la racine de CG_3 (hors ligne) : python -m cg3 --only gemini_tour2_tests_decisifs
Les valeurs citées dans l'article sont écrites dans paper/values/gemini_tour2_tests_decisifs.tex.
"""

import contextlib
import io
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import ValueStore

ROOT = Path(__file__).resolve().parents[1]
BASE = Path(__file__).resolve().parent
FETCH = paths.WP0_FETCHED
DATA = paths.PAPER2_DATA

sys.path.insert(0, str(BASE))
sys.path.insert(0, str(ROOT / "claude_tests"))
with contextlib.redirect_stdout(io.StringIO()):
    import analyse_wp0_complete as aw
    import verif_donnees_gemini as vg
    import tour2_controle_positif as cp

RNG = np.random.default_rng(20261130)
NBOOT = 1500
C_KMS = 299792.458
VALUES = ValueStore("gemini_tour2_tests_decisifs", source=__file__)


def record(key, est, lo, hi, decimals=3, scale=1.0, note=""):
    """Estimation et IC dans VALUES (les contrastes non calculables, NaN, ne sont pas enregistrés)."""
    if np.isfinite([est, lo, hi]).all():
        VALUES.add_estimate(key, est, lo, hi, decimals, scale=scale, note=note)


def ols_interaction_boot(df, ycol, qcol, covs, cluster_col="host_uid", nboot=NBOOT):
    """Modèle saturé y ~ Q * (is_cg + covs) : retourne (Δ_Q, Δ_SF, Δ_Q - Δ_SF) et IC 95 % par hôte."""
    sub = df.dropna(subset=[ycol, qcol, "is_cg", *covs]).copy()
    sub["Q"] = sub[qcol].astype(float)
    base_cols = ["is_cg", *covs]
    # Matrice de design saturée : [1, is_cg, covs..., Q, Q*is_cg, Q*covs...]
    Xb = np.column_stack([np.ones(len(sub))] + [sub[c].to_numpy(float) for c in base_cols])
    Q = sub["Q"].to_numpy(float)[:, None]
    X = np.hstack([Xb, Q * Xb])
    y = sub[ycol].to_numpy(float)
    p = Xb.shape[1]  # index 1 = is_cg (SF), index p+1 = Q:is_cg (interaction), 1 + (p+1) = Q=1

    def est_vec(Xm, ym):
        b = np.linalg.lstsq(Xm, ym, rcond=None)[0]
        return np.array([b[1] + b[p + 1], b[1], b[p + 1]])  # [Q=1, Q=0, interaction]

    pt = est_vec(X, y)
    hids = sub[cluster_col].unique()
    gidx = [np.flatnonzero(sub[cluster_col].to_numpy() == h) for h in hids]
    draws = []
    for _ in range(nboot):
        idx = np.concatenate([gidx[i] for i in RNG.integers(len(hids), size=len(hids))])
        if len(np.unique(sub["is_cg"].to_numpy()[idx])) < 2:
            continue
        draws.append(est_vec(X[idx], y[idx]))
    draws = np.array(draws)
    lo, hi = np.percentile(draws, [2.5, 97.5], axis=0)
    nq1 = int(((sub["is_cg"] == 1) & (sub["Q"] == 1)).sum())
    nq0 = int(((sub["is_cg"] == 0) & (sub["Q"] == 1)).sum())
    ns1 = int(((sub["is_cg"] == 1) & (sub["Q"] == 0)).sum())
    ns0 = int(((sub["is_cg"] == 0) & (sub["Q"] == 0)).sum())
    return pt, lo, hi, (nq1, nq0, ns1, ns0)


def part1_tractor_test(gals):
    print("=== PARTIE 1 [CONFIRMATOIRE] : TEST DISCRIMINANT LEGACY SURVEYS DR9 TRACTOR ===")
    tr = pd.read_csv(FETCH / "ls_dr9_tractor.csv", dtype={"objid": str}).drop_duplicates("objid")
    for c in ["sep_arcsec", "shape_r", "shape_e1", "shape_e2", "sersic", "flux_r", "fracflux_r",
              "flux_w1", "flux_w2", "flux_w3", "flux_ivar_w2", "flux_ivar_w3", "fracflux_w3"]:
        tr[c] = pd.to_numeric(tr[c], errors="coerce")

    # Ellipticité Tractor exacte : eps = sqrt(e1^2 + e2^2) = (1 - b/a)/(1 + b/a) => e = 1 - b/a = 2*eps/(1 + eps)
    eps = np.hypot(tr["shape_e1"], tr["shape_e2"])
    tr["e_tractor"] = np.where(tr["type"].isin(["EXP", "DEV", "SER", "REX"]), 2.0 * eps / (1.0 + eps), np.nan)
    tr["e_tractor_all"] = 2.0 * eps / (1.0 + eps)
    # Photométrie forcée unWISE (flux en nanomaggies -> Vega : m_W2 = 22.5 - 2.5*log10(f2) - 3.339, m_W3 = 22.5 - 2.5*log10(f3) - 5.174)
    w2_snr = tr["flux_w2"] * np.sqrt(np.maximum(tr["flux_ivar_w2"], 0.0))
    w3_snr = tr["flux_w3"] * np.sqrt(np.maximum(tr["flux_ivar_w3"], 0.0))
    tr["unwise_w3_snr"] = w3_snr
    valid_w = (tr["flux_w2"] > 0) & (tr["flux_w3"] > 0) & (w2_snr >= 3.0) & (w3_snr >= 2.0)
    tr["unwise_W2_W3"] = np.where(valid_w, -2.5 * np.log10(tr["flux_w2"] / tr["flux_w3"]) + (5.174 - 3.339), np.nan)
    tr["unwise_passive"] = np.where((tr["flux_w2"] > 0) & (w2_snr >= 3.0), ((~valid_w) | (tr["unwise_W2_W3"] < 1.5)).astype(float), np.nan)
    tr["unwise_canyon"] = np.where((tr["flux_w2"] > 0) & (w2_snr >= 3.0), (valid_w & (tr["unwise_W2_W3"] >= 1.5) & (tr["unwise_W2_W3"] < 3.0)).astype(float), np.nan)

    g = gals.merge(tr[["objid", "type", "shape_r", "e_tractor", "sersic", "fracflux_r",
                       "unwise_W2_W3", "unwise_w3_snr", "unwise_passive", "unwise_canyon", "fracflux_w3"]],
                   on="objid", how="left")

    # Indice de lumière de voisin brillant dans le quartet : max_j (L_j / theta_ij^2) en unités arbitraires (log10)
    nn_flux = {}
    for quid, grp in g.groupby("quartet_uid"):
        ra, dec = grp["RA"].to_numpy(float), grp["Dec"].to_numpy(float)
        mr = grp["M_r"].to_numpy(float)
        lum = 10.0 ** (-0.4 * (mr + 21.0))
        objs = grp["objid"].to_numpy()
        for i in range(len(grp)):
            vals = []
            for j in range(len(grp)):
                if i != j:
                    th = max(vg.ang_sep_rad(ra[i], dec[i], ra[j], dec[j]) * 206264.8, 1.0)
                    vals.append(lum[j] / (th ** 2))
            nn_flux[(quid, objs[i])] = np.log10(max(vals)) if vals else np.nan
    g["log_nn_sflux"] = [nn_flux[(r.quartet_uid, r.objid)] for r in g.itertuples()]

    sat = g[g["rank_dist"] > 1].copy()
    sw = sat[sat["rij"].between(94, 219) & sat["sample"].isin(["CG4", "Control4C"])].copy()
    sp = sat[sat["sample"] == "CG4_Split"].copy()

    # Vérification de calibration : corrélation e_Tractor vs e_dev (SDSS) et unWISE vs AllWISE
    m_cal = sw[["e_tractor", "e_dev"]].dropna()
    m_wcal = sw[["unwise_W2_W3", "W2_W3"]].dropna()
    print(f"Couverture Tractor (satellites 94–219 kpc) : CG4 = {sw.loc[sw.is_cg==1, 'e_tractor'].notna().mean():.1%}, "
          f"Control4C = {sw.loc[sw.is_cg==0, 'e_tractor'].notna().mean():.1%}, Splits = {sp['e_tractor'].notna().mean():.1%}")
    VALUES.add_percent("tractor_coverage_cg4", sw.loc[sw.is_cg == 1, "e_tractor"].notna().mean(), 1)
    VALUES.add_percent("tractor_coverage_control", sw.loc[sw.is_cg == 0, "e_tractor"].notna().mean(), 1)
    VALUES.add_percent("tractor_coverage_splits", sp["e_tractor"].notna().mean(), 1)
    print(f"Calibration : corr(e_Tractor, e_SDSS_deV) = {m_cal['e_tractor'].corr(m_cal['e_dev']):.3f} (n={len(m_cal)}) ; "
          f"médiane(unWISE - AllWISE W2-W3) = {(m_wcal['unwise_W2_W3'] - m_wcal['W2_W3']).median():+.3f} mag (n={len(m_wcal)})")
    VALUES.add("tractor_corr_edev", m_cal["e_tractor"].corr(m_cal["e_dev"]), 3, note="corr(e_Tractor, e_SDSS deV)")
    VALUES.add_count("tractor_corr_n", len(m_cal))
    VALUES.add("unwise_offset", (m_wcal["unwise_W2_W3"] - m_wcal["W2_W3"]).median(), 3, signed=True, note="mag")
    print(f"Médiane fracflux_r (lumière de voisin contaminante) : CG4={sw.loc[sw.is_cg==1,'fracflux_r'].median():.4f}, "
          f"4C={sw.loc[sw.is_cg==0,'fracflux_r'].median():.4f}, Splits={sp['fracflux_r'].median():.4f}")

    # Définitions d'activité de Codex + GZ1 E
    sw["Q_ssfr"] = (sw["sSFR"] < -11.0).where(sw["sSFR"].notna())
    sw["Q_d4000"] = (sw["d4000_n"] >= 1.6).where(sw["d4000_n"].notna())
    sw["Q_weakHa"] = (sw["h_alpha_eqw"] >= -3.0).where(sw["h_alpha_eqw"].notna())
    sw["Q_gzE"] = (sw["morphology"] == "Elliptical").where(sw["morphology"].isin(["Elliptical", "Spiral"]))

    covs = ["lrij", "lgm", "lnel", "logM180", "lrbgg", "z", "ltnn"]
    covs_blend = [*covs, "fracflux_r", "log_nn_sflux"]

    print("\n-- 1A. Modèle saturé d'interaction (Codex) sur e_Tractor vs e_SDSS_deV (94–219 kpc) --")
    print("   Colonnes : Δ(Q=1) [IC 95 %] | Δ(Q=0) [IC 95 %] | Interaction Δ_Q − Δ_SF [IC 95 %]")
    for ycol, ylbl in [("e_tractor", "e_Tractor (DR9)"), ("e_dev", "e_SDSS_deV (rappel)"), ("sersic", "Sérsic Tractor")]:
        for qcol, qlbl in [("Q_ssfr", "sSFR < -11"), ("Q_d4000", "D_n4000 >= 1.6"),
                           ("Q_weakHa", "EW(Hα) >= -3 Å"), ("Q_gzE", "GZ1 E vs S")]:
            if ycol == "sersic" and qcol != "Q_ssfr":
                continue
            pt, lo, hi, ns = ols_interaction_boot(sw, ycol, qcol, covs)
            print(f"  {ylbl:19s} | {qlbl:14s} (Q:{ns[0]:2d},{ns[1]:3d}; SF:{ns[2]:2d},{ns[3]:3d}) : "
                  f"Q={pt[0]:+.3f} [{lo[0]:+.3f};{hi[0]:+.3f}] | SF={pt[1]:+.3f} [{lo[1]:+.3f};{hi[1]:+.3f}] | "
                  f"Int={pt[2]:+.3f} [{lo[2]:+.3f};{hi[2]:+.3f}]")
            prefix = "inter_{}_{}".format({"e_tractor": "etr", "e_dev": "edev", "sersic": "sersic"}[ycol],
                                         {"Q_ssfr": "ssfr", "Q_d4000": "dn4000", "Q_weakHa": "weakha", "Q_gzE": "gze"}[qcol])
            for part, index in (("q", 0), ("sf", 1), ("int", 2)):
                record(f"{prefix}_{part}", pt[index], lo[index], hi[index])
            for part, count in zip(("n_q_cg4", "n_q_control", "n_sf_cg4", "n_sf_control"), ns):
                VALUES.add_count(f"{prefix}_{part}", int(count))

    # 1B. Test direct de l'hypothèse (b) de Claude : ajout de fracflux_r & log_nn_sflux + coupure propre fracflux_r < 0.05
    print("\n-- 1B. Test direct de l'hypothèse (b) (lumière diffuse des voisins) sur satellites éteints (sSFR < -11) --")
    sw_q = sw[sw["sSFR"] < -11.0].copy()
    blend_keys = iter(("base", "blend", "isolated", "crowded", "edev_isolated", "bt_isolated", "bt_blend"))
    for lbl, sub, xc in [
        ("e_Tractor, 7 covariables base", sw_q, ["is_cg", *covs]),
        ("e_Tractor, + fracflux_r + log(L_nn/θ_nn²)", sw_q, ["is_cg", *covs_blend]),
        ("e_Tractor, galaxies ISOLÉES optiquement (fracflux_r < 0,05)", sw_q[sw_q["fracflux_r"] < 0.05], ["is_cg", *covs]),
        ("e_Tractor, galaxies ENCOMBRÉES (fracflux_r >= 0,05)", sw_q[sw_q["fracflux_r"] >= 0.05], ["is_cg", *covs]),
        ("e_SDSS_deV, galaxies ISOLÉES (fracflux_r < 0,05)", sw_q[sw_q["fracflux_r"] < 0.05], ["is_cg", *covs]),
        ("(B/T)_r Simard T1, galaxies ISOLÉES (fracflux_r < 0,05)", sw_q[sw_q["fracflux_r"] < 0.05], ["is_cg", *covs]),
        ("(B/T)_r Simard T1, + fracflux_r + log(L_nn/θ_nn²)", sw_q, ["is_cg", *covs_blend]),
    ]:
        ycol = "e_tractor" if "e_Tractor" in lbl else ("e_dev" if "e_SDSS" in lbl else "BT_r")
        est, lo, hi, n1, n0 = aw.ols_cluster_boot(sub, ycol, xc)
        m1, m0 = sub.loc[sub["is_cg"] == 1, ycol].median(), sub.loc[sub["is_cg"] == 0, ycol].median()
        print(f"  {lbl:58s} (n={n1:2d},{n0:3d}) med={m1:.3f}/{m0:.3f} | Δ={est:+.3f} [{lo:+.3f};{hi:+.3f}]")
        blend_key = f"blend_{next(blend_keys)}"
        record(blend_key, est, lo, hi, note=lbl)
        VALUES.add_count(f"{blend_key}_n_cg4", n1)
        VALUES.add_count(f"{blend_key}_n_control", n0)

    # Comparaison médiane des 16 splits sur e_Tractor
    sp_q = sp[sp["sSFR"] < -11.0]
    print(f"\n  Médiane e_Tractor (satellites éteints sSFR<-11) : CG4={sw_q.loc[sw_q.is_cg==1,'e_tractor'].median():.3f} | "
          f"Control4C={sw_q.loc[sw_q.is_cg==0,'e_tractor'].median():.3f} | 16 Splits={sp_q['e_tractor'].median():.3f} (n={sp_q['e_tractor'].notna().sum()})")
    VALUES.add("etr_median_quenched_cg4", sw_q.loc[sw_q.is_cg == 1, "e_tractor"].median(), 3)
    VALUES.add("etr_median_quenched_control", sw_q.loc[sw_q.is_cg == 0, "e_tractor"].median(), 3)
    VALUES.add("etr_median_quenched_splits", sp_q["e_tractor"].median(), 3)

    # 1C. Photométrie forcée unWISE (Tractor DR9) : canyon déblendé
    print("\n-- 1C. Photométrie forcée déblendée unWISE (Tractor DR9) dans 94–219 kpc --")
    for col, sc, desc in [
        ("unwise_passive", 100.0, "Fraction passive unWISE (W2-W3<1,5 ou S/N<2) [pts]"),
        ("unwise_canyon", 100.0, "Fraction canyon unWISE (1,5<=W2-W3<3,0) [pts]"),
        ("unwise_W2_W3", 1.0, "Couleur unWISE W2-W3 (détections S/N>=2) [mag]"),
    ]:
        est, lo, hi, n1, n0 = aw.ols_cluster_boot(sw, col, ["is_cg", *covs])
        m1, m0 = sw.loc[sw["is_cg"] == 1, col].mean() * sc, sw.loc[sw["is_cg"] == 0, col].mean() * sc
        print(f"  {desc:52s} (n={n1:3d},{n0:3d}) moy={m1:5.1f}/{m0:5.1f} | Δ={sc*est:+6.2f} [{sc*lo:+6.2f};{sc*hi:+6.2f}]")
        unwise_key = {"unwise_passive": "unwise_passive", "unwise_canyon": "unwise_canyon", "unwise_W2_W3": "unwise_colour"}[col]
        record(unwise_key, est, lo, hi, 2, scale=sc, note=desc)

    # 1D. Parent-first : vérifier Δe_Tractor et Δ(B/T)_r sur les 764 cœurs parents (CG4 exacts vs non-CG4)
    return g


def part2_positive_controls(gals, quarts):
    print("\n=== PARTIE 2 [CONFIRMATOIRE] : CONTRÔLES POSITIFS DES AUTRES NULS WP0 & AUDIT FASHI DR1 ===")
    lim = cp.lire_lim()
    uniq = gals.drop_duplicates("objid").copy()
    uniq["is_bgg"] = (uniq["rank_dist"] == 1).astype(float)
    nb = cp.voisins(uniq, lim)
    pc = uniq.merge(nb, on="objid", how="left")
    pc = pc[pc["zsrc_self"].isin(cp.SPEC_SRC) & pc["lgm"].notna()].copy()
    pc["cat"] = [cp.categorie(v) for v in pc.itertuples(index=False)]
    cats = [c for c in cp.CATS if (pc["cat"] == c).sum() >= 10]
    for c in cats:
        pc[c] = (pc["cat"] == c).astype(float)

    # Préparer les observables WP0 pour le contrôle positif sur paires serrées
    det_w3 = pc["W2_W3"].notna() & (pc["w3snr"] >= 2.0)
    pc["wise_canyon"] = np.where(pc["W2_W3"].notna(), (det_w3 & (pc["W2_W3"] >= 1.5) & (pc["W2_W3"] < 3.0)).astype(float) * 100.0, np.nan)
    pc["wise_sf"] = np.where(pc["W2_W3"].notna(), (det_w3 & (pc["W2_W3"] >= 3.0)).astype(float) * 100.0, np.nan)
    pc["W2_W3_det"] = np.where(det_w3, pc["W2_W3"], np.nan)
    pc["ha_em_pos"] = -pc["h_alpha_eqw"]  # positif = émission (convention MPA-JHU inversée)
    pc["log_ha_em"] = np.where(pc["ha_em_pos"] > 0.5, np.log10(pc["ha_em_pos"]), np.nan)
    pc["is_psb3"] = np.where(pc["lick_hd_a"].notna() & pc["h_alpha_eqw"].notna(),
                             ((pc["lick_hd_a"] > 3.0) & (pc["h_alpha_eqw"] > -3.0)).astype(float) * 100.0, np.nan)

    covs_p = [*cats, "lgm", "z", "is_bgg"]
    covs_p_env = [*cats, "lgm", "z", "is_bgg", "logM180", "lrbgg"]
    print("-- 2A. Réponse des traceurs WP0 aux paires physiques serrées (P30 < 30 kpc, P60 30–60 kpc, J60 projetées) --")
    print("   Ligne 1 : à (M*, z, BGG) fixés (modèle Claude) ; entre parenthèses : + (log M_180, log R_BGG)")
    print(f"  {'Traceur':30s} {'P30 (<30 kpc) [IC 95 %]':>26s} {'P30 (+env) [IC 95 %]':>24s} {'J60 proj. (+env)':>22s}")
    for ycol, desc in [
        ("W2_W3_det", "AllWISE W2-W3 (dét., mag)"),
        ("wise_canyon", "AllWISE canyon 1,5-3 (pts)"),
        ("wise_sf", "AllWISE actif >=3 (pts)"),
        ("sSFR", "log sSFR (dex)"),
        ("lick_hd_a", "Hδ_A (Å)"),
        ("d4000_n", "D_n4000"),
        ("is_psb3", "Post-starburst Hδ_A>3 (pts)"),
        ("e_dev", "Ellipticité SDSS 1-deVAB_r"),
    ]:
        c1, _, n1 = cp.ols_boot_multi(pc, ycol, covs_p, nboot=NBOOT)
        c2, _, n2 = cp.ols_boot_multi(pc, ycol, covs_p_env, nboot=NBOOT)
        def fmt(d_, k):
            v = d_[k]
            return f"{v[0]:+6.2f} [{v[1]:+6.2f};{v[2]:+6.2f}]"
        print(f"  {desc:30s} {fmt(c1,'P30'):>26s} {fmt(c2,'P30'):>24s} {fmt(c2,'J60'):>22s}  (n={n2})")
        tracer = {"W2_W3_det": "w2w3", "wise_canyon": "canyon", "wise_sf": "wisesf", "sSFR": "ssfr",
                  "lick_hd_a": "hda", "d4000_n": "dn4000", "is_psb3": "psb", "e_dev": "edev"}[ycol]
        record(f"pos_{tracer}_p30", *c1["P30"], 2, note=desc)
        record(f"pos_{tracer}_p30env", *c2["P30"], 2)
        record(f"pos_{tracer}_j60env", *c2["J60"], 2)

    # 2B. Contrôle positif H I ANCRÉ PAR GALAXIE (90" autour de chaque membre, |Δv|<=300 km/s, dédupliqué par ID H I)
    print("\n-- 2B. H I propre ANCRÉ PAR GALAXIE (<=90\" d'un des 4 membres, |Δv|<=300 km/s, sans troncature à 240\") --")
    gkey = pd.read_csv(FETCH / "gal_coord_key.tsv", sep="\t", dtype=str)

    def build_clean_hi(tsv_name, id_col, v_col, m_col, prefix, rmax_as=90.0, dv_max=300.0):
        hi = pd.read_csv(FETCH / tsv_name, sep="\t")
        hi["_r"] = pd.to_numeric(hi["_r"], errors="coerce")
        hi[v_col] = pd.to_numeric(hi[v_col], errors="coerce")
        hi[m_col] = pd.to_numeric(hi[m_col], errors="coerce")
        hi = hi.merge(gkey, left_on="_1", right_on="coord_key", how="inner")
        hi = hi.merge(gals[["objid", "quartet_uid", "z", "rank_dist"]].rename(columns={"z": "z_gal"}), on="objid", how="inner")
        hi["dv"] = np.abs(hi[v_col] - C_KMS * hi["z_gal"])
        hi = hi[(hi["_r"] <= rmax_as) & (hi["dv"] <= dv_max) & hi[m_col].notna()].copy()
        # Dédupliquer par (quartet_uid, id_col) pour ne jamais compter deux fois une source H I couvrant 2 membres
        hi_q = hi.drop_duplicates(["quartet_uid", id_col])
        agg = hi_q.groupby("quartet_uid").agg(
            n_det=(id_col, "size"),
            logMHI=(m_col, lambda s: float(np.log10(np.sum(10.0 ** s)))),
        ).rename(columns={"n_det": f"n_{prefix}_g", "logMHI": f"logMHI_{prefix}_g"})
        # Aussi détection au niveau satellite individuel (<= 60" d'un satellite)
        hi_sat = hi[(hi["rank_dist"] > 1) & (hi["_r"] <= 60.0)].drop_duplicates("objid")
        return agg, set(hi_sat["objid"])

    alf_q, alf_sat_set = build_clean_hi("alfalfa_gal90.tsv", "AGC", "Vhel", "logMHI", "alf")
    fsh_q, fsh_sat_set = build_clean_hi("fashi_gal90.tsv", "FASHI", "cz", "logMass", "fsh")
    fd = pd.read_csv(FETCH / "fashi_sky_density.csv")

    q_hi = quarts.merge(alf_q, on="quartet_uid", how="left").merge(fsh_q, on="quartet_uid", how="left").merge(fd, on="quartet_uid", how="left")
    for pfx in ("alf", "fsh"):
        q_hi[f"n_{pfx}_g"] = q_hi[f"n_{pfx}_g"].fillna(0)
        q_hi[f"det_{pfx}_g"] = (q_hi[f"n_{pfx}_g"] > 0).astype(float)
    q_hi["det_any_g"] = ((q_hi["n_alf_g"] > 0) | (q_hi["n_fsh_g"] > 0)).astype(float)
    q_hi["logMHI_best_g"] = q_hi["logMHI_fsh_g"].fillna(q_hi["logMHI_alf_g"])
    q_hi["log_fHI_g"] = q_hi["logMHI_best_g"] - q_hi["logMstar_q"]

    # Contrôle positif H I dans tous les cœurs (pentes en log M_180 et log R_ij sans artefact de troncature)
    q_all = q_hi[q_hi["sample"].isin(["CG4", "Control4C"])].copy()
    for name, mask, det_col in [
        ("ALFALFA α.100 ancré/galaxie (empreinte, tous R_ij)", q_all["in_alfalfa"], "det_alf_g"),
        ("FASHI DR1 ancré/galaxie (δ >= 30°, tous R_ij)", q_all["Dec_c"] >= 30.0, "det_fsh_g"),
    ]:
        sub = q_all[mask].dropna(subset=[det_col, "lrij", "logM180", "logMstar_q", "zq"]).copy()
        sub["det_pts"] = 100.0 * sub[det_col]
        coefs, _, n = cp.ols_boot_multi(sub, "det_pts", ["logM180", "lrij", "logMstar_q", "zq"], nboot=NBOOT)
        print(f"  {name} (n={n}, taux={sub[det_col].mean()*100:.1f}%) :")
        survey = "alfalfa" if det_col == "det_alf_g" else "fashi"
        VALUES.add_count(f"hianchored_{survey}_quartets", n)
        VALUES.add_percent(f"hianchored_{survey}_rate", sub[det_col].mean(), 1)
        for k, lbl in [("logM180", "pente / +1 dex M_180"), ("lrij", "pente / +1 dex R_ij"), ("zq", "pente / +0,01 z")]:
            sc = 0.01 if k == "zq" else 1.0
            v = coefs[k]
            print(f"    {lbl:24s} : {sc*v[0]:+6.1f} [{sc*v[1]:+6.1f} ; {sc*v[2]:+6.1f}] pts")
            record(f"hianchored_{survey}_{ {'logM180': 'mass', 'lrij': 'slope', 'zq': 'z'}[k] }",
                   *v, 1, scale=sc, note=f"detection points, {lbl}")
        sub["mbin"] = pd.qcut(sub["logM180"], 3, labels=["basse M", "moy. M", "haute M"])
        print("    Taux brut par tercile de log M_180 :",
              sub.groupby("mbin", observed=True)[det_col].apply(lambda s: f"{s.mean()*100:.1f}% (n={len(s)})").to_dict())

    # Contraste corrigé CG4 − Control4C (94–219 kpc) sans troncature 240"
    print("\n-- 2C. Contraste H I CORRIGÉ (ancré par galaxie <=90\", |Δv|<=300 km/s, 94–219 kpc) --")
    qw = q_hi[q_hi["rij"].between(94, 219) & q_hi["sample"].isin(["CG4", "Control4C"])].copy()
    for lbl, mask, det_col, m_col in [
        ("ALFALFA α.100 (empreinte)", qw["in_alfalfa"], "det_alf_g", "logMHI_alf_g"),
        ("FASHI DR1 (δ>=30° & N_ring>=5)", (qw["Dec_c"] >= 30.0) & (qw["fashi_n_ring_2deg"] >= 5), "det_fsh_g", "logMHI_fsh_g"),
        ("Union ALFALFA + FASHI (zone δ)", qw["in_fashi_dec"], "det_any_g", "logMHI_best_g"),
    ]:
        s = qw[mask].copy()
        s["lfhi"] = s[m_col] - s["logMstar_q"]
        cg_s, c4_s = s[s["is_cg"] == 1], s[s["is_cg"] == 0]
        ed, ld, hd, n1, n0 = aw.ols_cluster_boot(s, det_col, ["is_cg", "lrij", "logMstar_q", "lnel", "zq"])
        em, lm, hm, m1, m0 = aw.ols_cluster_boot(s, "lfhi", ["is_cg", "lrij", "logMstar_q", "lnel", "zq"])
        print(f"  {lbl:32s} : CG4={int(cg_s[det_col].sum()):2d}/{len(cg_s):2d} ({cg_s[det_col].mean()*100:4.1f}%) vs "
              f"4C={int(c4_s[det_col].sum()):2d}/{len(c4_s):3d} ({c4_s[det_col].mean()*100:4.1f}%) | "
              f"Δdet={100*ed:+5.1f} [{100*ld:+5.1f};{100*hd:+5.1f}] pts | "
              f"Δlog(M_HI/M*)={em:+.3f} [{lm:+.3f};{hm:+.3f}] (n={m1},{m0})")
        survey = {"det_alf_g": "alfalfa", "det_fsh_g": "fashi", "det_any_g": "union"}[det_col]
        for sample_key, frame in (("cg4", cg_s), ("control", c4_s)):
            VALUES.add_count(f"hicorrected_{survey}_detected_{sample_key}", int(frame[det_col].sum()))
            VALUES.add_count(f"hicorrected_{survey}_quartets_{sample_key}", len(frame))
        record(f"hicorrected_{survey}_contrast", ed, ld, hd, 1, scale=100, note="detection points")
        record(f"hicorrected_{survey}_gas_fraction", em, lm, hm, 3, note="dex")

    # Vérification au niveau SATELLITE individuel (<= 60", |Δv|<=300) dans 94-219 kpc
    sat_w = gals[(gals["rank_dist"] > 1) & gals["rij"].between(94, 219) & gals["sample"].isin(["CG4", "Control4C"])].copy()
    sat_w["det_alf_sat"] = sat_w["objid"].isin(alf_sat_set).astype(float)
    sat_w["det_fsh_sat"] = sat_w["objid"].isin(fsh_sat_set).astype(float)
    for lbl, mask, dcol in [
        ("Satellite individuel <=60\" ALFALFA", sat_w["in_alfalfa"], "det_alf_sat"),
        ("Satellite individuel <=60\" FASHI (δ>=30°)", sat_w["Dec"] >= 30.0, "det_fsh_sat"),
    ]:
        s = sat_w[mask]
        e, lo, hi, n1, n0 = aw.ols_cluster_boot(s, dcol, ["is_cg", "lrij", "lgm", "lnel", "logM180", "z"])
        print(f"  {lbl:42s} : CG4={s.loc[s.is_cg==1,dcol].mean()*100:4.1f}% vs 4C={s.loc[s.is_cg==0,dcol].mean()*100:4.1f}% | "
              f"Δ={100*e:+5.1f} [{100*lo:+5.1f};{100*hi:+5.1f}] pts (n={n1},{n0})")
        record(f"hisatellite_{'alfalfa' if dcol == 'det_alf_sat' else 'fashi'}", e, lo, hi, 1, scale=100,
               note="detection points, single satellites within 60 arcsec")


def part3_external_halo_codex22(gals, quarts):
    print("\n=== PARTIE 3 [CONFIRMATOIRE — CODEX §2 & CLAUDE §4] : NATURE DU HALO EXTERNE DES 22 CŒURS ===")
    # Reconstruire les 764 cœurs parents exactement comme codex_tests/tour2.py (sans dépendre de ../CG_Gals)
    pc = pd.read_csv(DATA / "PC_Gals.csv", dtype={"objid": str})
    eligible = pc.loc[pc["M_r"] <= pc["M_BGG"] + 3.0].sort_values(["Group", "rank_dist"])
    cores = eligible.groupby("Group").head(4).copy()

    # Étiquettes GZ1 depuis processed_sample.pkl (SDSS_withAGN) + wp0_galaxies_master
    pkl = pd.read_pickle(DATA / "processed_sample.pkl")
    sdss = pkl["SDSS_withAGN"].copy()
    sdss["objid"] = sdss["objid"].astype(str)
    # Utiliser morphology de wp0_galaxies_master quand disponible, sinon p_E>=0.8 / p_S>=0.8 dans SDSS_withAGN
    m_map = gals.drop_duplicates("objid").set_index("objid")["morphology"].to_dict()
    sdss_lab = pd.Series(np.select([sdss["p_E"] >= 0.8, sdss["p_S"] >= 0.8], ["Elliptical", "Spiral"], default="Other"),
                         index=sdss["objid"]).to_dict()

    sat = cores[cores["rank_dist"] > 1].copy()
    sat["morph"] = sat["objid"].map(m_map).fillna(sat["objid"].map(sdss_lab))
    sat["is_E"] = sat["morph"].map({"Elliptical": 1.0, "Spiral": 0.0})

    # Géométrie des 764 cœurs parents (exclut Lim 3688)
    q_parent = vg.build_quartet_geometry(cores).drop(index=3688, errors="ignore")
    q_parent["n_elig"] = eligible.groupby("Group").size()
    q_parent["logM180"] = pc.groupby("Group")["logM_180"].first()
    q_parent["fE_sat"] = sat.groupby("Group")["is_E"].mean()
    q_parent["ids"] = cores.groupby("Group")["objid"].agg(frozenset)

    # Charger SDSS(L) galaxy.dat (z <= 0.06) et SDSS(L) group.dat
    lim_g = pd.read_csv(DATA / "SDSS(L) galaxy.dat", sep=r"\s+", header=None, comment="#",
                        usecols=[1, 2, 3, 4, 7, 10, 12], dtype={1: str})
    lim_g = lim_g.loc[lim_g[7] <= 0.06].reset_index(drop=True)
    obj_to_logL = dict(zip(lim_g[1], lim_g[12]))

    # Lire SDSS(L) group.dat (10 colonnes, la 10e optionnelle = nom amas)
    grp_rows = []
    with open(DATA / "SDSS(L) group.dat") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            if not p[0].isdigit():
                continue
            grp_rows.append((int(p[0]), float(p[2]), float(p[3]), float(p[4]), float(p[5]), int(p[6]), p[9] if len(p) > 9 else ""))
    lim_grp = pd.DataFrame(grp_rows, columns=["grp", "gra", "gdec", "gz", "glogMh", "gnmem", "gname"]).set_index("grp")
    # Convertir log(Mh [Msun/h]) -> log(Mh [Msun]) avec h = 0.678 (+0.169 dex) pour cohérence avec logM180
    lim_grp["glogM_msun"] = lim_grp["glogMh"] - np.log10(0.678)

    # Identifier voisins internes et externes dans 3*theta_G et caractériser le halo externe le plus massif / proche
    admissible = q_parent[(q_parent["rij"] <= 450.0) & (q_parent["n_elig"] >= 5)].copy()
    l_ra = lim_g[3].to_numpy(float)
    l_dec = lim_g[4].to_numpy(float)
    l_z = lim_g[7].to_numpy(float)
    l_logL = lim_g[12].to_numpy(float)
    l_grp = lim_g[2].to_numpy(int)
    l_obj = lim_g[1].to_numpy()

    ext_info = []
    for host, row in admissible.iterrows():
        q_objs = row["ids"]
        cut = max(obj_to_logL[o] for o in q_objs if o in obj_to_logL) - 1.2
        box = max(4.0 * row["theta_G_arcsec"] / 3600.0, 0.25)
        cosd = np.cos(np.deg2rad(row["Dec_c"]))
        cand = (np.abs(l_dec - row["Dec_c"]) <= box) & (np.abs(l_ra - row["RA_c"]) * cosd <= box) & (l_logL >= cut)
        idx = np.flatnonzero(cand)
        if len(idx):
            sep = vg.ang_sep_rad(row["RA_c"], row["Dec_c"], l_ra[idx], l_dec[idx]) * 206264.8
            dv = np.abs(C_KMS * (l_z[idx] - row["zq"]) / (1.0 + row["zq"]))
            keep = [i for i, s, v in zip(idx, sep, dv) if (s <= 3.0 * row["theta_G_arcsec"]) and (v <= 1000.0) and (l_obj[i] not in q_objs)]
        else:
            keep = []
        has_int = any(l_grp[i] == host for i in keep)
        ext_idx = [i for i in keep if l_grp[i] != host]
        has_ext = len(ext_idx) > 0
        if has_ext:
            # Halo externe le plus massif parmi les voisins disqualifiants externes
            ext_grps = list(set(int(l_grp[i]) for i in ext_idx))
            best_g = max(ext_grps, key=lambda g_: lim_grp.loc[g_, "glogM_msun"] if g_ in lim_grp.index else -1)
            gi = lim_grp.loc[best_g]
            dv_ext = abs(C_KMS * (gi["gz"] - row["zq"]) / (1.0 + row["zq"]))
            rp_ext_kpc = vg.ang_sep_rad(row["RA_c"], row["Dec_c"], gi["gra"], gi["gdec"]) * vg.da_kpc(row["zq"])
            # r200 approx du halo externe (kpc) : (3 M / (4 pi 200 rho_c))^(1/3)
            m_ext = 10.0 ** gi["glogM_msun"]
            r200_ext = (m_ext / 1e13) ** (1.0 / 3.0) * 440.0  # ~440 kpc à 10^13 Msun (z=0.03)
            ext_info.append((host, int(has_int), int(has_ext), len(ext_idx), best_g, gi["glogM_msun"],
                             int(gi["gnmem"]), dv_ext, rp_ext_kpc, rp_ext_kpc / r200_ext, gi["gname"]))
        else:
            ext_info.append((host, int(has_int), int(has_ext), 0, -1, np.nan, 0, np.nan, np.nan, np.nan, ""))

    edf = pd.DataFrame(ext_info, columns=["host", "internal", "external", "n_ext_nb", "ext_grp", "ext_logM",
                                          "ext_nmem", "ext_dv", "ext_rp_kpc", "ext_rp_r200", "ext_name"]).set_index("host")
    ad = admissible.join(edf)
    print("Tableau à 4 cases reconstruit dans le parent (R_ij <= 450 kpc, N_elig >= 5) :")
    for (internal, external), cell in ad.groupby(["internal", "external"]):
        VALUES.add_count(f"gcell_int{internal}_ext{external}_n", len(cell))
        VALUES.add_percent(f"gcell_int{internal}_ext{external}_fe", cell["fE_sat"].mean(), 1)
    print(ad.groupby(["internal", "external"]).agg(
        N=("fE_sat", "size"),
        N_cl=("fE_sat", "count"),
        fE_mean=("fE_sat", lambda s: round(s.mean() * 100, 1)),
        med_logM180=("logM180", "median"),
        med_ext_logM=("ext_logM", "median"),
        med_ext_nmem=("ext_nmem", "median"),
        med_ext_dv=("ext_dv", "median"),
        med_rp_r200=("ext_rp_r200", "median"),
    ).round(2))

    # Détail sur les 22 cœurs « voisin externe seul » (internal==0, external==1)
    c22 = ad[(ad["internal"] == 0) & (ad["external"] == 1)].copy()
    c_oo = ad[(ad["internal"] == 1) & (ad["external"] == 1)].copy()
    print(f"\nDétail des {len(c22)} cœurs « voisin externe seul » (Non/Oui) vs {len(c_oo)} « interne + externe » (Oui/Oui) :")
    VALUES.add_count("extonly_cores", len(c22))
    VALUES.add_count("intext_cores", len(c_oo))
    for lbl, sub in [("Non/Oui (externe seul)", c22), ("Oui/Oui (interne + externe)", c_oo)]:
        f_massive = (sub["ext_logM"] >= 13.5).mean() * 100
        f_cluster = (sub["ext_logM"] >= 14.0).mean() * 100
        f_close_v = (sub["ext_dv"] <= 500).mean() * 100
        f_single = (sub["ext_nmem"] == 1).mean() * 100
        f_in_3r200 = (sub["ext_rp_r200"] <= 3.0).mean() * 100
        rho_m = vg.spearman_np(sub["ext_logM"].to_numpy(), sub["fE_sat"].to_numpy())
        rho_r = vg.spearman_np(sub["ext_rp_r200"].to_numpy(), sub["fE_sat"].to_numpy())
        print(f"  {lbl:28s} : ext_nmem==1 (isolé): {f_single:4.1f}% | logM_ext>=13,5: {f_massive:4.1f}% | "
              f"logM_ext>=14,0 (amas): {f_cluster:4.1f}% | |Δv|<=500: {f_close_v:4.1f}% | R/r200<=3: {f_in_3r200:4.1f}%")
        print(f"    Corrélation interne (prédiction Claude §4) : Spearman(fE, logM_ext) = {rho_m:+.3f} ; "
              f"Spearman(fE, R_ext/r200_ext) = {rho_r:+.3f}")
        group = "extonly" if sub is c22 else "intext"
        for name, share in (("single", f_single), ("massive", f_massive), ("cluster", f_cluster),
                            ("closev", f_close_v), ("within3", f_in_3r200)):
            VALUES.add_percent(f"{group}_{name}", share, 1, from_fraction=False)
        VALUES.add(f"{group}_rho_mass", rho_m, 3, signed=True)
        VALUES.add(f"{group}_rho_distance", rho_r, 3, signed=True)
    # Fraction E dans les 22 cœurs selon que le halo externe est un groupe/amas (N_ext >= 2) vs galaxie isolée (N_ext == 1)
    print("  Parmi les cœurs Non/Oui, fE selon la nature du halo externe :")
    condition_keys = iter(("isolatedhalo", "grouphalo", "massive", "lowmass", "closev", "farv"))
    for cond_lbl, m in [
        ("Halo externe = galaxie isolée (N_ext == 1)", c22["ext_nmem"] == 1),
        ("Halo externe = groupe/amas (N_ext >= 2)", c22["ext_nmem"] >= 2),
        ("Halo externe massif (log M_ext >= 13,5)", c22["ext_logM"] >= 13.5),
        ("Halo externe < 13,5", c22["ext_logM"] < 13.5),
        ("Voisin proche en vitesse (|Δv| <= 500 km/s)", c22["ext_dv"] <= 500),
        ("Voisin loin en vitesse (|Δv| > 500 km/s)", c22["ext_dv"] > 500),
    ]:
        s = c22[m]
        print(f"    {cond_lbl:46s} : n={len(s):2d} (classés={s['fE_sat'].notna().sum():2d}), fE moyenne = {s['fE_sat'].mean()*100:5.1f}%")
        condition = next(condition_keys)
        VALUES.add_count(f"extonly_{condition}_n", len(s))
        VALUES.add_percent(f"extonly_{condition}_fe", s["fE_sat"].mean(), 1)


def main():
    with contextlib.redirect_stdout(io.StringIO()):
        gals, quarts = aw.load_all_merged()
    part1_tractor_test(gals)
    part2_positive_controls(gals, quarts)
    part3_external_halo_codex22(gals, quarts)
    VALUES.write()


if __name__ == "__main__":
    main()
