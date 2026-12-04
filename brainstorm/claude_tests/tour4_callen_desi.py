#!/usr/bin/env python
"""Tour 4 (4 décembre 2026) — Claude : le catalogue DESI DR1 de Callen, Díaz-Giménez & Zandivarez
(arXiv:2612.04297) dans le plan des papiers III et IV.

Spécification déclarée avant calcul (le registre `registre_analyses.md` n'est pas encore ouvert) :
  A. Arithmétique : z_max, volumes, effectifs attendus de quartets DR1 par deux voies indépendantes,
     ouvertures physiques des fibres.
  B. Puissance des tests du papier IV dans DR1 ; comparaison de deux plans de réplication
     (hôtes disjoints de DR1, proposé par Codex, contre plan séquentiel à deux regards) ;
     estimation conditionnelle à la sélection de l'anomalie d'ellipticité SDSS.
  C. Faisabilité de la mesure e_Tractor à z = 0,078–0,097 sur les SATELLITES POOLÉS
     (CG4 + Control4C + splits ensemble). Aucun contraste CG4 − témoins n'est calculé ici.

Les hypothèses non vérifiées sont marquées « cupcake ».
Exécution depuis la racine de CG_3 : python -m cg3 --only claude_tour4_callen_desi
Les valeurs citées dans l'article sont écrites dans paper/values/claude_tour4_callen_desi.tex.
"""
import numpy as np
import pandas as pd
from astropy.cosmology import FlatLambdaCDM
from scipy import optimize, stats

from cg3 import paths
from cg3.latex_values import ValueStore

VALUES = ValueStore("claude_tour4_callen_desi", source=__file__)
ARCSEC = 206264.806

cos_p = FlatLambdaCDM(H0=67.8, Om0=0.308)   # papiers I–II (cosmologie de Tempel et al. 2017)
cos_c = FlatLambdaCDM(H0=67.3, Om0=0.315)   # Callen et al. 2026


def line(t=""):
    print(t)


# --------------------------------------------------------------------------------------------
# A. Arithmétique
# --------------------------------------------------------------------------------------------
line("=" * 100)
line("A. ARITHMÉTIQUE : z_max, volumes, effectifs attendus")
line("=" * 100)

Z_SDSS, R_BGG_SDSS, M_CUT = 0.0452, 14.77, -21.81
dm = cos_p.distmod(Z_SDSS).value
line(f"Contrôle papier I : 14,77 − DM(0,0452) = {R_BGG_SDSS - dm:.2f} (coupe publiée −21,81 : frontière sans correction K)")
line(f"Coupe BGG en unités M − 5 log h : −21,81 − 5 log(0,678) = {M_CUT - 5*np.log10(0.678):.2f} "
     f"(Codex : −20,95 avec h = 0,673 ; écart sans conséquence, mais les corrections e de Tempel ne sont pas dans Callen)")


def zmax(r_bgg_lim, kz=0.0):
    """z tel que M_CUT soit atteint à r_bgg_lim, avec une correction K ~ kz * z (cupcake)."""
    f = lambda z: (M_CUT + cos_p.distmod(z).value + kz * z) - r_bgg_lim
    return optimize.brentq(f, 0.01, 0.3)


zb, zb_k = zmax(16.5), zmax(16.5, kz=1.0)
zg, zg_k = zmax(16.0), zmax(16.0, kz=1.0)
line(f"z_max BGS (r_BGG ≤ 16,5)      : {zb:.4f} sans K ; {zb_k:.4f} avec K ≈ z mag (cupcake)")
line(f"z_max GZ DESI (r_4 < 19)      : {zg:.4f} sans K ; {zg_k:.4f} avec K ≈ z mag")
VALUES.add("zmax_bgs", zb, 4, note="r_BGG <= 16.5, no K correction")
VALUES.add("zmax_bgs_kcorr", zb_k, 4, note="K ~ z mag (cupcake)")
VALUES.add("zmax_gz", zg, 4, note="r_4 < 19, no K correction")
VALUES.add("zmax_gz_kcorr", zg_k, 4)
dc = lambda z: cos_p.comoving_distance(z).value
fr_gz = (dc(zg)**3 - dc(Z_SDSS)**3) / (dc(zb)**3 - dc(Z_SDSS)**3)
line(f"Part du volume 0,0452–{zb:.3f} accessible à GZ DESI pour des quartets complets : {fr_gz:.0%}")
VALUES.add_percent("gz_volume_fraction", fr_gz)


def vol(z1, z2, area):
    return area / 41252.96 * 4/3*np.pi * (dc(z2)**3 - dc(z1)**3)


A_DESI = 3285.0
V_DESI = vol(Z_SDSS, zb, A_DESI)
line(f"\nV_DESI(0,0452–{zb:.4f}, {A_DESI:.0f} deg²) = {V_DESI/1e6:.2f} × 10⁶ Mpc³")
VALUES.add("desi_volume_mpc3e6", V_DESI / 1e6, 2, note="1e6 Mpc^3")
VALUES.add("desi_area_deg2", A_DESI, 0)

# Voie 1 : densité des quartets Z22 (même algorithme que Callen, SDSS, V_lim = 1000, mu_obs)
# Papier I § 2.3.2 : 88 quartets Z22 avec 0,005 ≤ z ≤ 0,0452, M_BGG ≤ −21,81, M4 − M1 ≤ 3.
N_Z22 = 88
line("\nVoie 1 — densité des 88 quartets Z22 (papier I, § 2.3.2), transposée au volume DR1")
rows = []
for A_sdss in (7500.0, 8000.0):                      # aire MGS (cupcake)
    V_sdss = vol(0.005, Z_SDSS, A_sdss)
    n = N_Z22 / V_sdss
    for lbl, f_v, f_fc in (("optimiste", 0.90, 0.65), ("central", 0.85, 0.50), ("pessimiste", 0.80, 0.30)):
        # f_v : quartets dont les 4 vitesses restent à 500 km/s de la médiane (cupcake)
        # f_fc : complétude relative DESI/SDSS des quartets face aux collisions de fibres.
        #   Callen, tab. A.1 et fig. A.2 : rapport de comptes Δm3 = 0,66, 43 % complets (fiduciel) ;
        #   ~25 % de complétude pour p = 0,4 ; quartets plus fragiles que des triplets (cupcake) ;
        #   SDSS déjà incomplet à 55″ (cupcake ~0,85).
        N_tot = n * V_DESI * f_v * f_fc * 0.92        # 0,92 : retrait des bords (Callen § 3)
        N_win = N_tot * (62/78) * (47/62)            # non scindés, puis fenêtre 94–219 kpc (papier II)
        rows.append((A_sdss, lbl, N_tot, N_win, N_win * 0.42))
for A_sdss, lbl, N_tot, N_win, N_h in rows:
    line(f"  A_SDSS = {A_sdss:.0f} deg², {lbl:10s} : quartets ≈ {N_tot:5.0f} ; non scindés dans 94–219 kpc ≈ {N_win:4.0f} "
         f"; avec COV_FLAG = H seulement ≈ {N_h:3.0f}")
# Valeurs de l'article : moyenne des deux aires SDSS supposées, par scénario
for label, english in (("optimiste", "optimistic"), ("central", "central"), ("pessimiste", "pessimistic")):
    picked = [row for row in rows if row[1] == label]
    VALUES.add(f"route1_quartets_{english}", np.mean([row[2] for row in picked]), 0)
    VALUES.add(f"route1_window_{english}", np.mean([row[3] for row in picked]), 0)
    VALUES.add(f"route1_window_covh_{english}", np.mean([row[4] for row in picked]), 0)

# Voie 2 : densité publiée par Callen (Δm3, mu_rf, M1 − 5 log h ≤ −20, z ≤ 0,063) : log η = −3,54 h³ Mpc⁻³
line("\nVoie 2 — densité volumique publiée par Callen (tab. C.3, log η = −3,54 h³ Mpc⁻³, tous N ≥ 3)")
h = 0.673
eta = 10**-3.54 * h**3                                # Mpc⁻³
V_c = A_DESI/41252.96 * 4/3*np.pi * (cos_c.comoving_distance(zb).value**3 - cos_c.comoving_distance(Z_SDSS).value**3)
for scenario, (f_L, f_4, f_obs) in zip(("optimistic", "central", "pessimistic"),
                                       ((0.6, 0.30, 0.85), (0.45, 0.22, 0.78), (0.35, 0.15, 0.72))):
    # f_L : part des BGG plus lumineuses que −20,97 parmi celles plus lumineuses que −20 (cupcake)
    # f_4 : part des quartets exacts parmi N ≥ 3 (Callen : « dominé par les triplets ») (cupcake)
    # f_obs : passage de mu_rf à mu_obs (Callen, tab. A.1 : 0,72 pour Δm3 à z médian 0,083)
    N_tot = eta * V_c * f_L * f_4 * f_obs
    line(f"  f_L = {f_L:.2f}, f_4 = {f_4:.2f}, f_obs = {f_obs:.2f} : quartets ≈ {N_tot:4.0f} ; "
         f"non scindés dans 94–219 kpc ≈ {N_tot*(62/78)*(47/62):3.0f}")
    VALUES.add(f"route2_quartets_{scenario}", N_tot, 0)
    VALUES.add(f"route2_window_{scenario}", N_tot * (62/78) * (47/62), 0)

# Ouvertures physiques des fibres (raccord des indicateurs spectroscopiques)
line("\nDiamètre physique couvert par la fibre (kpc)")
for key, lbl, z, d in (("fiber_kpc_sdss_z035", "SDSS 3″ à z = 0,035 (médiane papier II)", 0.035, 3.0),
                       ("fiber_kpc_sdss_z045", "SDSS 3″ à z = 0,045", 0.045, 3.0),
                       ("fiber_kpc_desi_z045", "DESI 1,5″ à z = 0,0452", Z_SDSS, 1.5),
                       ("fiber_kpc_desi_z080", "DESI 1,5″ à z = 0,08", 0.08, 1.5),
                       ("fiber_kpc_desi_zmax", "DESI 1,5″ à z = 0,097", zb, 1.5)):
    diameter_kpc = d * cos_p.angular_diameter_distance(z).value * 1e3 / ARCSEC
    line(f"  {lbl:40s} : {diameter_kpc:.2f}")
    VALUES.add(key, diameter_kpc, 2)

# --------------------------------------------------------------------------------------------
# B. Puissance et plans de réplication
# --------------------------------------------------------------------------------------------
line("\n" + "=" * 100)
line("B. PUISSANCE DES TESTS DANS DR1 ET PLAN DE RÉPLICATION")
line("=" * 100)

Z_A = stats.norm.ppf(0.975)          # unilatéral 2,5 % (le signe est fixé d'avance)


def sig(lo, hi):
    return (hi - lo) / (2 * Z_A)


# Interaction Δe_Q − Δe_SF, e_Tractor, 47 CG4 de la fenêtre (Gemini, tour 2, tableau 1)
s_ssfr = sig(-0.223, -0.002)          # classe sSFR < −11 (MPA-JHU), point −0,111
s_d4k = sig(-0.154, 0.031)            # classe Dn4000 ≥ 1,6, point −0,062
line(f"σ SDSS de l'interaction e_Tractor : {s_ssfr:.4f} (sSFR), {s_d4k:.4f} (Dn4000), pour 47 CG4")
VALUES.add("sigma_int_ssfr", s_ssfr, 3)
VALUES.add("sigma_int_dn4000", s_d4k, 3)

# Estimation conditionnelle à la sélection (la variante sSFR a été retenue parce qu'elle franchissait 2σ)
z_obs = 0.111 / s_ssfr


def cond_loglik(mu, z, c=Z_A):
    sel = stats.norm.sf(c - mu) + stats.norm.cdf(-c - mu)
    return stats.norm.logpdf(z - mu) - np.log(sel)


res = optimize.minimize_scalar(lambda m: -cond_loglik(m, z_obs), bounds=(-3, 6), method="bounded")


def cond_cdf(z, mu, c=Z_A):
    # loi de Z sachant |Z| > c, évaluée en z > c
    sel = stats.norm.sf(c - mu) + stats.norm.cdf(-c - mu)
    return (stats.norm.cdf(-c - mu) + stats.norm.cdf(z - mu) - stats.norm.cdf(c - mu)) / sel


lo = optimize.brentq(lambda m: cond_cdf(z_obs, m) - 0.975, -6, 6)
hi = optimize.brentq(lambda m: cond_cdf(z_obs, m) - 0.025, -6, 8)
med = optimize.brentq(lambda m: cond_cdf(z_obs, m) - 0.5, -6, 8)
line(f"Anomalie SDSS (variante sSFR) : z = {z_obs:.2f}. Sachant |z| > 1,96 (sélection la plus douce possible) :")
line(f"  EMV conditionnel = {res.x*s_ssfr:+.3f} ; estimation médiane-sans-biais = {med*s_ssfr:+.3f} ; "
     f"IC 95 % conditionnel = [{lo*s_ssfr:+.3f} ; {hi*s_ssfr:+.3f}] (en unités de |Δe|, signe « plus rond » positif)")
VALUES.add("anomaly_z", z_obs, 2)
VALUES.add("anomaly_cond_mle", res.x * s_ssfr, 3, signed=True)
VALUES.add_estimate("anomaly_cond_median", med * s_ssfr, lo * s_ssfr, hi * s_ssfr, 3,
                    note="median-unbiased estimate given |z| > 1.96, |Delta e| units")

line("\nPuissance d'un test isolé sur DR1 (unilatéral 2,5 %) pour l'interaction e_Tractor × activité")
line("  σ_DR1 = σ_SDSS(Dn4000) × sqrt(47 / (N × f_res)) × k_mes ; f_res = 0,85 et k_mes = 1,15 (cupcake, voir C)")
line(f"  {'N CG4 fenêtre':>14s} | {'δ = 0,11':>9s} | {'δ = 0,06':>9s} | {'δ = 0,05':>9s} | {'δ = 0,04':>9s}")
for N in (50, 90, 130):
    s = s_d4k * np.sqrt(47 / (N * 0.85)) * 1.15
    p = [stats.norm.cdf(d / s - Z_A) for d in (0.11, 0.06, 0.05, 0.04)]
    line(f"  {N:14d} | " + " | ".join(f"{x:9.0%}" for x in p))
    for delta, power in zip((0.11, 0.06, 0.05, 0.04), p):
        VALUES.add_percent(f"power_dr1_n{N}_d{round(delta * 100):02d}", power)
for d in (0.06, 0.05, 0.04):
    N80 = 47 * (s_d4k * 1.15 * (Z_A + stats.norm.ppf(0.8)) / d)**2 / 0.85
    line(f"  N CG4 dans la fenêtre pour 80 % de puissance à δ = {d:.2f} : ≈ {N80:.0f}")
    VALUES.add(f"n80_d{round(d * 100):02d}", N80, 0)

# Autres tests primaires
s_E = sig(-5.4, 13.3)                 # contraste E apparié à 150 kpc, 47 CG4
line(f"\nTest (i) contraste E/S0 : σ_SDSS = {s_E:.2f} pt pour 47 CG4 ; N pour 80 % à +5 pts ≈ "
     f"{47*(s_E*(Z_A+0.8416)/5)**2:.0f} ; à +4 pts ≈ {47*(s_E*(Z_A+0.8416)/4)**2:.0f}")
VALUES.add("test_e_sigma", s_E, 2, note="points, 47 CG4")
VALUES.add("test_e_n80_5pts", 47 * (s_E * (Z_A + 0.8416) / 5)**2, 0)
VALUES.add("test_e_n80_4pts", 47 * (s_E * (Z_A + 0.8416) / 4)**2, 0)
s_ext = sig(-2.2, 28.7)               # case « voisin externe seul », 22 cœurs
line(f"Test (ii) case « voisin externe seul » : σ_SDSS = {s_ext:.1f} pts pour 22 cœurs ; "
     f"cœurs nécessaires pour 80 % à +8 pts ≈ {22*(s_ext*(Z_A+0.8416)/8)**2:.0f}")
VALUES.add("test_ext_sigma", s_ext, 1, note="points, 22 cores")
VALUES.add("test_ext_n80_8pts", 22 * (s_ext * (Z_A + 0.8416) / 8)**2, 0)


def gsd_two_looks(t1, alpha=0.025):
    """Frontières de Lan-DeMets type O'Brien-Fleming, unilatéral, deux regards (t1, 1)."""
    spend = lambda t: 2 * (1 - stats.norm.cdf(stats.norm.ppf(1 - alpha/2) / np.sqrt(t)))
    a1 = spend(t1)
    c1 = stats.norm.isf(a1)
    rho = np.sqrt(t1)
    mvn = stats.multivariate_normal(mean=[0, 0], cov=[[1, rho], [rho, 1]])
    c2 = optimize.brentq(lambda c: (1 - mvn.cdf([c1, c])) - alpha, 1.5, 4.0)
    return c1, c2, a1


def gsd_power(theta, t1, c1, c2):
    rho = np.sqrt(t1)
    mvn = stats.multivariate_normal(mean=[theta*np.sqrt(t1), theta], cov=[[1, rho], [rho, 1]])
    return 1 - mvn.cdf([c1, c2])


line("\nPlan de réplication sur DR2 : (A) hôtes disjoints de DR1 seulement ; (B) séquentiel, regard intermédiaire DR1 + final DR2")
line("  R = N_DR2 / N_DR1 (cupcake : 2 à 3). Effet δ = 0,05 ; σ comme ci-dessus.")
for R in (2.0, 3.0):
    t1 = 1 / R
    c1, c2, a1 = gsd_two_looks(t1)
    line(f"  R = {R:.0f} : frontières B = {c1:.2f} (DR1, α dépensé {a1:.4f}) puis {c2:.3f} (DR2)")
    VALUES.add(f"gsd_r{R:.0f}_bound_first", c1, 2)
    VALUES.add(f"gsd_r{R:.0f}_bound_final", c2, 3)
    VALUES.add(f"gsd_r{R:.0f}_alpha_first", a1, 4)
    for N1 in (50, 90, 130):
        s_full = s_d4k * np.sqrt(47 / (R*N1*0.85)) * 1.15
        s_A = s_d4k * np.sqrt(47 / ((R-1)*N1*0.85)) * 1.15
        pA = stats.norm.cdf(0.05 / s_A - Z_A)
        pB = gsd_power(0.05 / s_full, t1, c1, c2)
        line(f"    N_DR1 = {N1:3d}, N_DR2 = {R*N1:4.0f} : puissance A = {pA:4.0%} ; puissance B = {pB:4.0%} "
             f"; δ détectable à 80 % : A = {s_A*(Z_A+0.8416):.3f}, B ≈ {s_full*(c2+0.8416):.3f}")
        prefix = f"rep_r{R:.0f}_n{N1}"
        VALUES.add_percent(f"{prefix}_power_disjoint", pA)
        VALUES.add_percent(f"{prefix}_power_sequential", pB)
        VALUES.add(f"{prefix}_mde_disjoint", s_A * (Z_A + 0.8416), 3)
        VALUES.add(f"{prefix}_mde_sequential", s_full * (c2 + 0.8416), 3)

# --------------------------------------------------------------------------------------------
# C. Faisabilité e_Tractor à z ~ 0,09 (satellites poolés, sans étiquette)
# --------------------------------------------------------------------------------------------
line("\n" + "=" * 100)
line("C. RÉSOLUTION : TAILLES ANGULAIRES DES SATELLITES TRANSPOSÉES À z = 0,078–0,097 (POOLÉ, SANS ÉTIQUETTE)")
line("=" * 100)
g = pd.read_csv(paths.WP0_GALAXIES_MASTER, dtype={"objid": str})
tr = pd.read_csv(paths.WP0_FETCHED / "ls_dr9_tractor.csv", dtype={"objid": str}).drop_duplicates("objid")
d = g.merge(tr[["objid", "type", "shape_r", "shape_e1", "shape_e2", "sersic"]], on="objid", how="inner")
d = d[d["rank_dist"] > 1].copy()                     # satellites uniquement
eps = np.hypot(d["shape_e1"], d["shape_e2"])
d["e_tr"] = np.where(d["type"].isin(["SER", "DEV", "EXP", "REX"]), 2*eps/(1+eps), np.nan)
d["R_kpc"] = d["shape_r"] * cos_p.angular_diameter_distance(d["z"].values).value * 1e3 / ARCSEC
d["Q"] = d["d4000_n"] >= 1.6
VALUES.add_count("tractor_satellites", len(d))
VALUES.add_count("tractor_satellites_quenched", int(d["Q"].sum()))
line(f"Satellites avec Tractor : {len(d)} (dont Dn4000 ≥ 1,6 : {int(d['Q'].sum())}) ; "
     f"types : {d['type'].value_counts().to_dict()}")
line(f"Rayon de demi-lumière médian : {d.loc[d.Q,'R_kpc'].median():.2f} kpc (éteints), {d.loc[~d.Q,'R_kpc'].median():.2f} kpc (actifs)")
for zz in (zg, 0.09, zb):
    da = cos_p.angular_diameter_distance(zz).value * 1e3
    th = d["R_kpc"] / da * ARCSEC
    msg = []
    for cls, m in (("éteints", d.Q), ("actifs", ~d.Q)):
        t = th[m & d.R_kpc.notna() & (d.shape_r > 0)]
        msg.append(f"{cls}: méd. {t.median():.2f}″, <0,75″ {np.mean(t<0.75):.0%}, <1,0″ {np.mean(t<1.0):.0%}, <1,3″ {np.mean(t<1.3):.0%}")
    line(f"  z = {zz:.3f} : " + " | ".join(msg))

line("\nEllipticité Tractor médiane des satellites éteints (poolés) selon la taille angulaire qu'ils auraient à z = 0,09")
da9 = cos_p.angular_diameter_distance(0.09).value * 1e3
d["th09"] = d["R_kpc"] / da9 * ARCSEC
q = d[d.Q & d.e_tr.notna()]
for bin_index, (lo_, hi_) in enumerate(((0, 1.0), (1.0, 1.5), (1.5, 2.5), (2.5, 99)), start=1):
    m = (q.th09 >= lo_) & (q.th09 < hi_)
    VALUES.add_count(f"theta_bin{bin_index}_n", int(m.sum()))
    VALUES.add(f"theta_bin{bin_index}_e_median", q.loc[m, "e_tr"].median(), 3)
    line(f"  θ(z=0,09) ∈ [{lo_:.1f} ; {hi_:.1f}[″ : n = {m.sum():3d}, e médian = {q.loc[m,'e_tr'].median():.3f}, "
         f"Sérsic médian = {q.loc[m,'sersic'].median():.2f}")
line("  (À z ≈ 0,035 ces galaxies sont toutes résolues : la tendance reflète la population, pas un biais de mesure.)")

VALUES.write()
