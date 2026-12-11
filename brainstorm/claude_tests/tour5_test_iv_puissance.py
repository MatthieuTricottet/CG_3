#!/usr/bin/env python
"""Tour 5 (11 décembre 2026) — Claude : chiffres de conception du test (iv) proposé pour le papier IV.

Calculs de plan uniquement, sans nouveau contraste CG4 − témoins :
  1. ouverture physique des fibres SDSS (3″) et DESI (1,5″) aux redshifts des satellites (satellites poolés) ;
  2. puissance séquentielle des tests (i) à (iv) selon la répartition initiale de α entre quatre tests
     (Holm graphique, dépense Hwang–Shih–DeCani γ = −2, unilatéral, avant tout recyclage).
L'erreur type SDSS et l'EMI du test (iv) viennent de R-2026-27 (référence en D_n4000 MPA–JHU, lue dans
paper/values/claude_centroid_dn4000.tex) : EMI = moitié du gradient commun vers la BGG, erreur type = écart-type
bootstrap du contraste. Les effectifs DESI restent des cupcakes. Les tests (i) à (iii) reprennent les
hypothèses de tour4_preenregistrement_plan.py.
Exécution depuis la racine de CG_3 : python -m cg3 --only claude_tour5_test_iv_puissance
"""
import re

import numpy as np
import pandas as pd
from astropy.cosmology import FlatLambdaCDM
from scipy import stats

from cg3 import paths
from cg3.latex_values import ValueStore

VALUES = ValueStore("claude_tour5_test_iv_puissance", source=__file__)
LOOKS = ("dr1", "dr2", "final")
cos_p = FlatLambdaCDM(H0=67.8, Om0=0.308)
Z_LO, ZMAX = 0.0452, 0.0969
ALPHA = 0.025
N_CG4 = np.array([80, 200, 440])        # CG4 de la fenêtre, DR1 / DR2 / final (cupcake, tour 4)
N_EXT = np.array([45, 112, 250])        # cœurs « externe seul » (cupcake, tour 4)

print("=" * 96)
print("1. Ouverture physique des fibres (diamètre, kpc)")
print("=" * 96)
g = pd.read_csv(paths.WP0_GALAXIES_MASTER)
sat = g[(g.rank_dist > 1) & g.rij.between(94, 219)]
z_sdss = sat.z.quantile([0.1, 0.5, 0.9]).to_numpy()
kpc = lambda z, arcsec: (cos_p.kpc_proper_per_arcmin(z).value / 60.0) * arcsec
for tag, z in zip(("p10", "med", "p90"), z_sdss):
    VALUES.add(f"t5iv_sdss_fibre_kpc_{tag}", kpc(z, 3.0), 1)
print("SDSS 3″, satellites de la fenêtre 94–219 kpc, z aux quantiles 10/50/90 % = "
      + " / ".join(f"{z:.3f}" for z in z_sdss) + " : "
      + " / ".join(f"{kpc(z, 3.0):.2f}" for z in z_sdss) + " kpc")
z_desi = np.array([Z_LO, 0.5 * (Z_LO + ZMAX), ZMAX])
for tag, z in zip(("lo", "mid", "hi"), z_desi):
    VALUES.add(f"t5iv_desi_fibre_kpc_{tag}", kpc(z, 1.5), 1)
print("DESI 1,5″, z = " + " / ".join(f"{z:.4f}" for z in z_desi) + " : "
      + " / ".join(f"{kpc(z, 1.5):.2f}" for z in z_desi) + " kpc")


def corr(t):
    t = np.asarray(t)
    return np.sqrt(np.minimum.outer(t, t) / np.maximum.outer(t, t))


def hsd(t, a):
    return a * (1 - np.exp(2 * t)) / (1 - np.exp(2))


def boundaries(t, a):
    from scipy import optimize
    c = []
    for k in range(len(t)):
        target = hsd(t[k], a)
        if k == 0:
            c.append(stats.norm.isf(target))
            continue
        mvn = stats.multivariate_normal(mean=np.zeros(k + 1), cov=corr(t[:k + 1]))
        c.append(optimize.brentq(lambda x: (1 - mvn.cdf(np.array(c + [x]))) - target, 0.5, 8.0))
    return np.array(c)


def power(theta, t, c):
    """Puissance cumulée ; theta : z attendu à t = 1."""
    out = []
    for k in range(1, len(t) + 1):
        sub = stats.multivariate_normal(mean=theta * np.sqrt(t[:k]), cov=corr(t[:k]))
        out.append(1 - sub.cdf(c[:k]))
    return np.array(out)


print("\n" + "=" * 96)
print("2. Hypothèses de puissance")
print("=" * 96)
# Tests (i)–(iii) : mêmes constantes que tour4_preenregistrement_plan.py (σ d'un CG4 ou d'un cœur externe seul).
M_lim = 19.0 - cos_p.distmod(ZMAX).value
f_sat = (sat.M_r <= M_lim).mean()
s_E = (13.3 - (-5.4)) / (2 * 1.959964)
s_ext = (28.7 - (-2.2)) / (2 * 1.959964)
s_d4k = (0.031 - (-0.154)) / (2 * 1.959964)
# Test (iv) : référence SDSS R-2026-27, en D_n4000 (valeurs brutes du fragment de valeurs).
raw = dict(re.findall(r"\\defval\{(cdn_[a-z0-9_]+)\}.*?% raw=([-+0-9.eE]+)",
                      (paths.VALUES_DIR / "claude_centroid_dn4000.tex").read_text()))
sd_iv = float(raw["cdn_cen_sd"])
n_cg4_sdss = int(float(raw["cdn_cores_cg"]))
slope_bgg = abs(float(raw["cdn_bgg_common"]))
emi_iv = float(raw["cdn_emi"])
b3_sdss = abs(float(raw["cdn_cen_diff"]))
rho_bgg_cen = 0.65                       # Spearman log R_BGG – log R_cen, 0,63 (CG4) et 0,67 (Control4C)
vif = 1 / np.sqrt(1 - rho_bgg_cen ** 2)  # inflation grossière de l'erreur type si log R_BGG est ajouté (cupcake)
tests = {
    "(i)": dict(sigma1=s_E * np.sqrt(47) / np.sqrt(f_sat), emi=5.0, n=N_CG4),
    "(ii)": dict(sigma1=s_ext * np.sqrt(22), emi=8.0, n=N_EXT),
    "(iii)": dict(sigma1=s_d4k * 1.15 / np.sqrt(0.85) * np.sqrt(47), emi=0.05, n=N_CG4),
    "(iv)": dict(sigma1=sd_iv * np.sqrt(n_cg4_sdss), emi=emi_iv, n=N_CG4),
}
print(f"(iv) : SE SDSS = {sd_iv:.4f} D_n4000/dex pour {n_cg4_sdss} CG4 ; σ par CG4 = {tests['(iv)']['sigma1']:.3f} ; "
      f"|gradient commun vers la BGG| = {slope_bgg:.3f} ; EMI = {emi_iv:.4f} D_n4000/dex ; "
      f"|contraste SDSS| = {b3_sdss:.3f} ; inflation si R_BGG ajusté ≈ ×{vif:.2f}")
for look, n in zip(LOOKS, N_CG4):
    se = tests["(iv)"]["sigma1"] / np.sqrt(n)
    print(f"  SE attendue de (iv) à {look} ({n} CG4) : {se:.4f} ; ×{vif:.2f} avec R_BGG : {se * vif:.4f}")
    VALUES.add(f"t5iv_se_{look}", se, 3)
n_fixed_iv = (tests["(iv)"]["sigma1"] * (stats.norm.isf(ALPHA * 0.1) + stats.norm.ppf(0.8)) / emi_iv) ** 2
print(f"  CG4 pour 80 % à l'EMI, analyse unique à α × 0,1 : {n_fixed_iv:.0f}")
VALUES.add("t5iv_n_fixed_w10", n_fixed_iv, 0)
VALUES.add("t5iv_sdss_se", sd_iv, 3)
VALUES.add("t5iv_bgg_common_slope", slope_bgg, 3)
VALUES.add("t5iv_emi", emi_iv, 3)
VALUES.add("t5iv_vif", vif, 2)

print("\n" + "=" * 96)
print("3. Puissance finale cumulée à l'EMI selon les poids initiaux (i)/(ii)/(iii)/(iv), avant recyclage")
print("=" * 96)
WEIGHTS = {"w3": (1/3, 1/3, 1/3, 0.0), "w10": (0.3, 0.3, 0.3, 0.1),
           "w4": (0.25, 0.25, 0.25, 0.25), "w3x": (0.25, 0.25, 0.4, 0.1)}
for tag, w in WEIGHTS.items():
    out = []
    for wk, (name, p) in zip(w, tests.items()):
        if wk == 0:
            out.append(float("nan"))
            continue
        t = p["n"] / p["n"][-1]
        c = boundaries(t, ALPHA * wk)
        pw = power(p["emi"] / (p["sigma1"] / np.sqrt(p["n"][-1])), t, c)
        out.append(pw[-1])
        VALUES.add_percent(f"t5iv_{tag}_power_{name.strip('()')}", pw[-1])
    print("poids " + "/".join(f"{x:.2f}" for x in w) + " : " +
          " | ".join(f"{n} {x:.0%}" if np.isfinite(x) else f"{n} recyclage seul" for n, x in zip(tests, out)))

print("\n" + "=" * 96)
print("4. Test (iv) : puissance cumulée DR1 / DR2 / final selon l'effet vrai (poids 0,1 et 0,25)")
print("=" * 96)
p = tests["(iv)"]
t = p["n"] / p["n"][-1]
for wk, wtag in ((0.1, "w10"), (0.25, "w4")):
    c = boundaries(t, ALPHA * wk)
    for label, effect, etag in (("EMI", emi_iv, "emi"), ("moitié de l'estimation SDSS", b3_sdss / 2, "half"),
                                ("estimation SDSS naïve", b3_sdss, "naive")):
        for adj, infl in (("marginal", 1.0), ("à R_BGG fixé", vif)):
            pw = power(effect / (p["sigma1"] * infl / np.sqrt(p["n"][-1])), t, c)
            print(f"poids {wk:.2f}, effet {effect:.3f} ({label}), {adj:13s} : "
                  + " / ".join(f"{x:.0%}" for x in pw) + f"   (z > " + " / ".join(f"{x:.2f}" for x in c) + ")")
            if adj == "marginal":
                VALUES.add_percent(f"t5iv_{wtag}_{etag}_power_final", pw[-1])
            else:
                VALUES.add_percent(f"t5iv_{wtag}_{etag}_power_final_adj", pw[-1])

VALUES.write()
