#!/usr/bin/env python
"""Tour 4 (4 décembre 2026) — Claude : chiffres de conception du brouillon de pré-enregistrement du papier IV.

Calculs de plan uniquement :
  1. part des satellites SDSS assez lumineux pour avoir un score GZ DESI à z_max (satellites poolés, sans étiquette) ;
  2. frontières d'un plan séquentiel à trois analyses (DR1, DR2, relevé final), dépense de type O'Brien–Fleming
     (Lan–DeMets), unilatéral, par test (α/3 sous Holm) ; comparaison avec Hwang–Shih–DeCani γ = −2 et Pocock
     (section 6) ;
  3. facteur d'inflation du plan et information cible par test à l'effet minimal d'intérêt ;
  4. effectifs attendus (cupcake) et puissance à chaque étape.
Aucun contraste CG4 − témoins n'est calculé.
Exécution depuis la racine de CG_3 : python -m cg3 --only claude_tour4_preenregistrement_plan
Les valeurs citées dans l'article sont écrites dans paper/values/claude_tour4_preenregistrement_plan.tex.
"""
import numpy as np
import pandas as pd
from astropy.cosmology import FlatLambdaCDM
from scipy import optimize, stats

from cg3 import paths
from cg3.latex_values import ValueStore

VALUES = ValueStore("claude_tour4_preenregistrement_plan", source=__file__)
LOOKS = ("dr1", "dr2", "final")         # suffixes des clés, un par analyse du plan
cos_p = FlatLambdaCDM(H0=67.8, Om0=0.308)
ZMAX = 0.0969
ALPHA = 0.025                      # unilatéral, risque familial des trois tests
K_TESTS = 3
T_PLAN = np.array([0.17, 0.45, 1.0])   # fractions d'information prévues (cupcake)

print("=" * 96)
print("1. Satellites assez lumineux pour GZ DESI (r < 19) jusqu'à z_max — SDSS poolé, sans étiquette")
print("=" * 96)
M_lim = 19.0 - cos_p.distmod(ZMAX).value
g = pd.read_csv(paths.WP0_GALAXIES_MASTER)
sat = g[(g.rank_dist > 1) & g.rij.between(94, 219)]
f_sat = (sat.M_r <= M_lim).mean()
print(f"M_r limite (r = 19 à z = {ZMAX}, sans K) = {M_lim:.2f} ; part des satellites de la fenêtre 94–219 kpc "
      f"plus lumineux : {f_sat:.0%} (n = {len(sat)})")
per_q = sat.assign(ok=sat.M_r <= M_lim).groupby("quartet_uid").ok.sum()
print(f"Quartets de la fenêtre gardant ≥ 1 satellite : {(per_q >= 1).mean():.0%} ; satellites gardés par quartet, "
      f"moyenne {per_q.mean():.2f} sur 3")
VALUES.add("gz_mr_limit", M_lim, 2, note="M_r for r = 19 at z_max, no K correction")
VALUES.add_percent("gz_satellite_fraction", f_sat)
VALUES.add_count("gz_window_satellites", len(sat))
VALUES.add_percent("gz_quartets_keep_one", (per_q >= 1).mean())
VALUES.add("gz_mean_kept_satellites", per_q.mean(), 2)


def spend(t, a):
    return 2 * (1 - stats.norm.cdf(stats.norm.ppf(1 - a / 2) / np.sqrt(t)))


def corr(t):
    t = np.asarray(t)
    return np.sqrt(np.minimum.outer(t, t) / np.maximum.outer(t, t))


def boundaries(t, a):
    c = []
    for k in range(len(t)):
        target = spend(t[k], a)
        if k == 0:
            c.append(stats.norm.isf(target))
            continue
        mvn = stats.multivariate_normal(mean=np.zeros(k + 1), cov=corr(t[:k + 1]))
        f = lambda x: (1 - mvn.cdf(np.array(c + [x]))) - target
        c.append(optimize.brentq(f, 1.0, 8.0))
    return np.array(c)


def power(theta, t, c):
    """theta : z attendu à l'information maximale (t = 1)."""
    mvn = stats.multivariate_normal(mean=theta * np.sqrt(t), cov=corr(t))
    cum = []
    for k in range(1, len(t) + 1):
        sub = stats.multivariate_normal(mean=theta * np.sqrt(t[:k]), cov=corr(t[:k]))
        cum.append(1 - sub.cdf(c[:k]))
    return np.array(cum)


print("\n" + "=" * 96)
print("2. Frontières du plan séquentiel (fractions d'information prévues t = 0,17 / 0,45 / 1)")
print("=" * 96)
a_test = ALPHA / K_TESTS
for tag, a, lbl in (("single", ALPHA, "α = 0,025 (un seul test)"), ("holm", a_test, "α = 0,025/3 par test (Holm, départ)")):
    c = boundaries(T_PLAN, a)
    for look, bound in zip(LOOKS, c):
        VALUES.add(f"obf_{tag}_bound_{look}", bound, 2)
    nom = stats.norm.sf(c)
    print(f"{lbl:38s} : z > " + " / ".join(f"{x:.2f}" for x in c) + "   (p nominal " +
          " / ".join(f"{x:.1e}" for x in nom) + ")")

c3 = boundaries(T_PLAN, a_test)
theta_fixed = stats.norm.isf(a_test) + stats.norm.ppf(0.8)
theta_gsd = optimize.brentq(lambda th: power(th, T_PLAN, c3)[-1] - 0.8, 1.0, 6.0)
infl = (theta_gsd / theta_fixed) ** 2
print(f"Facteur d'inflation de l'information pour 80 % de puissance à α/3 : {infl:.3f}")
VALUES.add("obf_inflation", infl, 3)

print("\n" + "=" * 96)
print("3. Information cible par test à l'effet minimal d'intérêt (EMI), α/3 unilatéral, 80 %")
print("=" * 96)
s_tract = (-0.002 - (-0.223)) / (2 * 1.959964)   # σ SDSS interaction e_Tractor (variante sSFR), 47 CG4
s_d4k = (0.031 - (-0.154)) / (2 * 1.959964)      # variante Dn4000
s_E = (13.3 - (-5.4)) / (2 * 1.959964)           # contraste E à 150 kpc, 47 CG4
s_ext = (28.7 - (-2.2)) / (2 * 1.959964)         # case externe seul, 22 cœurs
tests = {
    "(i) classe lisse GZ DESI, +5 pts": dict(sigma1=s_E * np.sqrt(47) / np.sqrt(f_sat), emi=5.0, unit="CG4 fenêtre",
                                            key="smooth"),
    "(ii) externe seul − interne seul, +8 pts": dict(sigma1=s_ext * np.sqrt(22), emi=8.0, unit="cœurs case externe seul",
                                                    key="external"),
    "(iii) interaction e × Dn4000, −0,05": dict(sigma1=s_d4k * 1.15 / np.sqrt(0.85) * np.sqrt(47), emi=0.05,
                                               unit="CG4 fenêtre", key="interaction"),
}
for name, p in tests.items():
    n_fixed = (p["sigma1"] * theta_fixed / p["emi"]) ** 2
    se_max = p["emi"] / theta_gsd
    print(f"{name:42s} : SE cible = {se_max:.4g} ; N fixe = {n_fixed:5.0f}, N séquentiel = {n_fixed*infl:5.0f} {p['unit']}")
    p["n_max"] = n_fixed * infl
    VALUES.add(f"target_se_{p['key']}", se_max, 4 if p["key"] == "interaction" else 2)
    VALUES.add(f"n_fixed_{p['key']}", n_fixed, 0)
    VALUES.add(f"n_sequential_{p['key']}", n_fixed * infl, 0)

print("\n" + "=" * 96)
print("4. Effectifs attendus (cupcake) et puissance cumulée à l'EMI, avec les frontières observées")
print("=" * 96)
# CG4 non scindés dans 94–219 kpc : DR1 central ~80 (tour4_callen_desi), DR2 ×2,5, final ×5,5 (cupcake)
# Cœurs « externe seul » : DR1 ~45 (tour 2 : 27–58), mêmes multiplicateurs
scen = {"CG4 fenêtre": np.array([80, 200, 440]), "cœurs case externe seul": np.array([45, 112, 250])}
for tag, unit in (("cg4", "CG4 fenêtre"), ("external", "cœurs case externe seul")):
    for look, count in zip(LOOKS, scen[unit]):
        VALUES.add_count(f"scenario_{tag}_{look}", int(count))
for name, p in tests.items():
    n = scen[p["unit"]]
    t = n / n[-1]
    c = boundaries(t, a_test)
    se = p["sigma1"] / np.sqrt(n)
    theta = p["emi"] / se[-1]
    pw = power(theta, t, c)
    print(f"{name:42s} : N = {n.tolist()} ; t = " + "/".join(f"{x:.2f}" for x in t) +
          " ; z > " + "/".join(f"{x:.2f}" for x in c) + " ; puissance cumulée " +
          "/".join(f"{x:.0%}" for x in pw))

print("\n" + "=" * 96)
print("5. Puissance finale à l'EMI selon la répartition initiale de α (Holm pondéré, avant tout recyclage)")
print("=" * 96)
names = list(tests)
for weighting, w in enumerate(((1/3, 1/3, 1/3), (0.25, 0.25, 0.5), (0.5, 0.25, 0.25), (0.4, 0.4, 0.2)), start=1):
    out = []
    for wk, name in zip(w, names):
        p = tests[name]
        n = scen[p["unit"]]
        t = n / n[-1]
        c = boundaries(t, ALPHA * wk)
        theta = p["emi"] / (p["sigma1"] / np.sqrt(n[-1]))
        out.append(power(theta, t, c)[-1])
    for name, final_power in zip(names, out):
        VALUES.add_percent(f"holm_w{weighting}_power_{tests[name]['key']}", final_power)
    print("poids (i)/(ii)/(iii) = " + "/".join(f"{x:.2f}" for x in w) + " : puissance finale " +
          " / ".join(f"{x:.0%}" for x in out))

print("\n" + "=" * 96)
print("6. Famille de dépense : O'Brien–Fleming contre Hwang–Shih–DeCani (γ = −2) et Pocock — puissance DR1 / DR2 / finale")
print("=" * 96)


def boundaries_gen(t, a, spend_f):
    c = []
    for k in range(len(t)):
        target = spend_f(t[k], a)
        if k == 0:
            c.append(stats.norm.isf(target))
            continue
        mvn = stats.multivariate_normal(mean=np.zeros(k + 1), cov=corr(t[:k + 1]))
        c.append(optimize.brentq(lambda x: (1 - mvn.cdf(np.array(c + [x]))) - target, 0.5, 8.0))
    return np.array(c)


FAMILY_KEYS = {"O'Brien–Fleming": "obf", "HSD γ = −2": "hsd", "Pocock": "pocock"}
fams = {
    "O'Brien–Fleming": spend,
    "HSD γ = −2": lambda t, a: a * (1 - np.exp(2 * t)) / (1 - np.exp(2)),
    "Pocock": lambda t, a: a * np.log(1 + (np.e - 1) * t),
}
for fam, f in fams.items():
    out = []
    for name in names:
        p = tests[name]
        n = scen[p["unit"]]
        t = n / n[-1]
        c = boundaries_gen(t, a_test, f)
        theta = p["emi"] / (p["sigma1"] / np.sqrt(n[-1]))
        pw = power(theta, t, c)
        out.append(f"{pw[0]:.0%}/{pw[1]:.0%}/{pw[2]:.0%} (z > {c[0]:.2f}/{c[1]:.2f}/{c[2]:.2f})")
        for look, cumulative_power, bound in zip(LOOKS, pw, c):
            VALUES.add_percent(f"{FAMILY_KEYS[fam]}_power_{p['key']}_{look}", cumulative_power)
            if p["key"] == "smooth":   # frontières des tests (i) et (iii), identiques (mêmes N)
                VALUES.add(f"{FAMILY_KEYS[fam]}_bound_{look}", bound, 2)
    print(f"{fam:16s} : " + " | ".join(out))

hsd_planned = boundaries_gen(T_PLAN, a_test, fams["HSD γ = −2"])
print("\nFrontières HSD γ = −2 aux fractions prévues t = 0,17 / 0,45 / 1, α/3 :",
      " / ".join(f"{x:.2f}" for x in hsd_planned))
for look, fraction, bound in zip(LOOKS, T_PLAN, hsd_planned):
    VALUES.add(f"hsd_planned_bound_{look}", bound, 2)
    VALUES.add(f"planned_information_{look}", fraction, 2)

VALUES.write()
