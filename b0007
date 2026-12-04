"""Ordres de grandeur pour cadrer le papier III (aucune donnée externe).

1. Surdensité moyenne d'un halo NFW à l'intérieur de r, pour des hôtes typiques des CG4.
2. Profondeur et volume d'un échantillon CG4 « à la papier I » dans DESI BGS.
3. Puissance statistique : nombre de quartets nécessaire pour détecter un résidu donné.

Exécution depuis la racine de CG_3 : python -m cg3 --only claude_chiffres_cadrage
Les valeurs citées dans l'article sont écrites dans paper/values/claude_chiffres_cadrage.tex.
"""

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import norm

from cg3.latex_values import ValueStore

VALUES = ValueStore("claude_chiffres_cadrage", source=__file__)

H0, OM = 67.8, 0.308          # Papier I
C_KMS = 299792.458
G = 4.30091e-9                # Mpc (km/s)^2 / Msun


def efunc(z):
    return np.sqrt(OM * (1 + z) ** 3 + 1 - OM)


def comoving(z):
    return C_KMS / H0 * quad(lambda x: 1 / efunc(x), 0, z)[0]


def lum_dist(z):
    return (1 + z) * comoving(z)


def rho_crit(z):
    return 3 * (H0 * efunc(z)) ** 2 / (8 * np.pi * G)  # Msun / Mpc^3


def m_nfw(y):
    return np.log1p(y) - y / (1 + y)


def c200c_dutton(m200c, h=H0 / 100):
    """Dutton & Macciò (2014), z = 0, M200c en Msun/h."""
    return 10 ** (0.905 - 0.101 * np.log10(m200c * h / 1e12))


def overdensity_radius(m200c, delta, z=0.03):
    c = c200c_dutton(m200c)
    r200 = (3 * m200c / (4 * np.pi * 200 * rho_crit(z))) ** (1 / 3)
    # Delta(x) = 200 m(cx) / m(c) / x^3
    x = brentq(lambda x: 200 * m_nfw(c * x) / m_nfw(c) / x ** 3 - delta, 1e-3, 1)
    return r200, x


print("1) Rayons de surdensité NFW (z = 0,03 ; c200c de Dutton & Macciò 2014)")
print(f"{'log M200c':>9} {'c200c':>6} {'r200c':>7} " + " ".join(f"{'r'+str(d)+'c':>12}" for d in (1000, 2000, 5000)))
for logm in (12.86, 13.13, 13.21, 13.83):
    m = 10 ** logm
    cols = []
    for delta in (1000, 2000, 5000):
        r200, x = overdensity_radius(m, delta)
        cols.append(f"{x:5.2f}={1e3 * x * r200:4.0f}kpc")
        VALUES.add(f"nfw_m{round(logm * 100)}_r{delta}c_kpc", 1e3 * x * r200, 0)
    print(f"{logm:9.2f} {c200c_dutton(m):6.2f} {1e3 * r200:6.0f}k " + " ".join(f"{c:>12}" for c in cols))
    VALUES.add(f"nfw_m{round(logm * 100)}_c200c", c200c_dutton(m), 2)
    VALUES.add(f"nfw_m{round(logm * 100)}_r200c_kpc", 1e3 * r200, 0)

print("\n2) Profondeur DESI BGS à population fixée (4e membre à 3 mag de la BGG)")
z_sdss = 0.0452
dl0 = lum_dist(z_sdss)
for r_lim, label, tag in ((19.5, "BGS Bright", "bright"), (20.175, "BGS Faint", "faint")):
    for kcorr_per_z in (0.0, 1.0):  # K_r ~ 1.0 z pour une galaxie rouge, approximation grossière
        target = 5 * np.log10(dl0) + (r_lim - 17.77)
        f = lambda z: 5 * np.log10(lum_dist(z)) + kcorr_per_z * z - kcorr_per_z * z_sdss - target
        z = brentq(f, z_sdss, 0.5)
        vol = (comoving(z) / comoving(z_sdss)) ** 3
        print(f"  {label:10s} r<{r_lim:<6} K={kcorr_per_z:.1f}z : z_max={z:.3f}, volume/unité d'aire = x{vol:4.1f}")
        suffix = "_kcorr" if kcorr_per_z else ""
        VALUES.add(f"bgs_{tag}_zmax{suffix}", z, 3)
        VALUES.add(f"bgs_{tag}_volume_gain{suffix}", vol, 1)

area_sdss = 7700.0  # deg², ordre de grandeur de l'intersection Lim-Tempel (à vérifier)
vol_gain = (comoving(0.097) / comoving(z_sdss)) ** 3
n_cg4_sdss = 78
print(f"  SDSS : {n_cg4_sdss} CG4 (dont 62 non scindés) sur ~{area_sdss:.0f} deg² → {n_cg4_sdss / area_sdss:.4f} /deg²")
for area, label, tag in ((2680, "DESI DR1, zones ≥3 passages", "dr1"), (2680 * 1.6, "DR2 (~ +60 % d'aire, hypothèse)", "dr2"),
                         (14000, "DESI final", "final")):
    for comp in (0.4, 0.66, 0.8):
        n = n_cg4_sdss * vol_gain * area / area_sdss * comp
        print(f"  {label:32s} complétude quartet {comp:.2f} : ~{n:5.0f} CG4 (×{n / n_cg4_sdss:4.1f})")
        VALUES.add(f"desi_{tag}_cg4_c{round(comp * 100)}", n, 0, note=f"quartet completeness {comp}")

d_sdss = comoving(z_sdss)
v_sdss = 4 / 3 * np.pi * d_sdss ** 3 * area_sdss / 41252.96
print(f"\n  Volume SDSS z<0,0452 : {v_sdss:.2e} Mpc³ ; TNG100 : {(75 / 0.6774) ** 3:.2e} ; TNG300 : {(205 / 0.6774) ** 3:.2e}"
      f" ; MTNG740 : {(740 / 0.6774) ** 3:.2e}")
for name, box in (("TNG100", 75), ("TNG300", 205), ("MTNG740", 740)):
    v = (box / 0.6774) ** 3
    print(f"  {name:8s}: ~{62 * v / v_sdss:7.0f} CG4 non scindés attendus par projection (si abondance = SDSS)")
    VALUES.add(f"{name.lower()}_cg4_expected", 62 * v / v_sdss, 0)

print("\n3) Puissance : facteur k sur l'effectif (CG4 et témoins) pour détecter Δ à 80 % (α = 5 %, bilatéral)")
cases = {
    "E-class à 150 kpc (+4,0 [−5,4 ; +13,3]), 47 CG4": (4.0, -5.4, 13.3, 47),
    "S0 DS18 apparié (Codex, +7,1 [−5,1 ; +19,7]), 40 paires": (7.1, -5.1, 19.7, 40),
    "< 94 kpc (+1,3 [−15,6 ; +18,7]), 11 CG4": (1.3, -15.6, 18.7, 11),
}
CASE_KEYS = dict(zip(cases, ("eclass", "szero", "inner")))   # préfixes des clés, dans l'ordre de cases
zsum = norm.ppf(0.975) + norm.ppf(0.80)
for name, (est, lo, hi, n) in cases.items():
    se = (hi - lo) / (2 * 1.96)
    print(f"  {name}: σ = {se:4.2f} points")
    VALUES.add(f"power_{CASE_KEYS[name]}_sigma", se, 2, note="points")
    for delta in (3, 5, 8, 10):
        k = (se * zsum / delta) ** 2
        print(f"     Δ = {delta:2d} points → k = {k:5.1f} → ~{k * n:5.0f} unités")
        VALUES.add(f"power_{CASE_KEYS[name]}_k_d{delta}", k, 1)
        VALUES.add(f"power_{CASE_KEYS[name]}_n_d{delta}", k * n, 0)

print("\n   Dilution par la projection : Δ_obs = f_réel × Δ_local (si les alignements fortuits se comportent comme les cœurs)")
for f_real in (0.2, 0.5, 0.7):
    print(f"     f_réel = {f_real:.1f} : un Δ_obs de +4 points correspond à Δ_local ≈ {4 / f_real:4.1f} points")

print("\n   Coupes de pureté vs pondération (exemple Zandivarez et al. 2026)")
for keep, purity in ((1.0, 0.50), (0.16, 0.79), (0.07, 0.84)):
    eff = keep * (purity / 0.50) ** 2
    print(f"     garder {keep:4.0%} à pureté {purity:.2f} → efficacité statistique relative ≈ {eff:4.2f}")
    VALUES.add(f"purity_efficiency_keep{round(keep * 100)}", eff, 2)

VALUES.write()
