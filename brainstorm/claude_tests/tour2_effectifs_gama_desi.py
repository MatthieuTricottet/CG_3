"""Tour 2 (Claude) : combien de cœurs « voisin disqualifiant externe seul » (case de Codex) attendre
dans GAMA et DESI, et quelle précision sur leur contraste de fraction E ?

Codex (tour 2, § 2) : dans SDSS, 22 cœurs ne sont disqualifiés de l'isolement que par des galaxies
d'un autre halo Lim ; écart de fraction E +13,3 points [−2,2 ; +28,7] face aux 215 cœurs disqualifiés
de l'intérieur. Il demande l'effectif GAMA indépendant de cette case avant de choisir.

Hypothèses (ordres de grandeur, à remplacer par un comptage réel) :
- même sélection absolue que les papiers I–II (4e membre à 3 mag de la BGG), donc z_max fixé par la
  magnitude limite apparente du relevé ; correction K nulle ou ≈ 1,0·z mag (galaxie rouge, grossier) ;
- densité de cœurs par volume comobile identique à SDSS ; facteur de complétude des quartets relatif à
  SDSS (collisions de fibres SDSS, passages DESI) pris dans une fourchette ;
- pour GAMA, on retire le volume z < 0,0452 des champs équatoriaux, déjà couvert par SDSS ;
- IC du contraste ∝ 1/√N (la case de référence croît dans la même proportion).
Exécution depuis la racine de CG_3 : python -m cg3 --only claude_tour2_effectifs_gama_desi
Les valeurs citées dans l'article sont écrites dans paper/values/claude_tour2_effectifs_gama_desi.tex.
"""

import numpy as np

from cg3.latex_values import ValueStore

VALUES = ValueStore("claude_tour2_effectifs_gama_desi", source=__file__)

H0, OM, C_KMS = 67.8, 0.308, 299792.458  # cosmologie du papier I
Z_SDSS, R_SDSS, AREA_SDSS = 0.0452, 17.77, 7700.0  # aire : ordre de grandeur (cupcake), comme au tour 1
N_CELL, HALF_CI, EFFET = 22, 0.5 * (28.7 - (-2.2)), 13.3


def comoving(z, n=4000):
    x = np.linspace(0.0, z, n)
    y = 1.0 / np.sqrt(OM * (1 + x) ** 3 + 1 - OM)
    return C_KMS / H0 * float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


def z_max(r_lim, k_per_z):
    target = 5 * np.log10((1 + Z_SDSS) * comoving(Z_SDSS)) + (r_lim - R_SDSS)
    lo, hi = Z_SDSS, 0.5
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        val = 5 * np.log10((1 + mid) * comoving(mid)) + k_per_z * (mid - Z_SDSS) - target
        lo, hi = (mid, hi) if val < 0 else (lo, mid)
    return 0.5 * (lo + hi)


V_SDSS = AREA_SDSS * comoving(Z_SDSS) ** 3
RELEVES = [  # clé, nom, aire (deg²), r limite, z_min indépendant, complétude des quartets relative à SDSS (bas, haut)
    ("gamathree", "GAMA G09+G12+G15", 180.0, 19.8, Z_SDSS, (1.0, 1.3)),
    ("gamafive", "GAMA 5 champs (G23 en i, cupcake)", 286.0, 19.8, Z_SDSS, (1.0, 1.3)),
    ("dr1", "DESI DR1, ≥ 3 passages", 2680.0, 19.5, 0.0, (0.4, 0.8)),
    ("dr2", "DESI DR2 (~ +60 % d'aire, cupcake)", 2680.0 * 1.6, 19.5, 0.0, (0.4, 0.8)),
    ("final", "DESI final (~14 000 deg², cupcake)", 14000.0, 19.5, 0.0, (0.66, 0.8)),
]
VALUES.add_count("cell_cores", N_CELL)
VALUES.add("cell_effect", EFFET, 1, signed=True, note="points")
VALUES.add("cell_half_ci", HALF_CI, 1, note="points")

print(f"Référence SDSS : {N_CELL} cœurs dans la case, contraste +{EFFET} ± {HALF_CI:.1f} points (IC 95 %).")
print("Effet détectable à 80 % de puissance (α = 5 %, bilatéral) = 2,80 σ.\n")
print(f"{'relevé':38s} {'K':>5s} {'z_max':>6s} {'V/V_SDSS':>9s} {'N case':>11s} {'± IC seul':>12s} {'± IC + SDSS':>12s} {'effet détectable (+SDSS)':>25s}")
for survey, nom, area, rlim, zmin_ind, (c_lo, c_hi) in RELEVES:
    for k in (0.0, 1.0):
        zm = z_max(rlim, k)
        v = area * (comoving(zm) ** 3 - comoving(zmin_ind) ** 3) / V_SDSS
        n_lo, n_hi = N_CELL * v * c_lo, N_CELL * v * c_hi
        hw = lambda n: HALF_CI * np.sqrt(N_CELL / n)
        det = lambda n: 2.80 * hw(n) / 1.96
        print(f"{nom:38s} {k:4.1f}z {zm:6.3f} {v:9.2f} {n_lo:5.0f}–{n_hi:<5.0f} "
              f"{hw(n_hi):5.1f}–{hw(n_lo):<5.1f} {hw(N_CELL + n_hi):5.1f}–{hw(N_CELL + n_lo):<5.1f} "
              f"{det(N_CELL + n_hi):10.1f}–{det(N_CELL + n_lo):<5.1f} pts")
        prefix = f"{survey}{'_kcorr' if k else ''}"
        VALUES.add(f"{prefix}_zmax", zm, 3)
        VALUES.add(f"{prefix}_volume_ratio", v, 2)
        VALUES.add(f"{prefix}_cell_low", n_lo, 0)
        VALUES.add(f"{prefix}_cell_high", n_hi, 0)
        VALUES.add(f"{prefix}_mde_best", det(N_CELL + n_hi), 1, note="points, combined with SDSS")
        VALUES.add(f"{prefix}_mde_worst", det(N_CELL + n_lo), 1, note="points, combined with SDSS")
print("\nLecture : la case n'est tranchée (effet de +13 points détectable à 80 %) que si l'effet détectable")
print("combiné tombe sous ~13 points.")

VALUES.write()
