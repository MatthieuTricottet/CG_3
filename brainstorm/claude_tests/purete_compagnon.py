"""Pureté d'un « compagnon proche » défini en projection, dans des hôtes lisses (sans paires liées).

Pour chaque satellite d'un hôte jouet (mêmes hôtes que pilote_orientation_jouet.py, forme triaxiale),
on cherche son plus proche voisin projeté parmi les membres (BGG incluse) et on regarde la distance 3D
réelle à ce voisin, avec ou sans coupure en |Δv|. Ligne de base : ce que donne le seul hasard.

Exécution depuis la racine de CG_3 : python -m cg3 --only claude_purete_compagnon
Les valeurs citées dans l'article sont écrites dans paper/values/claude_purete_compagnon.tex.
"""
import numpy as np
import pilote_orientation_jouet as m

from cg3.latex_values import ValueStore

VALUES = ValueStore("claude_purete_compagnon", source=__file__)

rng = np.random.default_rng(3)
rows = []
for h in range(15000):
    logm = np.clip(rng.normal(13.15, 0.30), 12.5, 14.5)
    m200 = 10 ** logm
    r200 = (3 * m200 / (4 * np.pi * 200 * m.RHO_C)) ** (1 / 3) * 1e3
    sig = 0.6 * np.sqrt(m.G * m200 / (r200 / 1e3))
    nsat = 3 + rng.poisson(3.0 * (m200 / 10 ** 13.15) ** 0.9)
    ba = rng.uniform(0.6, 0.9)
    ax = np.array([1.0, ba, ba * rng.uniform(0.6, 0.85)])
    ax = ax / np.prod(ax) ** (1 / 3)
    mrad = m.nfw_sample(rng, nsat, 0.8, 1.6)
    u = rng.normal(size=(nsat, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    pos = np.vstack([[0, 0, 0], mrad[:, None] * u * ax * r200])
    vel = np.vstack([[0, 0, 0], rng.normal(size=(nsat, 3)) * sig * (ax / np.sqrt(np.mean(ax ** 2))) ** 0.4])
    n = rng.normal(size=3); n /= np.linalg.norm(n)
    e1, e2 = m.basis(n)
    p = np.column_stack([pos @ e1, pos @ e2]); v = vel @ n
    d2 = np.linalg.norm(p[:, None] - p[None], axis=2); np.fill_diagonal(d2, np.inf)
    d3 = np.linalg.norm(pos[:, None] - pos[None], axis=2); np.fill_diagonal(d3, np.inf)
    for i in range(1, nsat + 1):
        j = np.argmin(d2[i])
        rows.append((d2[i, j], d3[i, j], abs(v[i] - v[j]), np.linalg.norm(p[i]), np.min(d3[i])))
d2, d3, dv, rproj, d3min = map(np.array, zip(*rows))
print(f"{len(d2)} satellites (hôtes lisses : aucune paire liée)")
VALUES.add_count("toy_satellites", len(d2))
for cut2 in (30, 50, 100):
    sel = d2 < cut2
    for dvcut in (np.inf, 300, 150):
        s = sel & (dv < dvcut)
        print(f"  voisin projeté < {cut2:3d} kpc, |Δv| < {dvcut:>4} km/s : {s.mean():6.2%} des satellites ;"
              f" vrai voisin 3D < {2*cut2:3d} kpc dans {np.mean(d3[s] < 2 * cut2):5.1%} des cas ;"
              f" distance 3D médiane {np.median(d3[s]):4.0f} kpc")
        key = f"r{cut2}_dv{'all' if np.isinf(dvcut) else dvcut}"
        VALUES.add_percent(f"selected_{key}", s.mean(), 1, note="fraction of satellites with such a companion")
        VALUES.add_percent(f"purity_{key}", np.mean(d3[s] < 2 * cut2), 1, note="true 3D neighbour within 2x the cut")
        VALUES.add(f"median_d3_{key}", np.median(d3[s]), 0, note="kpc")

VALUES.write()
