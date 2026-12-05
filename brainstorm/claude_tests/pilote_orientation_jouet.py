"""Modèle jouet du biais d'orientation dans la sélection des groupes compacts.

Question : à séparation médiane projetée <R_ij> égale, un cœur « BGG + 3 plus proches »
(Control4C) qui passe aussi les critères de Hickson (compacité, population, isolement)
est-il vu sous une orientation particulière ? Si oui, que deviennent la forme projetée
de la BGG, la dispersion de vitesse, les rayons 3D des satellites et une fraction
« E » qui ne dépend QUE de la position 3D (aucune interaction locale dans le modèle) ?

Hôtes : NFW de satellites (c_gal = 0,8, tronqué à 1,6 r200c, 3 + Poisson(3) satellites
éligibles) déformé en ellipsoïde, plus un fond de galaxies éligibles hors hôte (1,5 Mpc^-2)
qui ne compte que pour l'isolement ; BGG triaxiale au centre,
alignée sur le halo à un angle aléatoire près ; observateurs isotropes.
Calibration grossière sur le papier II : quartiles de <R_ij> des Control4C ~[183, 251, 336] kpc
(observé [187, 293, 436]) ; ~6 % des cœurs passent les critères (observé 52/765) ; ~12 % passent
l'isolement dans 94–219 kpc (observé 25/204).
Tout est jouet : les amplitudes dépendent des formes adoptées. Seules les tendances
(et leur signe) sont à retenir. Résultats : resultats_orientation.txt.

Usage depuis la racine de CG_3 : python -m cg3 --all --only claude_pilote_orientation_jouet   (≈ 5 min)
(ou python brainstorm/claude_tests/pilote_orientation_jouet.py [--hosts 20000] [--views 4]).
Les valeurs citées dans l'article sont écrites dans paper/values/claude_pilote_orientation_jouet.tex
(seulement par main() : les modules qui importent celui-ci n'écrivent rien en son nom).
Dépendances : numpy (et cg3 pour l'écriture des valeurs). Compléments : analyse_orientation_split.py, purete_compagnon.py.
"""

import argparse
from itertools import combinations

import numpy as np

from cg3.latex_values import ValueStore
from cg3.p30_origin import slow_companion_flags

G = 4.30091e-9           # Mpc (km/s)^2 / Msun
H0, OM, Z = 67.8, 0.308, 0.03
RHO_C = 3 * (H0 * np.sqrt(OM * (1 + Z) ** 3 + 1 - OM)) ** 2 / (8 * np.pi * G)
SIGMA_MIN = 0.931        # Lsun/pc^2, équivaut à mu_r = 26,33 mag/arcsec^2 (sans gradation cosmologique)
LOGIT_A, LOGIT_B, LOGIT_C = -0.85, -1.30, 0.60   # P(E | r3D/r200c, M) : 0,3 à r200c, 0,7 à 0,05 r200c


def nfw_sample(rng, n, c, rmax):
    """Rayons (en unités de r200) d'un profil NFW de concentration c tronqué à rmax."""
    m = lambda x: np.log1p(c * x) - c * x / (1 + c * x)
    grid = np.linspace(1e-4, rmax, 4000)
    cdf = m(grid) / m(rmax)
    return np.interp(rng.random(n), cdf, grid)


def random_rotation(rng, sigma_deg):
    """Rotation d'angle |N(0, sigma)| autour d'un axe aléatoire (sigma=None : rotation uniforme)."""
    if sigma_deg is None:
        q = rng.normal(size=4)
        q /= np.linalg.norm(q)
        w, x, y, z = q
        return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                         [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                         [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])
    axis = rng.normal(size=3)
    axis /= np.linalg.norm(axis)
    theta = np.deg2rad(abs(rng.normal(0, sigma_deg)))
    k = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(theta) * k + (1 - np.cos(theta)) * k @ k


def enclosing_circle(p):
    """Plus petit cercle contenant 4 points (force brute sur paires et triplets)."""
    best = (None, np.inf)
    for i, j in combinations(range(4), 2):
        c = (p[i] + p[j]) / 2
        r = np.linalg.norm(p[i] - c)
        if r < best[1] and np.all(np.linalg.norm(p - c, axis=1) <= r * (1 + 1e-9)):
            best = (c, r)
    for i, j, k in combinations(range(4), 3):
        a, b, cc = p[i], p[j], p[k]
        d = 2 * (a[0] * (b[1] - cc[1]) + b[0] * (cc[1] - a[1]) + cc[0] * (a[1] - b[1]))
        if abs(d) < 1e-12:
            continue
        ux = ((a @ a) * (b[1] - cc[1]) + (b @ b) * (cc[1] - a[1]) + (cc @ cc) * (a[1] - b[1])) / d
        uy = ((a @ a) * (cc[0] - b[0]) + (b @ b) * (a[0] - cc[0]) + (cc @ cc) * (b[0] - a[0])) / d
        c = np.array([ux, uy])
        r = np.linalg.norm(a - c)
        if r < best[1] and np.all(np.linalg.norm(p - c, axis=1) <= r * (1 + 1e-9)):
            best = (c, r)
    return best


def gapper(v):
    v = np.sort(v)
    n = len(v)
    i = np.arange(1, n)
    return np.sqrt(np.pi) / (n * (n - 1)) * np.sum(i * (n - i) * np.diff(v))


def basis(n):
    a = np.array([1.0, 0, 0]) if abs(n[0]) < 0.9 else np.array([0, 1.0, 0])
    e1 = np.cross(n, a)
    e1 /= np.linalg.norm(e1)
    return e1, np.cross(n, e1)


def simulate(rng, n_hosts, n_views, shape, misalign, aniso_d, lam=3.0, cgal=0.8, rmax=1.6, sigma_bg=1.5, valpha=0.4):
    rows = []
    for h in range(n_hosts):
        logm = np.clip(rng.normal(13.15, 0.30), 12.5, 14.5)
        m200 = 10 ** logm
        r200 = (3 * m200 / (4 * np.pi * 200 * RHO_C)) ** (1 / 3) * 1e3          # kpc
        sig = 0.6 * np.sqrt(G * m200 / (r200 / 1e3))                               # km/s
        nsat = 3 + rng.poisson(lam * (m200 / 10 ** 13.15) ** 0.9)
        # Forme des satellites (axes du halo = axes de référence x, y, z ; x = grand axe).
        if shape == "sphere":
            ax = np.ones(3)
        elif shape == "triaxial":
            ba = rng.uniform(0.6, 0.9)
            ax = np.array([1.0, ba, ba * rng.uniform(0.6, 0.85)])
        else:  # prolate
            q = rng.uniform(0.35, 0.55)
            ax = np.array([1.0, q, q])
        ax = ax / np.prod(ax) ** (1 / 3)
        mrad = nfw_sample(rng, nsat, cgal, rmax)
        u = rng.normal(size=(nsat, 3))
        u /= np.linalg.norm(u, axis=1)[:, None]
        pos = mrad[:, None] * u * ax[None, :] * r200                               # kpc
        vel = rng.normal(size=(nsat, 3)) * sig * (ax / np.sqrt(np.mean(ax ** 2))) ** valpha
        # BGG triaxiale, alignée sur le halo à une rotation près.
        b_ = rng.uniform(0.75, 0.95)
        bgg_axes = np.array([1.0, b_, b_ * rng.uniform(0.6, 0.85)])
        rot = random_rotation(rng, misalign)
        shape_mat = rot @ np.diag(1 / bgg_axes ** 2) @ rot.T
        # Luminosités (Lsun) : BGG de -21,81 vers le haut, satellites à moins de 3 mag.
        lbgg = 10 ** (10.596 + rng.exponential(0.2))
        lsat = lbgg / 15.85 * (1 - rng.random(nsat) * (1 - (0.95 * 15.85) ** -0.2)) ** (-1 / 0.2)
        r3d = np.linalg.norm(pos, axis=1) / r200
        cosphi = np.abs(pos[:, 0]) / np.linalg.norm(pos, axis=1)
        logit = LOGIT_A + LOGIT_B * np.log10(np.maximum(r3d, 1e-3)) + LOGIT_C * (logm - 13.15)
        pe_iso = 1 / (1 + np.exp(-logit))
        pe_ani = 1 / (1 + np.exp(-(logit + aniso_d * (cosphi - 0.5))))
        for _ in range(n_views):
            nvec = rng.normal(size=3)
            nvec /= np.linalg.norm(nvec)
            e1, e2 = basis(nvec)
            p = np.column_stack([pos @ e1, pos @ e2])
            vlos = vel @ nvec
            rp = np.linalg.norm(p, axis=1)
            near = np.argsort(rp)[:3]
            quart = np.vstack([[0.0, 0.0], p[near]])
            dist = [np.linalg.norm(quart[i] - quart[j]) for i, j in combinations(range(4), 2)]
            rij = np.median(dist)
            centre, rg = enclosing_circle(quart)
            others = np.setdiff1d(np.arange(nsat), near)
            # Galaxies éligibles hors hôte (environnement, |dv| < 1000 km/s) : densité de surface sigma_bg par Mpc².
            nbg = rng.poisson(sigma_bg * np.pi * (3 * r200 / 1e3) ** 2)
            rbg = 3 * r200 * np.sqrt(rng.random(nbg))
            tbg = rng.uniform(0, 2 * np.pi, nbg)
            pbg = np.column_stack([rbg * np.cos(tbg), rbg * np.sin(tbg)])
            pall = np.vstack([p[others], pbg]) if (len(others) or nbg) else np.empty((0, 2))
            dothers = np.linalg.norm(pall - centre, axis=1) if len(pall) else np.array([np.inf])
            lq = lbgg + lsat[near].sum()
            compact = lq / (np.pi * (rg * 1e3) ** 2) >= SIGMA_MIN
            population = np.all(dothers > rg)
            isolated = np.all(dothers > 3 * rg)
            # Forme projetée de la BGG et angle de position de son grand axe.
            qmat = np.column_stack([e1, e2, nvec])
            mp = qmat.T @ shape_mat @ qmat
            m2 = mp[:2, :2] - np.outer(mp[:2, 2], mp[2, :2]) / mp[2, 2]
            w, vec = np.linalg.eigh(m2)
            qproj = np.sqrt(w[0] / w[1])
            major = vec[:, 0]
            psi = np.degrees(np.arccos(np.clip(np.abs(p[near] @ major) / rp[near], 0, 1)))
            # R-2026-14 (ajout du 5 décembre, sans tirage aléatoire) : compagnons lents des 3 satellites
            # (r_p < 30 kpc, |dv| <= 300 km/s, |dlog L| <= 1), parmi les membres du cœur puis dans tout l'hôte.
            with_core, with_any = slow_companion_flags(
                np.vstack([[0.0, 0.0], p]), np.concatenate([[0.0], vlos]),
                np.log10(np.concatenate([[lbgg], lsat])), near + 1, np.concatenate([[0], near + 1]))
            rows.append((h, logm, nsat, rij, abs(nvec[0]), qproj,
                         gapper(np.concatenate([[0.0], vlos[near]])),
                         r3d[near].mean(), (r3d[near] * r200).mean() / rp[near].mean(), cosphi[near].mean(), psi.mean(),
                         pe_iso[near].mean(), pe_ani[near].mean(),
                         compact and population and isolated, compact, isolated,
                         with_core.mean(), with_any.mean()))
    names = ["host", "logm", "nsat", "rij", "coslos", "qbgg", "sigv", "r3d", "deproj", "cosphi", "psi",
             "pe_iso", "pe_ani", "cg4", "compact", "isolated", "p30_core", "p30_host"]
    return {k: np.array(v) for k, v in zip(names, zip(*rows))}


def matched_contrast(d, key, rng, lo=94, hi=219, extra=None, nboot=300):
    """Écart CG4-like − Control4C à <R_ij> (et éventuellement log M) appariés, par repondération."""
    sel = (d["rij"] >= lo) & (d["rij"] <= hi)
    cg = sel & d["cg4"].astype(bool)
    bins = [np.linspace(np.log10(lo), np.log10(hi), 9)]
    cols = [np.log10(d["rij"])]
    if extra is not None:
        bins.append(np.linspace(12.5, 14.5, 9))
        cols.append(d[extra])
    def estimate(idx_cg, idx_all):
        hcg, _ = np.histogramdd(np.column_stack([c[idx_cg] for c in cols]), bins=bins)
        hall, _ = np.histogramdd(np.column_stack([c[idx_all] for c in cols]), bins=bins)
        cell_all = tuple(np.clip(np.digitize(c[idx_all], b) - 1, 0, len(b) - 2) for c, b in zip(cols, bins))
        with np.errstate(divide="ignore", invalid="ignore"):
            w = np.where(hall > 0, hcg / hall, 0)[cell_all]
        return d[key][idx_cg].mean() - np.average(d[key][idx_all], weights=w)
    idx_cg, idx_all = np.where(cg)[0], np.where(sel)[0]
    est = estimate(idx_cg, idx_all)
    hosts = np.unique(d["host"])
    boots = []
    for _ in range(nboot):
        pick = rng.choice(hosts, size=len(hosts))
        counts = np.bincount(pick, minlength=hosts.max() + 1)
        wv = counts[d["host"].astype(int)]
        ia = np.repeat(idx_all, wv[idx_all])
        ic = np.repeat(idx_cg, wv[idx_cg])
        if len(ic) > 5:
            boots.append(estimate(ic, ia))
    lo_, hi_ = np.percentile(boots, [2.5, 97.5])
    return est, lo_, hi_, len(idx_cg), len(idx_all)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hosts", type=int, default=20000)
    ap.add_argument("--views", type=int, default=4)
    ap.add_argument("--seed", type=int, default=20261130)
    args = ap.parse_args()
    scenarios = [("sphere", 35.0, 0.0), ("triaxial", 35.0, 0.3), ("prolate", 35.0, 0.3),
                 ("triaxial", None, 0.3)]
    keys = [("coslos", 1, "|cos θ| ligne de visée–grand axe du halo (0,5 = isotrope)"),
            ("qbgg", 1, "rapport d'axes projeté de la BGG"),
            ("sigv", 1, "σ_LOS gapper du quartet (km/s)"),
            ("r3d", 1, "<r_3D/r200c> des 3 satellites"),
            ("deproj", 1, "<r_3D>/<R_proj> des 3 satellites"),
            ("cosphi", 1, "<|cos φ|> satellites / grand axe 3D du halo"),
            ("psi", 1, "<ψ> satellites / grand axe projeté de la BGG (deg ; 45 = isotrope)"),
            ("pe_iso", 100, "fraction « E » (modèle radial seul), points"),
            ("pe_ani", 100, "fraction « E » (+ terme anisotrope d=0,3), points"),
            ("logm", 1, "log M200c de l'hôte")]
    values = ValueStore("claude_pilote_orientation_jouet", source=__file__)
    for shape, mis, dani in scenarios:
        scenario = shape if mis is not None else f"{shape}random"   # préfixe des clés
        rng = np.random.default_rng(args.seed)
        d = simulate(rng, args.hosts, args.views, shape, mis, dani)
        sel = (d["rij"] >= 94) & (d["rij"] <= 219)
        print(f"\n=== Hôtes « {shape} », désalignement BGG–halo {'aléatoire' if mis is None else str(mis) + '°'} ===")
        print(f"vues : {len(d['rij'])}, CG4-like : {d['cg4'].mean():.3%} ; dans 94–219 kpc : "
              f"{d['cg4'][sel].sum():.0f} CG4-like / {sel.sum()} Control4C "
              f"({d['cg4'][sel].mean():.2%}) ; isolement seul : {d['isolated'][sel].mean():.1%}")
        values.add_percent(f"{scenario}_cg4_fraction", d["cg4"].mean(), 1)
        values.add_count(f"{scenario}_window_cg4", int(d["cg4"][sel].sum()))
        values.add_count(f"{scenario}_window_control", int(sel.sum()))
        values.add_percent(f"{scenario}_window_isolated", d["isolated"][sel].mean(), 1)
        for key, scale, label in keys:
            for extra in (None, "logm"):
                est, lo, hi, ncg, nall = matched_contrast(d, key, rng, extra=extra)
                tag = "R_ij" if extra is None else "R_ij+M"
                print(f"  {label:62s} [{tag:6s}] CG4−4C = {scale * est:+7.3f} [{scale * lo:+7.3f} ; {scale * hi:+7.3f}]")
                decimals = 1 if key == "sigv" else 2 if scale == 100 else 3
                values.add_estimate(f"{scenario}_{key}_{'rij' if extra is None else 'rijm'}",
                                    est, lo, hi, decimals, scale=scale)
    values.write()


if __name__ == "__main__":
    main()
