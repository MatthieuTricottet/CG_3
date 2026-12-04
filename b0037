"""Test de sensibilité du modèle jouet de Claude à la dispersion de concentration σ_{log c}.

Complément à claude_tests/pilote_orientation_jouet.py (30 novembre 2026).
Question (Gemini §1.B) : dans un halo NFW triaxial avec dispersion réaliste de la
concentration des satellites (σ_{log c} = 0,15 ou 0,25 dex à M200c fixée), le critère
d'isolement de Hickson (3 θ_G) sélectionne-t-il des hôtes PLUS ou MOINS concentrés à
<R_ij> (et M200c, N_elig) appariés ? Et quel biais géométrique / d'assemblage cela
induit-il sur Δf_E, Δ|cos θ|, Δlog M200c et Δ(r_3D/r_200c) ?

Dépendances : numpy (importe les fonctions géométriques de claude_tests) et cg3 pour l'écriture des valeurs.
Usage depuis la racine de CG_3 : python -m cg3 --all --only gemini_test_concentration_jouet (≈ 4 min).
Les valeurs citées dans l'article sont écrites dans paper/values/gemini_test_concentration_jouet.tex.
"""

import argparse
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

from cg3.latex_values import ValueStore

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "claude_tests"))
from pilote_orientation_jouet import (
    G,
    LOGIT_A,
    LOGIT_B,
    LOGIT_C,
    RHO_C,
    SIGMA_MIN,
    basis,
    enclosing_circle,
    gapper,
    random_rotation,
)


def nfw_sample_fast(rng, n, c, rmax):
    """Échantillonnage rapide de rayons NFW (en r200c) par table de 512 points."""
    grid = np.linspace(1e-4, rmax, 512)
    cx = c * grid
    m = np.log1p(cx) - cx / (1.0 + cx)
    cdf = m / m[-1]
    return np.interp(rng.random(n), cdf, grid)


def simulate_with_cscatter(
    rng,
    n_hosts,
    n_views,
    shape="triaxial",
    misalign=35.0,
    sigma_logc=0.0,
    gamma_ab=1.0,
    broad_richness=False,
    lam=3.0,
    cgal0=0.8,
    rmax=1.6,
    sigma_bg=1.5,
    valpha=0.4,
):
    rows = []
    logc0 = np.log10(cgal0)
    for h in range(n_hosts):
        logm = np.clip(rng.normal(13.15, 0.30), 12.5, 14.5)
        m200 = 10.0 ** logm
        r200 = (3.0 * m200 / (4.0 * np.pi * 200.0 * RHO_C)) ** (1.0 / 3.0) * 1e3  # kpc
        sig = 0.6 * np.sqrt(G * m200 / (r200 / 1e3))

        # Dispersion de concentration log-normale à masse fixée (et faible anticorrélation masse-c, -0.10 dex/dex)
        if sigma_logc > 0.0:
            logc = np.clip(rng.normal(logc0 - 0.10 * (logm - 13.15), sigma_logc), np.log10(0.15), np.log10(5.0))
        else:
            logc = logc0
        cgal = 10.0 ** logc

        # Richesse éligible : baseline Claude ou dispersion réaliste (log-normale sur λ)
        mean_lam = lam * (m200 / 10.0 ** 13.15) ** 0.9
        if broad_richness:
            # Dispersion multiplicative de richesse à masse fixée (reproduit médianes 5–9 de verif_donnees_reelles)
            eff_lam = mean_lam * np.exp(rng.normal(0.0, 0.55) - 0.5 * 0.55 ** 2)
            nsat = 3 + rng.poisson(eff_lam)
        else:
            nsat = 3 + rng.poisson(mean_lam)

        if shape == "sphere":
            ax = np.ones(3)
        elif shape == "triaxial":
            ba = rng.uniform(0.6, 0.9)
            ax = np.array([1.0, ba, ba * rng.uniform(0.6, 0.85)])
        else:
            q = rng.uniform(0.35, 0.55)
            ax = np.array([1.0, q, q])
        ax = ax / np.prod(ax) ** (1.0 / 3.0)

        mrad = nfw_sample_fast(rng, nsat, cgal, rmax)
        u = rng.normal(size=(nsat, 3))
        u /= np.linalg.norm(u, axis=1)[:, None]
        pos = mrad[:, None] * u * ax[None, :] * r200
        vel = rng.normal(size=(nsat, 3)) * sig * (ax / np.sqrt(np.mean(ax ** 2))) ** valpha

        lbgg = 10.0 ** (10.596 + rng.exponential(0.2))
        lsat = lbgg / 15.85 * (1.0 - rng.random(nsat) * (1.0 - (0.95 * 15.85) ** -0.2)) ** (-1.0 / 0.2)
        r3d = np.linalg.norm(pos, axis=1) / r200
        logit_iso = LOGIT_A + LOGIT_B * np.log10(np.maximum(r3d, 1e-3)) + LOGIT_C * (logm - 13.15)
        pe_iso = 1.0 / (1.0 + np.exp(-logit_iso))
        # Modèle avec biais d'assemblage : halos plus concentrés (formés plus tôt) ont plus de E
        # gamma_ab = 1.0 => +0,25 dex de concentration ajoute +0,25 au logit (~+5 à +6 pts sur f_E)
        pe_ab = 1.0 / (1.0 + np.exp(-(logit_iso + gamma_ab * (logc - logc0))))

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
            nbg = rng.poisson(sigma_bg * np.pi * (3.0 * r200 / 1e3) ** 2)
            rbg = 3.0 * r200 * np.sqrt(rng.random(nbg))
            tbg = rng.uniform(0.0, 2.0 * np.pi, nbg)
            pbg = np.column_stack([rbg * np.cos(tbg), rbg * np.sin(tbg)])
            pall = np.vstack([p[others], pbg]) if (len(others) or nbg) else np.empty((0, 2))
            dothers = np.linalg.norm(pall - centre, axis=1) if len(pall) else np.array([np.inf])
            lq = lbgg + lsat[near].sum()
            compact = lq / (np.pi * (rg * 1e3) ** 2) >= SIGMA_MIN
            population = np.all(dothers > rg)
            isolated = np.all(dothers > 3.0 * rg)
            theta_ratio = float(dothers.min() / rg) if rg > 0 else np.inf
            rows.append((
                h,
                logm,
                nsat + 1,  # N_elig incluant la BGG (comme dans verif_donnees_reelles)
                np.log10(nsat + 1),
                logc,
                rij,
                abs(nvec[0]),
                gapper(np.concatenate([[0.0], vlos[near]])),
                r3d[near].mean(),
                (r3d[near] * r200).mean() / rp[near].mean(),
                pe_iso[near].mean(),
                pe_ab[near].mean(),
                compact and population and isolated,
                compact,
                isolated,
                theta_ratio,
            ))

    names = [
        "host", "logm", "nelig", "logn", "logc", "rij", "coslos", "sigv",
        "r3d", "deproj", "pe_iso", "pe_ab", "cg4", "compact", "isolated", "theta_ratio",
    ]
    return {k: np.array(v) for k, v in zip(names, zip(*rows))}


def matched_contrast_multi(d, key, rng, extras=(), lo=94, hi=219, nboot=250):
    """Contraste CG4-like − Control4C par repondération sur <R_ij> et covariables extras."""
    sel = (d["rij"] >= lo) & (d["rij"] <= hi)
    cg = sel & d["cg4"].astype(bool)
    cols = [np.log10(d["rij"])]
    bins = [np.linspace(np.log10(lo), np.log10(hi), 7 if len(extras) >= 2 else 9)]
    for ex in extras:
        cols.append(d[ex])
        if ex == "logm":
            bins.append(np.linspace(12.5, 14.5, 6 if len(extras) >= 2 else 9))
        elif ex == "logn":
            q = np.quantile(d["logn"][sel], np.linspace(0, 1, 6 if len(extras) >= 2 else 8))
            q[0] -= 1e-6
            q[-1] += 1e-6
            bins.append(np.unique(q))
        else:
            q = np.quantile(d[ex][sel], np.linspace(0, 1, 7))
            q[0] -= 1e-6
            q[-1] += 1e-6
            bins.append(np.unique(q))

    def estimate(idx_cg, idx_all):
        hcg, _ = np.histogramdd(np.column_stack([c[idx_cg] for c in cols]), bins=bins)
        hall, _ = np.histogramdd(np.column_stack([c[idx_all] for c in cols]), bins=bins)
        cell_all = tuple(np.clip(np.digitize(c[idx_all], b) - 1, 0, len(b) - 2) for c, b in zip(cols, bins))
        with np.errstate(divide="ignore", invalid="ignore"):
            w = np.where(hall > 0, hcg / hall, 0.0)[cell_all]
        if w.sum() <= 0:
            return np.nan
        return d[key][idx_cg].mean() - np.average(d[key][idx_all], weights=w)

    idx_cg, idx_all = np.where(cg)[0], np.where(sel)[0]
    est = estimate(idx_cg, idx_all)
    hosts = np.unique(d["host"]).astype(int)
    max_h = hosts.max()
    boots = []
    for _ in range(nboot):
        pick = rng.choice(hosts, size=len(hosts))
        counts = np.bincount(pick, minlength=max_h + 1)
        wv = counts[d["host"].astype(int)]
        ia = np.repeat(idx_all, wv[idx_all])
        ic = np.repeat(idx_cg, wv[idx_cg])
        if len(ic) > 5:
            val = estimate(ic, ia)
            if np.isfinite(val):
                boots.append(val)
    lo_, hi_ = np.percentile(boots, [2.5, 97.5])
    return est, lo_, hi_, len(idx_cg), len(idx_all)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hosts", type=int, default=15000)
    ap.add_argument("--views", type=int, default=4)
    ap.add_argument("--seed", type=int, default=20261130)
    args = ap.parse_args()

    values = ValueStore("gemini_test_concentration_jouet", source=__file__)
    scenarios = [
        ("triaxial, σ_logc = 0.00 (baseline Claude)", 0.00, False),
        ("triaxial, σ_logc = 0.15 dex (dispersion halo DM)", 0.15, False),
        ("triaxial, σ_logc = 0.25 dex (dispersion satellites)", 0.25, False),
        ("triaxial, σ_logc = 0.25 dex + richesse large", 0.25, True),
    ]
    # Préfixes des clés de valeurs, un par scénario, et suffixes des appariements
    scenario_keys = dict(zip((title for title, _, _ in scenarios), ("conc0", "conc15", "conc25", "conc25broad")))
    matching_keys = {"R_ij": "rij", "R_ij+M": "rijm", "R_ij+N": "rijn", "R_ij+M+N": "rijmn"}
    keys = [
        ("logc", 1.0, "Δ log10 c_gal (concentration du halo)"),
        ("logm", 1.0, "Δ log10 M200c de l'hôte"),
        ("logn", 1.0, "Δ log10 N_elig de l'hôte"),
        ("coslos", 1.0, "Δ |cos θ| visée–grand axe"),
        ("r3d", 1.0, "Δ <r_3D/r200c> des 3 satellites"),
        ("deproj", 1.0, "Δ <r_3D>/<R_proj> des 3 satellites"),
        ("pe_iso", 100.0, "Δ f_E radial+masse seul (points)"),
        ("pe_ab", 100.0, "Δ f_E + biais d'assemblage γ_c=1 (points)"),
    ]
    matchings = [
        ("R_ij", ()),
        ("R_ij+M", ("logm",)),
        ("R_ij+N", ("logn",)),
        ("R_ij+M+N", ("logm", "logn")),
    ]

    for title, sigc, broad in scenarios:
        rng = np.random.default_rng(args.seed)
        d = simulate_with_cscatter(rng, args.hosts, args.views, shape="triaxial", sigma_logc=sigc, broad_richness=broad)
        sel = (d["rij"] >= 94) & (d["rij"] <= 219)
        q_rij = np.quantile(d["rij"], [0.25, 0.50, 0.75])
        print(f"\n=== {title} ===")
        print(
            f"vues={len(d['rij'])}, CG4-like={d['cg4'].mean():.2%}, quartiles R_ij={np.round(q_rij, 0)} kpc ; "
            f"dans 94–219 kpc : {d['cg4'][sel].sum():.0f} CG4 / {sel.sum()} 4C ({d['cg4'][sel].mean():.2%}) ; "
            f"isolement seul={d['isolated'][sel].mean():.1%}"
        )
        # Corrélation Spearman R_ij - sigv dans le modèle
        r_rij = np.argsort(np.argsort(d["rij"]))
        r_sig = np.argsort(np.argsort(d["sigv"]))
        r_nel = np.argsort(np.argsort(d["nelig"]))
        rho_rs = np.corrcoef(r_rij, r_sig)[0, 1]
        rho_rn = np.corrcoef(r_rij, r_nel)[0, 1]
        print(f"Spearman(R_ij, σ_v)={rho_rs:+.3f}, Spearman(R_ij, N_elig)={rho_rn:+.3f}")
        scenario = scenario_keys[title]
        values.add_percent(f"{scenario}_cg4_fraction", d["cg4"].mean(), 2)
        values.add_count(f"{scenario}_window_cg4", int(d["cg4"][sel].sum()))
        values.add_count(f"{scenario}_window_control", int(sel.sum()))
        values.add(f"{scenario}_spearman_rij_sigv", rho_rs, 3, signed=True)
        values.add(f"{scenario}_spearman_rij_nelig", rho_rn, 3, signed=True)

        for key, scale, label in keys:
            parts = []
            for tag, ex in matchings:
                est, lo, hi, _, _ = matched_contrast_multi(d, key, rng, extras=ex)
                parts.append(f"[{tag:8s}] {scale * est:+6.3f} [{scale * lo:+6.3f};{scale * hi:+6.3f}]")
                values.add_estimate(f"{scenario}_{key}_{matching_keys[tag]}", est, lo, hi,
                                    2 if scale == 100 else 3, scale=scale)
            print(f"  {label:42s} " + " | ".join(parts))
    values.write()


if __name__ == "__main__":
    main()
