"""Vérifications sur les données de l'article II (lecture seule), 30 novembre 2026.

A. Anticorrélation R_ij–σ_v des Control4C (papier I, r_S = −0,30) : géométrie, masse de l'hôte
   ou membres à grand |Δv| (interlopers) ?
B. Excès de paires proches de satellites dans les hôtes PC, par rapport à des angles de position
   randomisés à rayon BGG fixé : pureté d'un « compagnon proche » défini en projection.
C. Calibration du modèle jouet : masse et richesse des hôtes des CG4 non scindés et non isolés,
   contre les Control4C, à <R_ij> apparié.

Usage depuis la racine de CG_3 : python -m cg3 --only claude_verif_donnees_reelles
(ou python brainstorm/claude_tests/verif_donnees_reelles.py [--data data/paper2]).
Les valeurs citées dans l'article sont écrites dans paper/values/claude_verif_donnees_reelles.tex.
"""

import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import ValueStore

VALUES = ValueStore("claude_verif_donnees_reelles", source=__file__)
from scipy.integrate import quad
from scipy.stats import spearmanr

C_KMS, H0, OM = 299792.458, 67.8, 0.308
ZG = np.linspace(0.0, 0.1, 2001)
DAG = np.array([C_KMS / H0 * quad(lambda x: 1 / np.sqrt(OM * (1 + x) ** 3 + 1 - OM), 0, z)[0] / (1 + z)
                for z in ZG])
RNG = np.random.default_rng(20261130)


def da_kpc(z):
    return np.interp(z, ZG, DAG) * 1e3


def ang_sep(ra1, de1, ra2, de2):
    ra1, de1, ra2, de2 = map(np.deg2rad, (ra1, de1, ra2, de2))
    s = np.sin((de2 - de1) / 2) ** 2 + np.cos(de1) * np.cos(de2) * np.sin((ra2 - ra1) / 2) ** 2
    return 2 * np.arcsin(np.sqrt(s))


def gapper(v):
    v = np.sort(np.asarray(v, float))
    n = len(v)
    i = np.arange(1, n)
    return np.sqrt(np.pi) / (n * (n - 1)) * np.sum(i * (n - i) * np.diff(v))


def partial_spearman(x, y, z):
    """Corrélation de Spearman entre x et y à z fixé (rangs résiduels)."""
    rx, ry, rz = (pd.Series(a).rank().to_numpy() for a in (x, y, z))
    A = np.column_stack([np.ones_like(rz), rz])
    res = lambda r: r - A @ np.linalg.lstsq(A, r, rcond=None)[0]
    return spearmanr(res(rx), res(ry))


def quartet_table(gals):
    rows = []
    for gid, g in gals.groupby("Group"):
        if len(g) != 4:
            continue
        zbar = g.z.mean()
        th = [ang_sep(g.RA.iloc[i], g.Dec.iloc[i], g.RA.iloc[j], g.Dec.iloc[j]) for i, j in combinations(range(4), 2)]
        v = C_KMS * (g.z.to_numpy() - zbar) / (1 + zbar)
        rows.append((gid, np.median(th) * da_kpc(zbar), gapper(v), zbar))
    return pd.DataFrame(rows, columns=["Group", "rij", "sig4", "zq"]).set_index("Group")


def host_table(pc):
    rows = []
    for gid, g in pc.groupby("Group"):
        bgg = g.loc[g.rank_M.idxmin()]
        v = C_KMS * (g.z.to_numpy() - bgg.z) / (1 + bgg.z)
        rows.append((gid, len(g), gapper(v) if len(g) > 2 else np.nan, g.logM_180.iloc[0], bgg.z))
    return pd.DataFrame(rows, columns=["Group", "n_host", "sig_host", "logM180", "z_bgg"]).set_index("Group")


def part_a(c4, pc, hosts):
    print("\n=== A. Anticorrélation R_ij–σ_v des Control4C ===")
    q = quartet_table(c4).join(hosts)
    q = q[q.sig4 < 1500]  # quartets contaminés par l'aberrant de Lim 3688 (papier II, annexe C)
    # Dispersion de l'hôte SANS les quatre membres du quartet (évite la circularité), et richesse éligible.
    inq = set(c4.objid)
    extra = []
    for gid, g in pc[pc.Group.isin(q.index)].groupby("Group"):
        bgg = g.loc[g.rank_M.idxmin()]
        o = g[~g.objid.isin(inq)]
        v = C_KMS * (o.z.to_numpy() - bgg.z) / (1 + bgg.z)
        extra.append((gid, gapper(v) if len(o) >= 4 else np.nan, int((g.M_r <= bgg.M_r + 3).sum())))
    q = q.join(pd.DataFrame(extra, columns=["Group", "sig_ext", "n_elig"]).set_index("Group"))
    # Satellites à grand |Δv| relativement à la dispersion des autres membres de l'hôte.
    sat = c4[c4.rank_dist > 1].merge(q[["sig_ext", "z_bgg"]], left_on="Group", right_index=True)
    sat["dv"] = np.abs(C_KMS * (sat.z - sat.z_bgg) / (1 + sat.z_bgg))
    sat["flag"] = sat.dv > 2.7 * sat.sig_ext
    q["n_flag"] = sat.groupby("Group").flag.sum().reindex(q.index).fillna(0)
    keep = sat.sort_values("dv").groupby("Group").head(2)
    s3 = []
    for gid, g in c4[c4.Group.isin(q.index)].groupby("Group"):
        k = g[(g.rank_dist == 1) | g.objid.isin(keep.objid)]
        s3.append((gid, gapper(C_KMS * (k.z - k.z.mean()) / (1 + k.z.mean()))))
    q["sig3"] = pd.Series(dict(s3))
    lr, ls = np.log10(q.rij), np.log10(q.sig4)
    print(f"{len(q)} quartets ; Spearman(R_ij, σ4) = {spearmanr(lr, ls)[0]:+.3f} (papier I : −0,30)")
    VALUES.add_count("control_quartets", len(q))
    VALUES.add("spearman_rij_sig4", spearmanr(lr, ls)[0], 3, signed=True)
    e = q.sig_ext.notna()
    print(f"  {e.sum()} hôtes avec ≥ 4 membres hors quartet ; même corrélation sur ce sous-échantillon : "
          f"{spearmanr(lr[e], ls[e])[0]:+.3f}")
    VALUES.add_count("hosts_with_outer_members", int(e.sum()))
    VALUES.add("spearman_outer_subsample", spearmanr(lr[e], ls[e])[0], 3, signed=True)
    control_keys = {"sig_ext": "sighost", "n_elig": "nelig", "n_host": "nhost", "logM180": "logm", "zq": "z"}
    for name, col, sub in (("σ_hôte hors quartet", "sig_ext", e), ("N éligibles (3 mag)", "n_elig", q.index == q.index),
                           ("N_hôte (tous membres)", "n_host", q.index == q.index), ("log M180 (Lim)", "logM180", q.index == q.index),
                           ("z", "zq", q.index == q.index)):
        print(f"  Spearman(R_ij, {name:22s}) = {spearmanr(lr[sub], q[col][sub])[0]:+.3f} ; "
              f"partielle(R_ij, σ4 | {name}) = {partial_spearman(lr[sub], ls[sub], q[col][sub])[0]:+.3f}")
        VALUES.add(f"spearman_rij_{control_keys[col]}", spearmanr(lr[sub], q[col][sub])[0], 3, signed=True)
        VALUES.add(f"partial_given_{control_keys[col]}", partial_spearman(lr[sub], ls[sub], q[col][sub])[0], 3,
                   signed=True, note=f"partial Spearman(R_ij, sigma4 | {col})")
    ok = (q.n_flag == 0) & e
    print(f"  sans quartet ayant un satellite à |Δv| > 2,7 σ_hôte hors quartet ({ok.sum()} quartets) : "
          f"{spearmanr(lr[ok], ls[ok])[0]:+.3f}")
    VALUES.add_count("quartets_without_outlier", int(ok.sum()))
    VALUES.add("spearman_without_outlier", spearmanr(lr[ok], ls[ok])[0], 3, signed=True)
    VALUES.add("spearman_three_tracers", spearmanr(lr, np.log10(q.sig3 + 1))[0], 3, signed=True)
    VALUES.add("spearman_sigma_ratio", spearmanr(lr[e], ls[e] - np.log10(q.sig_ext[e]))[0], 3, signed=True)
    print(f"  σ à 3 traceurs (satellite le plus discordant retiré) : {spearmanr(lr, np.log10(q.sig3 + 1))[0]:+.3f}")
    print(f"  σ4 / σ_hôte hors quartet : {spearmanr(lr[e], ls[e] - np.log10(q.sig_ext[e]))[0]:+.3f}")
    terc = pd.qcut(q.rij, 3, labels=["petits", "moyens", "grands"])
    print("  par tiers de R_ij — fraction avec un satellite à > 2,7 σ_hôte :",
          q[e].groupby(terc[e], observed=True).n_flag.apply(lambda s: round((s > 0).mean(), 2)).to_dict(),
          "; σ_hôte hors quartet médian :", q.groupby(terc, observed=True).sig_ext.median().round(0).to_dict(),
          "; N éligibles médian :", q.groupby(terc, observed=True).n_elig.median().to_dict())
    return q


def part_b(pc, nrand=300):
    print("\n=== B. Excès de paires proches de satellites (hôtes PC) ===")
    rows = []
    for gid, g in pc.groupby("Group"):
        bgg = g.loc[g.rank_M.idxmin()]
        el = g[(g.M_r <= bgg.M_r + 3) & (g.index != bgg.name)].copy()
        if len(el) < 2:
            continue
        d = da_kpc(bgg.z)
        el["x"] = np.deg2rad((el.RA - bgg.RA) * np.cos(np.deg2rad(bgg.Dec))) * d
        el["y"] = np.deg2rad(el.Dec - bgg.Dec) * d
        el["da"] = d
        el["v"] = C_KMS * (el.z - bgg.z) / (1 + bgg.z)
        rows.append(el)
    s = pd.concat(rows).reset_index(drop=True)
    x0, y0 = s.x.to_numpy(), s.y.to_numpy()
    R, phi = np.hypot(x0, y0), np.arctan2(y0, x0)
    # Grand axe de chaque hôte : moments d'ordre 2 des satellites éligibles autour de la BGG.
    axis = np.zeros(len(s))
    I, J = [], []
    for gid, idx in s.groupby("Group").indices.items():
        m = np.array([[np.sum(x0[idx] ** 2), np.sum(x0[idx] * y0[idx])],
                      [np.sum(x0[idx] * y0[idx]), np.sum(y0[idx] ** 2)]])
        w, vec = np.linalg.eigh(m)
        axis[idx] = np.arctan2(vec[1, 1], vec[0, 1])
        a, b = np.triu_indices(len(idx), 1)
        I.append(idx[a])
        J.append(idx[b])
    I, J = np.concatenate(I), np.concatenate(J)
    da = s.da.to_numpy()[I]
    dv = np.abs(s.v.to_numpy()[I] - s.v.to_numpy()[J])
    psi = np.abs((phi - axis + np.pi / 2) % np.pi - np.pi / 2)
    bins = np.array([20, 50, 100, 200, 400])

    def counts(ang, mask):
        x, y = R * np.cos(ang), R * np.sin(ang)
        rp = np.hypot(x[I] - x[J], y[I] - y[J])
        sel = mask & (rp / da * 206265 >= 55)
        return np.histogram(rp[sel], bins)[0], rp, sel

    for sample, label, mask in (("all", "tous les satellites éligibles", np.ones(len(I), bool)),
                                ("inner", "paires dont les deux satellites sont à R < 300 kpc", (R[I] < 300) & (R[J] < 300))):
        obs, rp, sel = counts(phi, mask)
        nulls = {"angles isotropes": [], "angles tirés de la distribution empilée de ψ": []}
        for _ in range(nrand):
            nulls["angles isotropes"].append(counts(RNG.uniform(-np.pi, np.pi, len(s)), mask)[0])
            ang = axis + RNG.choice([1, -1], len(s)) * RNG.choice(psi, len(s)) + RNG.choice([0, np.pi], len(s))
            nulls["angles tirés de la distribution empilée de ψ"].append(counts(ang, mask)[0])
        print(f"  {label} ({mask.sum()} paires, θ ≥ 55″) :")
        VALUES.add_count(f"pairs_{sample}", int(mask.sum()))
        for i, observed in enumerate(obs):
            VALUES.add_count(f"pairs_{sample}_observed_bin{i + 1}", int(observed))
        for k, v in nulls.items():
            v = np.array(v)
            txt = " ; ".join(f"{bins[i]}–{bins[i + 1]} kpc : {obs[i]} obs. / {v[:, i].mean():.0f}±{v[:, i].std():.0f}"
                             f" → excès {1 - v[:, i].mean() / obs[i]:+.0%}" for i in range(len(obs)))
            print(f"    {k:45s} {txt}")
            null = "iso" if k == "angles isotropes" else "psi"
            for i in range(len(obs)):
                VALUES.add_percent(f"pairs_{sample}_{null}_excess_bin{i + 1}", 1 - v[:, i].mean() / obs[i], signed=True)
        close, wide = sel & (rp < 100), sel & (rp >= 200)
        print(f"    |Δv| médian des paires observées : < 100 kpc {np.median(dv[close]):.0f} km/s ({close.sum()}) ; "
              f"≥ 200 kpc {np.median(dv[wide]):.0f} km/s ({wide.sum()})")
        VALUES.add(f"pairs_{sample}_dv_close", np.median(dv[close]), 0, note="km/s, R_p < 100 kpc")
        VALUES.add(f"pairs_{sample}_dv_wide", np.median(dv[wide]), 0, note="km/s, R_p >= 200 kpc")


def part_c(cg, cgg, pc, c4q, hosts, nboot=2000):
    print("\n=== C. Hôtes des CG4 non scindés et non isolés contre Control4C, à <R_ij> apparié ===")
    keep = cgg.loc[cgg.Class.isin(["Predom", "Embedded"]), "Group"]
    cq = quartet_table(cg[cg.Group.isin(keep)])
    bgg = cg[cg.Group.isin(keep) & (cg.rank_dist == 1)][["Group", "objid"]]
    host_of = bgg.merge(pc[["objid", "Group"]], on="objid", suffixes=("", "_pc")).set_index("Group").Group_pc
    cq = cq.join(host_of.rename("host")).dropna(subset=["host"])
    cq["host"] = cq.host.astype(int)
    cq = cq.join(hosts, on="host")
    ctrl = c4q.copy()
    lo, hi = 94, 219
    a = cq[(cq.rij >= lo) & (cq.rij <= hi)]
    b = ctrl[(ctrl.rij >= lo) & (ctrl.rij <= hi)]
    edges = np.linspace(np.log10(lo), np.log10(hi), 6)
    ha = np.histogram(np.log10(a.rij), edges)[0]
    hb = np.histogram(np.log10(b.rij), edges)[0]
    w = (ha / np.maximum(hb, 1))[np.clip(np.digitize(np.log10(b.rij), edges) - 1, 0, len(edges) - 2)]
    print(f"  {len(a)} CG4 et {len(b)} Control4C dans {lo}–{hi} kpc (CG4 BGG hôte : {len(cq)} / {len(keep)})")
    VALUES.add_count("hostmatch_cg4", len(a))
    VALUES.add_count("hostmatch_control", len(b))
    for col, f in (("logM180", lambda s: s), ("n_host", np.log10), ("sig_host", np.log10)):
        diff = f(a[col]).mean() - np.average(f(b[col]), weights=w)
        boots = []
        for _ in range(nboot):
            ia = RNG.integers(len(a), size=len(a))
            ib = RNG.integers(len(b), size=len(b))
            boots.append(f(a[col].iloc[ia]).mean() - np.average(f(b[col].iloc[ib]), weights=w[ib]))
        lo_, hi_ = np.percentile(boots, [2.5, 97.5])
        unit = "dex" if col != "logM180" else "dex (log M180)"
        print(f"  Δ {col:9s} CG4 − Control4C à R_ij apparié : {diff:+.3f} [{lo_:+.3f} ; {hi_:+.3f}] {unit}")
        VALUES.add_estimate(f"host_delta_{col.lower().replace('_', '')}", diff, lo_, hi_, 3, note=unit)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", type=Path, default=paths.PAPER2_DATA)
    args = ap.parse_args()
    rd = lambda f: pd.read_csv(args.data / f, dtype={"objid": str})
    pc, c4, cg, cgg = rd("PC_Gals.csv"), rd("Control4C_Gals.csv"), rd("CG4_Gals.csv"), rd("CG4_Groups.csv")
    hosts = host_table(pc)
    c4q = part_a(c4, pc, hosts)
    part_c(cg, cgg, pc, c4q, hosts)
    part_b(pc)
    VALUES.write()


if __name__ == "__main__":
    main()
