"""Vérifications empiriques de Gemini sur les données gelées de l'article II (lecture seule).

30 novembre 2026 — Complément à la contribution Gemini dans brainstorm.md.
Utilise uniquement numpy + pandas (exécutable avec /usr/bin/python3 dans le sandbox).

Tests :
  A. Hôtes des CG4 vs Control4C à <R_ij> (et N_elig) appariés : N_elig, logM180,
     gap de magnitude Δm_12 (hôte et quartet), FracLumBGG, concentration radiale
     des satellites de l'hôte (R_med / r200c).
  B. Plan continu (<R_ij>, θ_N / θ_G), paradoxe de l'isolement (Annexe C) après
     contrôle de N_elig, et bilan du régime serré < 94 kpc (11 CG4 + Control4C).
  C. Audit de simard2011_subset.csv (Table 3 single-Sérsic, absence de B/T) et
     contraste des traceurs structuraux déjà présents (n_g, PpS < 0,32, R90/R50, e)
     pour tous les satellites et pour les satellites E / éteints.
  D. Horloges de populations stellaires (D_n4000, Hδ_A, excès Hδ_A à D_n4000 fixé,
     fraction post-starburst) via galspecindx_dr12.csv + galspecline_dr16.csv.
  E. Les 16 splits comme étalon de projection (propriétés optiques dans SDSS_withAGN)
     et empreinte exacte (RA, Dec, z) pour AllWISE, Legacy Surveys/GZ DESI,
     FASHI DR2 et ALFALFA.

Usage depuis la racine de CG_3 : python -m cg3 --only gemini_verif_donnees_gemini
(ou python brainstorm/gemini_tests/verif_donnees_gemini.py [--data data/paper2]).
Les valeurs citées dans l'article sont écrites dans paper/values/gemini_verif_donnees_gemini.tex,
seulement par main() : plusieurs scripts importent ce module pour ses fonctions.
"""

import argparse
import pickle
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import ValueStore

C_KMS, H0, OM = 299792.458, 67.8, 0.308
RNG = np.random.default_rng(20261130)

# Grille de distance de diamètre angulaire (intégration trapézoïdale sans scipy)
_ZG = np.linspace(0.0, 0.1, 4001)
_INV_E = 1.0 / np.sqrt(OM * (1.0 + _ZG) ** 3 + (1.0 - OM))
_CUM = np.zeros_like(_ZG)
_CUM[1:] = np.cumsum(0.5 * (_INV_E[:-1] + _INV_E[1:]) * np.diff(_ZG))
_DAG = (C_KMS / H0) * _CUM / (1.0 + _ZG)  # Mpc


def da_kpc(z):
    return np.interp(z, _ZG, _DAG) * 1e3


def ang_sep_rad(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = map(np.deg2rad, (ra1, de1, ra2, de2))
    s = np.sin((d2 - d1) / 2.0) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2.0) ** 2
    return 2.0 * np.arcsin(np.sqrt(np.clip(s, 0.0, 1.0)))


def gapper(v):
    v = np.sort(np.asarray(v, float))
    n = len(v)
    if n < 2:
        return np.nan
    i = np.arange(1, n)
    return np.sqrt(np.pi) / (n * (n - 1)) * np.sum(i * (n - i) * np.diff(v))


def spearman_np(x, y):
    m = np.isfinite(x) & np.isfinite(y)
    if m.sum() < 4:
        return np.nan
    rx = pd.Series(x[m]).rank().to_numpy()
    ry = pd.Series(y[m]).rank().to_numpy()
    return float(np.corrcoef(rx, ry)[0, 1])


def partial_spearman_np(x, y, z_cols):
    cols = [np.asarray(x, float), np.asarray(y, float)] + [np.asarray(c, float) for c in z_cols]
    m = np.all([np.isfinite(c) for c in cols], axis=0)
    if m.sum() < 6:
        return np.nan
    rx = pd.Series(cols[0][m]).rank().to_numpy()
    ry = pd.Series(cols[1][m]).rank().to_numpy()
    Z = np.column_stack([np.ones(m.sum())] + [pd.Series(c[m]).rank().to_numpy() for c in cols[2:]])
    bx = np.linalg.lstsq(Z, rx, rcond=None)[0]
    by = np.linalg.lstsq(Z, ry, rcond=None)[0]
    return float(np.corrcoef(rx - Z @ bx, ry - Z @ by)[0, 1])


def enclosing_circle_2d(p):
    """Plus petit cercle englobant 4 points 2D (arcsec ou kpc)."""
    best_c, best_r = None, np.inf
    for i, j in combinations(range(4), 2):
        c = 0.5 * (p[i] + p[j])
        r = np.linalg.norm(p[i] - c)
        if r < best_r and np.all(np.linalg.norm(p - c, axis=1) <= r * (1.0 + 1e-9)):
            best_c, best_r = c, r
    for i, j, k in combinations(range(4), 3):
        a, b, cc = p[i], p[j], p[k]
        d = 2.0 * (a[0] * (b[1] - cc[1]) + b[0] * (cc[1] - a[1]) + cc[0] * (a[1] - b[1]))
        if abs(d) < 1e-12:
            continue
        ux = ((a @ a) * (b[1] - cc[1]) + (b @ b) * (cc[1] - a[1]) + (cc @ cc) * (a[1] - b[1])) / d
        uy = ((a @ a) * (cc[0] - b[0]) + (b @ b) * (a[0] - cc[0]) + (cc @ cc) * (b[0] - a[0])) / d
        c = np.array([ux, uy])
        r = np.linalg.norm(a - c)
        if r < best_r and np.all(np.linalg.norm(p - c, axis=1) <= r * (1.0 + 1e-9)):
            best_c, best_r = c, r
    return best_c, best_r


def build_quartet_geometry(gals):
    """Calcule <R_ij>, σ_4, z_q, θ_G (arcsec), centre (RA_c, Dec_c), M_r_bgg, Δm_12."""
    rows = []
    for gid, g in gals.groupby("Group"):
        if len(g) != 4:
            continue
        zbar = float(g["z"].mean())
        da = da_kpc(zbar)
        ra = g["RA"].to_numpy(float)
        dec = g["Dec"].to_numpy(float)
        th = [ang_sep_rad(ra[i], dec[i], ra[j], dec[j]) for i, j in combinations(range(4), 2)]
        rij = float(np.median(th) * da)
        v = C_KMS * (g["z"].to_numpy(float) - zbar) / (1.0 + zbar)
        sig4 = gapper(v)
        # Plan tangent centré sur la moyenne du quartet (en arcsec)
        ra0, dec0 = ra.mean(), dec.mean()
        cosd = np.cos(np.deg2rad(dec0))
        xy = np.column_stack([(ra - ra0) * cosd * 3600.0, (dec - dec0) * 3600.0])
        cxy, rg_arcsec = enclosing_circle_2d(xy)
        ra_c = ra0 + cxy[0] / (3600.0 * cosd)
        dec_c = dec0 + cxy[1] / 3600.0
        mr_sorted = np.sort(g["M_r"].to_numpy(float))
        dm12_q = float(mr_sorted[1] - mr_sorted[0])
        dm14_q = float(mr_sorted[3] - mr_sorted[0])
        rows.append((gid, rij, sig4, zbar, rg_arcsec, rg_arcsec * da / 206264.8, ra_c, dec_c, mr_sorted[0], dm12_q, dm14_q))
    cols = ["Group", "rij", "sig4", "zq", "theta_G_arcsec", "R_G_kpc", "RA_c", "Dec_c", "M_r_q1", "dm12_q", "dm14_q"]
    return pd.DataFrame(rows, columns=cols).set_index("Group")


def build_host_properties(pc, pcg):
    """Propriétés de chaque hôte Lim (PC_Gals + PC_Groups) incluant concentration radiale."""
    r200_map = pcg.set_index("Group")["r_200_kpc"].to_dict()
    flum_map = pcg.set_index("Group")["FracLumBGG"].to_dict()
    rows = []
    for gid, g in pc.groupby("Group"):
        bgg = g.loc[g["rank_M"].idxmin()]
        elig = g[g["M_r"] <= bgg["M_r"] + 3.0]
        elig_sat = elig[elig.index != bgg.name]
        n_host = len(g)
        n_elig = len(elig)
        mr_sorted = np.sort(g["M_r"].to_numpy(float))
        dm12_host = float(mr_sorted[1] - mr_sorted[0]) if len(mr_sorted) >= 2 else np.nan
        r200 = float(r200_map.get(gid, np.nan))
        da = da_kpc(float(bgg["z"]))
        if len(elig_sat) > 0 and np.isfinite(r200) and r200 > 0:
            th = ang_sep_rad(bgg["RA"], bgg["Dec"], elig_sat["RA"].to_numpy(float), elig_sat["Dec"].to_numpy(float))
            rp_kpc = th * da
            rp_sorted = np.sort(rp_kpc)
            rmed_all = float(np.median(rp_kpc) / r200)
            rmed_outer = float(np.median(rp_sorted[3:]) / r200) if len(rp_sorted) > 3 else np.nan
            r4_kpc = float(rp_sorted[3]) if len(rp_sorted) > 3 else np.nan  # 4e satellite le plus proche de la BGG
            r3_kpc = float(rp_sorted[2]) if len(rp_sorted) >= 3 else np.nan
            gap_r4_r3 = r4_kpc / r3_kpc if (np.isfinite(r4_kpc) and np.isfinite(r3_kpc) and r3_kpc > 0) else np.nan
        else:
            rmed_all = rmed_outer = r4_kpc = r3_kpc = gap_r4_r3 = np.nan
        rows.append((
            gid, n_host, n_elig, float(g["logM_180"].iloc[0]), r200,
            dm12_host, float(flum_map.get(gid, np.nan)),
            rmed_all, rmed_outer, gap_r4_r3,
        ))
    cols = [
        "host", "n_host", "n_elig", "logM180", "r200_kpc",
        "dm12_host", "FracLumBGG_host", "rmed_all_r200", "rmed_outer_r200", "gap_r4_r3",
    ]
    return pd.DataFrame(rows, columns=cols).set_index("host")


def compute_isolation_ratio(q_df, gals_df, lim_ra, lim_dec, lim_z, lim_logL, lim_objid):
    """Calcule θ_N / θ_G dans SDSS(L) galaxy.dat (critère Hickson + |Δv| <= 1000 km/s).

    Utilise log(L [Lsun/h^2]) de Lim : Δm <= 3 mag <=> log L >= log L_q1 - 1,2.
    Retourne aussi θ_N / θ_G sans coupure en vitesse (isolement photométrique pur dans Lim).
    """
    # Map objid -> logL dans Lim
    obj_to_logL = dict(zip(lim_objid, lim_logL))
    ratios_dv = {}
    ratios_phot = {}
    n_annulus_dv = {}

    for gid, row in q_df.iterrows():
        g = gals_df[gals_df["Group"] == gid]
        q_objs = set(g["objid"].astype(str))
        # Luminosité du membre le plus brillant dans Lim
        q_logLs = [obj_to_logL[o] for o in q_objs if o in obj_to_logL]
        if len(q_logLs) == 0:
            ratios_dv[gid] = np.nan
            ratios_phot[gid] = np.nan
            n_annulus_dv[gid] = np.nan
            continue
        logL_cut = max(q_logLs) - 1.2  # 3 magnitudes
        zq = row["zq"]
        ra_c, dec_c = row["RA_c"], row["Dec_c"]
        th_G_deg = row["theta_G_arcsec"] / 3600.0
        # Pré-filtre rapide en boîte angulaire (max 15 * theta_G ou 1.5 deg)
        box = max(12.0 * th_G_deg, 1.0)
        cosd = np.cos(np.deg2rad(dec_c))
        cand = (
            (np.abs(lim_dec - dec_c) <= box)
            & (np.abs(lim_ra - ra_c) * cosd <= box)
            & (lim_logL >= logL_cut)
        )
        idx = np.where(cand)[0]
        # Exclure les 4 membres du quartet
        keep = [i for i in idx if lim_objid[i] not in q_objs]
        if len(keep) == 0:
            ratios_dv[gid] = np.inf
            ratios_phot[gid] = np.inf
            n_annulus_dv[gid] = 0
            continue
        keep = np.array(keep)
        sep_arcsec = ang_sep_rad(ra_c, dec_c, lim_ra[keep], lim_dec[keep]) * 206264.8
        dv = np.abs(C_KMS * (lim_z[keep] - zq) / (1.0 + zq))
        # Photométrique (dans le catalogue spectro Lim complet)
        ratios_phot[gid] = float(sep_arcsec.min() / row["theta_G_arcsec"])
        # Avec concordance en vitesse |Δv| <= 1000 km/s
        m_dv = dv <= 1000.0
        if m_dv.any():
            ratios_dv[gid] = float(sep_arcsec[m_dv].min() / row["theta_G_arcsec"])
            n_annulus_dv[gid] = int(((sep_arcsec[m_dv] > row["theta_G_arcsec"]) & (sep_arcsec[m_dv] <= 3.0 * row["theta_G_arcsec"])).sum())
        else:
            ratios_dv[gid] = np.inf
            n_annulus_dv[gid] = 0

    return pd.DataFrame({
        "theta_ratio_dv": pd.Series(ratios_dv),
        "theta_ratio_phot": pd.Series(ratios_phot),
        "n_annulus_dv": pd.Series(n_annulus_dv),
    })


def matched_diff_group(df_a, df_b, col, match_cols=("rij",), nbins=5, nboot=2000, transform=None):
    """Différence moyenne pondérée (df_a - df_b) à covariables appariées, bootstrap par groupe."""
    a = df_a.dropna(subset=[col, *match_cols]).copy()
    b = df_b.dropna(subset=[col, *match_cols]).copy()
    if len(a) < 5 or len(b) < 10:
        return np.nan, np.nan, np.nan, len(a), len(b)

    f = (lambda x: x) if transform is None else transform
    ya = f(a[col].to_numpy(float))
    yb = f(b[col].to_numpy(float))

    edges = []
    ca, cb = [], []
    for mc in match_cols:
        va = np.log10(a[mc].to_numpy(float)) if mc in ("rij", "n_elig", "n_host") else a[mc].to_numpy(float)
        vb = np.log10(b[mc].to_numpy(float)) if mc in ("rij", "n_elig", "n_host") else b[mc].to_numpy(float)
        nb = nbins if len(match_cols) == 1 else 4
        q = np.quantile(va, np.linspace(0.0, 1.0, nb + 1))
        q[0] -= 1e-6
        q[-1] += 1e-6
        edges.append(np.unique(q))
        ca.append(va)
        cb.append(vb)

    ha, _ = np.histogramdd(np.column_stack(ca), bins=edges)
    hb, _ = np.histogramdd(np.column_stack(cb), bins=edges)
    cell_a = tuple(np.clip(np.digitize(v, e) - 1, 0, len(e) - 2) for v, e in zip(ca, edges))
    cell_b = tuple(np.clip(np.digitize(v, e) - 1, 0, len(e) - 2) for v, e in zip(cb, edges))
    # Restreindre au support commun (cellules non vides dans les deux bras)
    valid_cells = (ha > 0) & (hb > 0)
    wa = np.where(valid_cells[cell_a], 1.0, 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        wb = np.where(valid_cells, ha / hb, 0.0)[cell_b]
    if wa.sum() < 5 or wb.sum() <= 0:
        return np.nan, np.nan, np.nan, int(wa.sum()), int((wb > 0).sum())

    est = np.average(ya, weights=wa) - np.average(yb, weights=wb)
    boots = []
    na, nb_ = len(ya), len(yb)
    for _ in range(nboot):
        ia = RNG.integers(na, size=na)
        ib = RNG.integers(nb_, size=nb_)
        swa, swb = wa[ia].sum(), wb[ib].sum()
        if swa > 0 and swb > 0:
            boots.append(np.average(ya[ia], weights=wa[ia]) - np.average(yb[ib], weights=wb[ib]))
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return float(est), float(lo), float(hi), int(wa.sum()), int((wb > 0).sum())


def matched_diff_satellite(sat_a, sat_b, col, match_cols=("rij",), nbins=5, nboot=2000):
    """Contraste au niveau satellite, repondéré par covariables du quartet, bootstrap par quartet."""
    a = sat_a.dropna(subset=[col, *match_cols]).copy()
    b = sat_b.dropna(subset=[col, *match_cols]).copy()
    if a["Group"].nunique() < 5 or b["Group"].nunique() < 10:
        return np.nan, np.nan, np.nan, len(a), len(b)

    edges = []
    ca, cb = [], []
    for mc in match_cols:
        va = np.log10(a[mc].to_numpy(float)) if mc in ("rij", "n_elig") else a[mc].to_numpy(float)
        vb = np.log10(b[mc].to_numpy(float)) if mc in ("rij", "n_elig") else b[mc].to_numpy(float)
        nb = nbins if len(match_cols) == 1 else 4
        q = np.quantile(va, np.linspace(0.0, 1.0, nb + 1))
        q[0] -= 1e-6
        q[-1] += 1e-6
        edges.append(np.unique(q))
        ca.append(va)
        cb.append(vb)

    ha, _ = np.histogramdd(np.column_stack(ca), bins=edges)
    hb, _ = np.histogramdd(np.column_stack(cb), bins=edges)
    cell_a = tuple(np.clip(np.digitize(v, e) - 1, 0, len(e) - 2) for v, e in zip(ca, edges))
    cell_b = tuple(np.clip(np.digitize(v, e) - 1, 0, len(e) - 2) for v, e in zip(cb, edges))
    valid_cells = (ha > 0) & (hb > 0)
    a["w"] = np.where(valid_cells[cell_a], 1.0, 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        b["w"] = np.where(valid_cells, ha / hb, 0.0)[cell_b]
    a = a[a["w"] > 0]
    b = b[b["w"] > 0]
    if len(a) < 5 or len(b) < 10:
        return np.nan, np.nan, np.nan, len(a), len(b)

    est = np.average(a[col], weights=a["w"]) - np.average(b[col], weights=b["w"])
    # Pré-agrégation par groupe pour bootstrap rapide par grappe (quartet/hôte)
    ga = a.groupby("Group").apply(lambda g: pd.Series({"wy": (g["w"] * g[col]).sum(), "w": g["w"].sum()}), include_groups=False)
    gb = b.groupby("Group").apply(lambda g: pd.Series({"wy": (g["w"] * g[col]).sum(), "w": g["w"].sum()}), include_groups=False)
    wya, wa_ = ga["wy"].to_numpy(), ga["w"].to_numpy()
    wyb, wb_ = gb["wy"].to_numpy(), gb["w"].to_numpy()
    boots = []
    for _ in range(nboot):
        ia = RNG.integers(len(wya), size=len(wya))
        ib = RNG.integers(len(wyb), size=len(wyb))
        boots.append(wya[ia].sum() / wa_[ia].sum() - wyb[ib].sum() / wb_[ib].sum())
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return float(est), float(lo), float(hi), len(a), len(b)


def residualize_linear(df, ycol, xcol):
    """Résidus linéaires de ycol en fonction de xcol (ajustés sur tout df valide)."""
    m = np.isfinite(df[ycol]) & np.isfinite(df[xcol])
    x, y = df.loc[m, xcol].to_numpy(float), df.loc[m, ycol].to_numpy(float)
    A = np.column_stack([np.ones_like(x), x])
    beta = np.linalg.lstsq(A, y, rcond=None)[0]
    out = pd.Series(np.nan, index=df.index)
    out.loc[m] = y - A @ beta
    return out, beta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", type=Path, default=paths.PAPER2_DATA)
    args = ap.parse_args()
    d = args.data
    values = ValueStore("gemini_verif_donnees_gemini", source=__file__)

    def record(key, est, lo, hi, decimals=3, scale=1.0, note=""):
        """Estimation et IC (les contrastes non calculables, NaN, ne sont pas enregistrés)."""
        if np.isfinite([est, lo, hi]).all():
            values.add_estimate(key, est, lo, hi, decimals, scale=scale, note=note)

    with open(d / "processed_sample.pkl", "rb") as f:
        pkl = pickle.load(f)

    cg_pkl = pkl["CG4_Gals"].copy()
    cg_pkl["objid"] = cg_pkl["objid"].astype(str)
    cg_pkl["specobjid"] = cg_pkl["specobjid"].astype(str)
    cgg_pkl = pkl["CG4_Groups"].copy()

    c4_pkl = pkl["Control4C_Gals"].copy()
    c4_pkl["objid"] = c4_pkl["objid"].astype(str)
    c4_pkl["specobjid"] = c4_pkl["specobjid"].astype(str)

    cg_csv = pd.read_csv(d / "CG4_Gals.csv", dtype={"objid": str, "specobjid": str})
    cgg_csv = pd.read_csv(d / "CG4_Groups.csv")

    pc = pd.read_csv(d / "PC_Gals.csv", dtype={"objid": str})
    pcg = pd.read_csv(d / "PC_Groups.csv")
    sz = pd.read_csv(d / "sdss_size_columns.csv", dtype={"objid": str, "specObjID": str, "dr7objid": str}).drop_duplicates("objid")
    sim = pd.read_csv(d / "simard2011_subset.csv", dtype={"dr7objid": str}).drop_duplicates("dr7objid")
    ind = pd.read_csv(d / "galspecindx_dr12.csv", dtype={"specobjid": str}).drop_duplicates("specobjid")
    lin = pd.read_csv(d / "galspecline_dr16.csv", dtype={"specobjid": str}).drop_duplicates("specobjid")

    # Chargement rapide des colonnes utiles de SDSS(L) galaxy.dat pour l'isolement Hickson
    print("Chargement de SDSS(L) galaxy.dat pour le calcul exact de θ_N / θ_G ...")
    lim_rows = []
    with open(d / "SDSS(L) galaxy.dat") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            z = float(p[7])
            if z <= 0.06:  # Couvre largement z_q <= 0.048 + 1000 km/s
                lim_rows.append((p[1], float(p[3]), float(p[4]), z, float(p[12])))
    lim_objid = np.array([r[0] for r in lim_rows], dtype=object)
    lim_ra = np.array([r[1] for r in lim_rows], dtype=float)
    lim_dec = np.array([r[2] for r in lim_rows], dtype=float)
    lim_z = np.array([r[3] for r in lim_rows], dtype=float)
    lim_logL = np.array([r[4] for r in lim_rows], dtype=float)
    print(f"  {len(lim_rows)} galaxies Lim avec z <= 0,06 chargées.")

    # Géométrie des quartets et propriétés des hôtes
    hosts = build_host_properties(pc, pcg)
    cg_q = build_quartet_geometry(cg_pkl).join(cgg_pkl.set_index("Group")[["Class", "DeltaR12", "FracLumBGG"]])
    c4_q = build_quartet_geometry(c4_pkl)
    # Mapping CG4 -> hôte PC (tous les 62 ont un hôte unique)
    m_pc = cg_pkl.merge(pc[["objid", "Group"]], on="objid", suffixes=("", "_pc"))
    cg_host = m_pc.groupby("Group")["Group_pc"].first().rename("host")
    cg_q = cg_q.join(cg_host).join(hosts, on="host")
    c4_q = c4_q.join(hosts)  # Pour Control4C, Group == host ID dans PC_Gals

    # Isolement θ_N / θ_G
    iso_cg = compute_isolation_ratio(cg_q, cg_pkl, lim_ra, lim_dec, lim_z, lim_logL, lim_objid)
    iso_c4 = compute_isolation_ratio(c4_q, c4_pkl, lim_ra, lim_dec, lim_z, lim_logL, lim_objid)
    cg_q = cg_q.join(iso_cg)
    c4_q = c4_q.join(iso_c4)

    # =========================================================================
    # TEST A : Hôtes des CG4 vs Control4C (N_elig, Δm_12, concentration radiale)
    # =========================================================================
    print("\n=== TEST A : Propriétés des hôtes (CG4 non scindés non isolés vs Control4C, 94–219 kpc) ===")
    lo, hi = 94.0, 219.0
    cg_noniso = cg_q[cg_q["Class"].isin(["Predom", "Embedded"]) & cg_q["rij"].between(lo, hi)]
    cg_all62 = cg_q[cg_q["rij"].between(lo, hi)]
    c4_win = c4_q[c4_q["rij"].between(lo, hi)]
    print(f"Effectifs dans 94–219 kpc : {len(cg_all62)} CG4 (dont {len(cg_noniso)} Predom+Embedded, "
          f"{(cg_all62['Class']=='Isolated').sum()} Isolated) ; {len(c4_win)} Control4C")
    values.add_count("window_cg4", len(cg_all62))
    values.add_count("window_cg4_nonisolated", len(cg_noniso))
    values.add_count("window_cg4_isolated", int((cg_all62["Class"] == "Isolated").sum()))
    values.add_count("window_control", len(c4_win))

    host_metrics = [
        ("n_elig", np.log10, "Δ log10 N_elig (richesse à 3 mag)"),
        ("n_host", np.log10, "Δ log10 N_host (tous membres Lim)"),
        ("logM180", None, "Δ log10 M180 (masse halo Lim)"),
        ("dm12_host", None, "Δ (Δm_12 hôte) [mag]"),
        ("dm12_q", None, "Δ (Δm_12 quartet) [mag]"),
        ("FracLumBGG_host", None, "Δ FracLumBGG hôte"),
        ("rmed_all_r200", np.log10, "Δ log10 (R_med,sat / r200c) tous sat."),
        ("rmed_outer_r200", np.log10, "Δ log10 (R_med,ext / r200c) sat. >3e"),
        ("gap_r4_r3", np.log10, "Δ log10 (R_4 / R_3) lacune radiale"),
    ]
    for set_key, label_set, df_a in [("noniso", "Predom+Embedded (non isolés)", cg_noniso),
                                     ("all", "Tous les CG4 non scindés (incl. 6 isolés)", cg_all62)]:
        print(f"\n  -- {label_set} (N={len(df_a)}) vs Control4C (N={len(c4_win)}) --")
        for col, tr, desc in host_metrics:
            e1, l1, h1, na1, nb1 = matched_diff_group(df_a, c4_win, col, ("rij",), transform=tr)
            e2, l2, h2, na2, nb2 = matched_diff_group(df_a, c4_win, col, ("rij", "n_elig"), transform=tr)
            print(f"  {desc:40s} [R_ij     ] {e1:+7.3f} [{l1:+7.3f};{h1:+7.3f}] (n={na1},{nb1})"
                  f" | [R_ij+Nel] {e2:+7.3f} [{l2:+7.3f};{h2:+7.3f}]")
            metric = col.lower().replace("_", "")
            record(f"host_{set_key}_{metric}_rij", e1, l1, h1, note=desc)
            record(f"host_{set_key}_{metric}_rijn", e2, l2, h2)

    # =========================================================================
    # TEST B : Plan continu (<R_ij>, θ_N / θ_G), paradoxe isolement & < 94 kpc
    # =========================================================================
    print("\n=== TEST B : Isolement continu θ_N/θ_G, paradoxe Annexe C et régime < 94 kpc ===")
    # Fraction passant θ_N / θ_G >= 3 (avec |Δv| <= 1000 km/s)
    print(f"  Proxy θ_N/θ_G >= 3 (|Δv|<=1000) dans 94–219 kpc : "
          f"CG4 = {(cg_all62['theta_ratio_dv'] >= 3).sum()}/{len(cg_all62)} ({(cg_all62['theta_ratio_dv'] >= 3).mean():.1%}), "
          f"Control4C = {(c4_win['theta_ratio_dv'] >= 3).sum()}/{len(c4_win)} ({(c4_win['theta_ratio_dv'] >= 3).mean():.1%})")
    print(f"  Proxy θ_N/θ_G >= 3 (sans coupe Δv) dans 94–219 kpc : "
          f"CG4 = {(cg_all62['theta_ratio_phot'] >= 3).sum()}/{len(cg_all62)} ({(cg_all62['theta_ratio_phot'] >= 3).mean():.1%}), "
          f"Control4C = {(c4_win['theta_ratio_phot'] >= 3).sum()}/{len(c4_win)} ({(c4_win['theta_ratio_phot'] >= 3).mean():.1%})")
    for proxy, column in (("dv", "theta_ratio_dv"), ("phot", "theta_ratio_phot")):
        for sample, frame in (("cg4", cg_all62), ("control", c4_win)):
            values.add_count(f"isoproxy_{proxy}_{sample}", int((frame[column] >= 3).sum()))
            values.add_percent(f"isoproxy_{proxy}_{sample}_fraction", (frame[column] >= 3).mean(), 1)

    # Calculer fraction E (GZ1, hors NoGZ/Uncertain comme Papier II, ET sur tous les satellites) par quartet
    def add_sat_morph_to_q(q_df, gals_df):
        sat = gals_df[gals_df["rank_dist"] > 1].copy()
        sat["is_E"] = (sat["morphology"] == "Elliptical").astype(float)
        sat_cl = sat[sat["morphology"].isin(["Elliptical", "Spiral"])]
        fE_cl = sat_cl.groupby("Group")["is_E"].mean().rename("fE_sat")
        n_cl = sat_cl.groupby("Group")["is_E"].size().rename("n_sat_cl")
        med_m = sat.groupby("Group")["lgm"].median().rename("med_lgm_sat")
        return q_df.join(fE_cl).join(n_cl).join(med_m)

    cg_q = add_sat_morph_to_q(cg_q, cg_pkl)
    c4_q = add_sat_morph_to_q(c4_q, c4_pkl)

    # Régime < 94 kpc
    cg_tight = cg_q[cg_q["rij"] < 94.0]
    c4_tight = c4_q[c4_q["rij"] < 94.0]
    print(f"\n  Régime serré < 94 kpc :")
    print(f"    CG4       : N={len(cg_tight)} quartets ({cg_tight['Class'].value_counts().to_dict()}), "
          f"fE_sat moyenne={cg_tight['fE_sat'].mean()*100:.1f}%, médiane N_elig={cg_tight['n_elig'].median():.1f}, "
          f"logM180={cg_tight['logM180'].median():.2f}, θ_N/θ_G>=3 : {(cg_tight['theta_ratio_dv']>=3).sum()}/{len(cg_tight)}")
    print(f"    Control4C : N={len(c4_tight)} quartets, "
          f"fE_sat moyenne={c4_tight['fE_sat'].mean()*100:.1f}%, médiane N_elig={c4_tight['n_elig'].median():.1f}, "
          f"logM180={c4_tight['logM180'].median():.2f}, θ_N/θ_G>=3 : {(c4_tight['theta_ratio_dv']>=3).sum()}/{len(c4_tight)}")
    for sample, frame in (("cg4", cg_tight), ("control", c4_tight)):
        values.add_count(f"tight_{sample}_n", len(frame))
        values.add_percent(f"tight_{sample}_fe", frame["fE_sat"].mean(), 1)
        values.add_count(f"tight_{sample}_isolated", int((frame["theta_ratio_dv"] >= 3).sum()))

    # Test du paradoxe d'isolement dans Control4C (94-219 kpc et tout Control4C, avec et sans N_elig==4)
    for paradox_key, label_w, sub in [
            ("window", "Control4C 94–219 kpc", c4_q[c4_q["rij"].between(94, 219)]),
            ("window_nelig5", "Control4C 94–219 kpc (N_elig >= 5)", c4_q[c4_q["rij"].between(94, 219) & (c4_q["n_elig"] >= 5)]),
            ("full", "Control4C complet (< 450 kpc)", c4_q[c4_q["rij"] <= 450]),
            ("full_nelig5", "Control4C complet (< 450 kpc, N_elig >= 5)", c4_q[(c4_q["rij"] <= 450) & (c4_q["n_elig"] >= 5)])]:
        sub = sub.dropna(subset=["fE_sat", "theta_ratio_dv", "n_elig", "logM180"]).copy()
        sub["log_tr"] = np.log10(np.clip(sub["theta_ratio_dv"], 0.1, 20.0))
        r_raw = spearman_np(sub["log_tr"], sub["fE_sat"])
        r_rij = partial_spearman_np(sub["log_tr"], sub["fE_sat"], [np.log10(sub["rij"])])
        r_nel = partial_spearman_np(sub["log_tr"], sub["fE_sat"], [np.log10(sub["rij"]), np.log10(sub["n_elig"])])
        r_all = partial_spearman_np(sub["log_tr"], sub["fE_sat"], [np.log10(sub["rij"]), np.log10(sub["n_elig"]), sub["logM180"], sub["med_lgm_sat"]])
        r_tr_nel = spearman_np(sub["log_tr"], np.log10(sub["n_elig"]))
        iso_yes = sub[sub["theta_ratio_dv"] >= 3.0]
        iso_no = sub[sub["theta_ratio_dv"] < 3.0]
        e_iso, l_iso, h_iso, _, _ = matched_diff_group(iso_yes, iso_no, "fE_sat", ("rij", "n_elig"))
        print(f"\n  {label_w} (N={len(sub)}, dont {len(iso_yes)} isolés θ_N/θ_G>=3) :")
        print(f"    Spearman(θ_N/θ_G, N_elig) = {r_tr_nel:+.3f}")
        print(f"    Spearman(θ_N/θ_G, fE_sat) brut={r_raw:+.3f} | |R_ij={r_rij:+.3f} | |R_ij,N_elig={r_nel:+.3f} | |R_ij,N_elig,M,M*={r_all:+.3f}")
        print(f"    Contraste binaire isolé − non-isolé dans 4C : brut={(iso_yes['fE_sat'].mean()-iso_no['fE_sat'].mean())*100:+.1f} pts ; "
              f"apparié (R_ij, N_elig) = {e_iso*100:+.1f} [{l_iso*100:+.1f} ; {h_iso*100:+.1f}] pts")
        prefix = f"paradox_{paradox_key}"
        values.add_count(f"{prefix}_n", len(sub))
        values.add_count(f"{prefix}_isolated", len(iso_yes))
        for name, rho in (("nelig", r_tr_nel), ("raw", r_raw), ("rij", r_rij), ("rijn", r_nel), ("all", r_all)):
            values.add(f"{prefix}_rho_{name}", rho, 3, signed=True)
        values.add(f"{prefix}_raw", iso_yes["fE_sat"].mean() - iso_no["fE_sat"].mean(), 1, signed=True, scale=100)
        record(prefix, e_iso, l_iso, h_iso, 1, scale=100, note="E-fraction points, isolated - non-isolated")

    # =========================================================================
    # TEST C & D : Tables satellites enrichies (Simard Table 3 + Sizes + Indx + Line)
    # =========================================================================
    def enrich_satellites(gals_df, q_df, sample_name):
        sat = gals_df[gals_df["rank_dist"] > 1].copy()
        sat["sample"] = sample_name
        sat = sat.merge(sz[["objid", "dr7objid", "petroR50_r", "petroR90_r"]], on="objid", how="left")
        sat["C_petro"] = sat["petroR90_r"] / sat["petroR50_r"]
        sat = sat.merge(sim[["dr7objid", "ng", "e", "Rhlr", "PpS"]], on="dr7objid", how="left")
        sat["two_comp"] = np.where(sat["PpS"].notna(), (sat["PpS"] < 0.32).astype(float), np.nan)
        sat = sat.merge(ind[["specobjid", "d4000_n", "lick_hd_a", "lick_hd_a_err"]], on="specobjid", how="left")
        sat = sat.merge(lin[["specobjid", "h_alpha_eqw"]], on="specobjid", how="left")
        # Post-starburst : Hδ_A > 3 Å (ou 4 Å) et faible émission Hα (EW > -3 Å en convention SDSS négative=émission, ou sSFR < -11)
        # Vérifions la convention de signe de h_alpha_eqw sur les galaxies SF vs Q
        sat = sat.merge(q_df[["rij", "n_elig", "logM180", "theta_ratio_dv"]], left_on="Group", right_index=True, how="left")
        if "Class" in q_df.columns:
            sat = sat.merge(q_df[["Class"]], left_on="Group", right_index=True, how="left")
        else:
            sat["Class"] = "Control4C"
        return sat

    sat_cg = enrich_satellites(cg_pkl, cg_q, "CG4")
    sat_c4 = enrich_satellites(c4_pkl, c4_q, "Control4C")

    # Vérifier convention de signe de h_alpha_eqw
    sf_med_ha = sat_c4.loc[sat_c4["sSFR"] > -10.5, "h_alpha_eqw"].median()
    q_med_ha = sat_c4.loc[sat_c4["sSFR"] < -11.5, "h_alpha_eqw"].median()
    print(f"\n  [Sanity check] Médiane h_alpha_eqw (galspecline_dr16) : SF={sf_med_ha:.2f} Å, Quenched={q_med_ha:.2f} Å")
    # Convention MPA-JHU : émission est NÉGATIVE si sf_med_ha < 0, sinon POSITIVE
    ha_neg_emission = sf_med_ha < 0

    all_sat = pd.concat([sat_cg, sat_c4], ignore_index=True)
    # Résidus à masse stellaire fixée (lgm) et résidus Hδ_A à D_n4000 fixé
    for col in ["ng", "C_petro", "e", "d4000_n", "lick_hd_a"]:
        all_sat[f"{col}_resM"], _ = residualize_linear(all_sat, col, "lgm")
    all_sat["hd_res_d4000"], beta_hd = residualize_linear(all_sat, "lick_hd_a", "d4000_n")
    # PSB flag : Hδ_A > 3 Å et pas d'émission Hα forte (|EW(Hα)| < 3 Å ou sSFR < -11)
    no_ha = (all_sat["h_alpha_eqw"] > -3.0) if ha_neg_emission else (all_sat["h_alpha_eqw"] < 3.0)
    all_sat["is_psb3"] = np.where(all_sat["lick_hd_a"].notna() & all_sat["h_alpha_eqw"].notna(),
                                  ((all_sat["lick_hd_a"] > 3.0) & no_ha).astype(float), np.nan)
    all_sat["is_psb4"] = np.where(all_sat["lick_hd_a"].notna() & all_sat["h_alpha_eqw"].notna(),
                                  ((all_sat["lick_hd_a"] > 4.0) & no_ha).astype(float), np.nan)

    sat_cg = all_sat[all_sat["sample"] == "CG4"]
    sat_c4 = all_sat[all_sat["sample"] == "Control4C"]

    print("\n=== TEST C : Audit Simard (2011) et structure interne des satellites (94–219 kpc) ===")
    print("  NOTE : simard2011_subset.csv contient uniquement la Table 3 (ajustement Sérsic simple : ng, e, Rhlr, PpS),")
    print("         PAS les rapports B/T (Tables 1–2 de Simard+2011 à récupérer via VizieR J/ApJS/196/11).")

    cg_w = sat_cg[sat_cg["rij"].between(94, 219)]
    c4_w = sat_c4[sat_c4["rij"].between(94, 219)]

    struct_cols = [
        ("ng", 1.0, "Indice de Sérsic n_g (Simard T3)"),
        ("ng_resM", 1.0, "n_g résiduel à M* fixée"),
        ("two_comp", 100.0, "Fraction 2 composantes PpS<0,32 (pts)"),
        ("C_petro", 1.0, "Concentration Petrosian R90/R50"),
        ("C_petro_resM", 1.0, "R90/R50 résiduelle à M* fixée"),
        ("e", 1.0, "Ellipticité Simard e"),
    ]
    subset_keys = {"Tous satellites (94–219 kpc)": "all", "Satellites GZ1 Elliptical (94–219 kpc)": "elliptical",
                   "Satellites éteints sSFR < -11 (94–219 kpc)": "quenched"}
    column_keys = {"ng": "ng", "ng_resM": "ngres", "two_comp": "twocomp", "C_petro": "cpetro",
                   "C_petro_resM": "cpetrores", "e": "e", "d4000_n": "dn4000", "d4000_n_resM": "dn4000res",
                   "lick_hd_a": "hda", "lick_hd_a_resM": "hdares", "hd_res_d4000": "hdexcess",
                   "is_psb3": "psb3", "is_psb4": "psb4"}
    for sub_name, mask_fn in [
        ("Tous satellites (94–219 kpc)", lambda df: np.ones(len(df), bool)),
        ("Satellites GZ1 Elliptical (94–219 kpc)", lambda df: df["morphology"] == "Elliptical"),
        ("Satellites éteints sSFR < -11 (94–219 kpc)", lambda df: df["sSFR"] < -11.0),
    ]:
        sa, sb = cg_w[mask_fn(cg_w)], c4_w[mask_fn(c4_w)]
        print(f"\n  -- {sub_name} (N_CG4={len(sa)}, N_4C={len(sb)}) --")
        for col, sc, desc in struct_cols:
            e1, l1, h1, na1, nb1 = matched_diff_satellite(sa, sb, col, ("rij",))
            e2, l2, h2, na2, nb2 = matched_diff_satellite(sa, sb, col, ("rij", "n_elig"))
            print(f"  {desc:38s} [R_ij    ] {sc*e1:+7.3f} [{sc*l1:+7.3f};{sc*h1:+7.3f}]"
                  f" | [R_ij+Nel] {sc*e2:+7.3f} [{sc*l2:+7.3f};{sc*h2:+7.3f}]")
            prefix = f"struct_{subset_keys[sub_name]}_{column_keys[col]}"
            record(f"{prefix}_rij", e1, l1, h1, scale=sc, note=desc)
            record(f"{prefix}_rijn", e2, l2, h2, scale=sc)

    # TEST C-bis : Régression continue (OLS + bootstrap par hôte) sur l'ellipticité Simard e et n_g
    print("\n  -- TEST C-bis : Contrôle continu OLS sur e et n_g (log R_ij, M*, log N_elig, log M180, log R_BGG, z, log θ_nn) --")
    def enrich_all_members(gals_df, q_df, is_cg):
        s = gals_df.copy()
        s["is_cg"] = is_cg
        s = s.merge(sz[["objid", "dr7objid"]], on="objid", how="left").merge(sim[["dr7objid", "ng", "e", "PpS"]], on="dr7objid", how="left")
        s = s.merge(q_df[["rij", "n_elig", "logM180", "zq"]], left_on="Group", right_index=True, how="left")
        s["host_id"] = q_df["host"].reindex(s["Group"]).values if is_cg else s["Group"].values
        th_b = ang_sep_rad(s["RA"].to_numpy(float), s["Dec"].to_numpy(float), s["RA_BGG"].to_numpy(float), s["Dec_BGG"].to_numpy(float))
        s["rbgg_kpc"] = th_b * da_kpc(s["zq"].to_numpy(float))
        nn_map = {}
        for gid, g in gals_df.groupby("Group"):
            ra, dec, objs = g["RA"].to_numpy(float), g["Dec"].to_numpy(float), g["objid"].to_numpy()
            for i in range(len(g)):
                nn_map[(gid, objs[i])] = min(ang_sep_rad(ra[i], dec[i], ra[j], dec[j]) * 206264.8 for j in range(len(g)) if j != i)
        s["theta_nn"] = [nn_map[(r.Group, r.objid)] for r in s.itertuples()]
        s["lrij"] = np.log10(s["rij"])
        s["lnel"] = np.log10(s["n_elig"])
        s["lrbgg"] = np.log10(np.maximum(s["rbgg_kpc"], 1.0))
        s["ltnn"] = np.log10(np.maximum(s["theta_nn"], 1.0))
        return s

    all_mem = pd.concat([enrich_all_members(cg_pkl, cg_q, 1), enrich_all_members(c4_pkl, c4_q, 0)], ignore_index=True)
    w_mem = all_mem[all_mem["rij"].between(94, 219)]

    def ols_cluster_boot(sub, ycol, xcols, nboot=1500):
        sub = sub.dropna(subset=[ycol, *xcols])
        X = np.column_stack([np.ones(len(sub))] + [sub[c].to_numpy(float) for c in xcols])
        y = sub[ycol].to_numpy(float)
        b = np.linalg.lstsq(X, y, rcond=None)[0]
        hids = sub["host_id"].unique()
        gidx = [np.where(sub["host_id"].to_numpy() == h)[0] for h in hids]
        bs = []
        for _ in range(nboot):
            idx = np.concatenate([gidx[i] for i in RNG.integers(len(hids), size=len(hids))])
            bs.append(np.linalg.lstsq(X[idx], y[idx], rcond=None)[0][1])
        return float(b[1]), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5)), int((sub["is_cg"] == 1).sum()), int((sub["is_cg"] == 0).sum())

    covs_sat = ["is_cg", "lrij", "lgm", "lnel", "logM180", "lrbgg", "zq", "ltnn"]
    covs_bgg = ["is_cg", "lrij", "lgm", "lnel", "logM180", "zq", "ltnn"]
    ols_keys = {"Satellites éteints (sSFR<-11)": "quenched", "Satellites éteints (θ_nn >= 55\")": "quenched_wide",
                "Satellites GZ1 E (tous)": "elliptical", "Satellites GZ1 E & éteints": "elliptical_quenched",
                "Satellites SF (sSFR>=-11) [témoin]": "sf", "Satellites GZ1 Spirales [témoin]": "spiral",
                "BGGs (rank_dist==1) [témoin]": "bgg", "Satellites éteints (< 94 kpc)": "quenched_tight"}
    for lbl, sub_df, covs in [
        ("Satellites éteints (sSFR<-11)", w_mem[(w_mem["rank_dist"] > 1) & (w_mem["sSFR"] < -11)], covs_sat),
        ("Satellites éteints (θ_nn >= 55\")", w_mem[(w_mem["rank_dist"] > 1) & (w_mem["sSFR"] < -11) & (w_mem["theta_nn"] >= 55)], covs_sat),
        ("Satellites GZ1 E (tous)", w_mem[(w_mem["rank_dist"] > 1) & (w_mem["morphology"] == "Elliptical")], covs_sat),
        ("Satellites GZ1 E & éteints", w_mem[(w_mem["rank_dist"] > 1) & (w_mem["morphology"] == "Elliptical") & (w_mem["sSFR"] < -11)], covs_sat),
        ("Satellites SF (sSFR>=-11) [témoin]", w_mem[(w_mem["rank_dist"] > 1) & (w_mem["sSFR"] >= -11)], covs_sat),
        ("Satellites GZ1 Spirales [témoin]", w_mem[(w_mem["rank_dist"] > 1) & (w_mem["morphology"] == "Spiral")], covs_sat),
        ("BGGs (rank_dist==1) [témoin]", w_mem[w_mem["rank_dist"] == 1], covs_bgg),
        ("Satellites éteints (< 94 kpc)", all_mem[(all_mem["rij"] < 94) & (all_mem["rank_dist"] > 1) & (all_mem["sSFR"] < -11)], covs_sat),
    ]:
        be, le, he, n1, n0 = ols_cluster_boot(sub_df, "e", covs)
        bn, ln, hn, _, _ = ols_cluster_boot(sub_df, "ng", covs)
        m1, m0 = sub_df.loc[sub_df["is_cg"] == 1, "e"].median(), sub_df.loc[sub_df["is_cg"] == 0, "e"].median()
        print(f"  {lbl:34s} (n={n1:2d},{n0:3d}) med e={m1:.3f}/{m0:.3f} | Δe={be:+.3f} [{le:+.3f};{he:+.3f}] | Δng={bn:+.3f} [{ln:+.3f};{hn:+.3f}]")
        prefix = f"ols_{ols_keys[lbl]}"
        values.add_count(f"{prefix}_n_cg4", n1)
        values.add_count(f"{prefix}_n_control", n0)
        record(f"{prefix}_de", be, le, he, note="Simard e, CG4 - Control4C")
        record(f"{prefix}_dng", bn, ln, hn, note="Simard n_g, CG4 - Control4C")

    print("\n=== TEST D : Horloges stellaires (D_n4000, Hδ_A, PSB) dans 94–219 kpc et < 94 kpc ===")
    print("  NOTE : galspecindx_dr12.csv contient d4000_n et lick_hd_a, PAS Mgb/<Fe> pour [α/Fe].")
    clock_cols = [
        ("d4000_n", 1.0, "D_n4000"),
        ("d4000_n_resM", 1.0, "D_n4000 résiduel à M* fixée"),
        ("lick_hd_a", 1.0, "Hδ_A (Å)"),
        ("lick_hd_a_resM", 1.0, "Hδ_A résiduel à M* fixée (Å)"),
        ("hd_res_d4000", 1.0, "Excès Hδ_A à D_n4000 fixé (Å)"),
        ("is_psb3", 100.0, "Fraction PSB (Hδ_A>3Å, pas Hα) (pts)"),
        ("is_psb4", 100.0, "Fraction PSB (Hδ_A>4Å, pas Hα) (pts)"),
    ]
    for sub_name, sa, sb in [
        ("Tous satellites (94–219 kpc)", cg_w, c4_w),
        ("Satellites éteints sSFR < -11 (94–219 kpc)", cg_w[cg_w["sSFR"] < -11.0], c4_w[c4_w["sSFR"] < -11.0]),
    ]:
        print(f"\n  -- {sub_name} (N_CG4={len(sa)}, N_4C={len(sb)}) --")
        for col, sc, desc in clock_cols:
            e1, l1, h1, na1, nb1 = matched_diff_satellite(sa, sb, col, ("rij",))
            e2, l2, h2, na2, nb2 = matched_diff_satellite(sa, sb, col, ("rij", "n_elig"))
            print(f"  {desc:38s} [R_ij    ] {sc*e1:+7.3f} [{sc*l1:+7.3f};{sc*h1:+7.3f}]"
                  f" | [R_ij+Nel] {sc*e2:+7.3f} [{sc*l2:+7.3f};{sc*h2:+7.3f}]")
            prefix = f"clock_{subset_keys[sub_name]}_{column_keys[col]}"
            dec = 2 if column_keys[col] == "hda" else 3  # H delta_A in angstrom: two decimals
            record(f"{prefix}_rij", e1, l1, h1, decimals=dec, scale=sc, note=desc)
            record(f"{prefix}_rijn", e2, l2, h2, decimals=dec, scale=sc)

    # Régime < 94 kpc : comparaison directe brute (effectifs petits)
    cg_t = sat_cg[sat_cg["rij"] < 94.0]
    c4_t = sat_c4[sat_c4["rij"] < 94.0]
    print(f"\n  -- Régime serré < 94 kpc (satellites : N_CG4={len(cg_t)}, N_4C={len(c4_t)}) --")
    for col, desc in [("ng", "n_g médian"), ("C_petro", "R90/R50 médian"), ("d4000_n", "D_n4000 médian"),
                      ("lick_hd_a", "Hδ_A médian (Å)"), ("hd_res_d4000", "Excès Hδ_A|Dn4000 médian")]:
        print(f"    {desc:26s} : CG4 = {cg_t[col].median():+.3f} (n={cg_t[col].notna().sum()}) ; "
              f"Control4C = {c4_t[col].median():+.3f} (n={c4_t[col].notna().sum()})")
    print(f"    PSB (Hδ_A>3Å, pas Hα)      : CG4 = {cg_t['is_psb3'].sum():.0f}/{cg_t['is_psb3'].notna().sum()} ({cg_t['is_psb3'].mean()*100:.1f}%) ; "
          f"Control4C = {c4_t['is_psb3'].sum():.0f}/{c4_t['is_psb3'].notna().sum()} ({c4_t['is_psb3'].mean()*100:.1f}%)")

    # =========================================================================
    # TEST E : Les 16 splits & Empreintes multi-longueurs d'onde exactes
    # =========================================================================
    print("\n=== TEST E : Les 16 splits (étalon de projection) et empreintes multi-λ ===")
    splits_ids = set(cgg_csv.loc[cgg_csv["Class"] == "Split", "Group"])
    cg_splits = cg_csv[cg_csv["Group"].isin(splits_ids)].copy()
    splits_q = build_quartet_geometry(cg_splits)
    sdss_agn = pkl["SDSS_withAGN"].copy()
    sdss_agn["objid"] = sdss_agn["objid"].astype(str)
    sp_m = cg_splits.merge(sdss_agn[["objid", "p_E", "p_S", "lgm", "sSFR"]], on="objid", how="left", suffixes=("", "_sdss"))
    sp_sat = sp_m[sp_m["rank_dist"] > 1]
    sp_sat_gz = sp_sat[sp_sat["p_E"].notna()]
    fE_sp = (sp_sat_gz["p_E"] >= 0.8).mean()
    fS_sp = (sp_sat_gz["p_S"] >= 0.8).mean()
    print(f"  16 splits : <R_ij> médian={splits_q['rij'].median():.1f} kpc (IQR {splits_q['rij'].quantile(0.25):.1f}–{splits_q['rij'].quantile(0.75):.1f}), "
          f"σ4 médian={splits_q['sig4'].median():.0f} km/s, Δm_12 médian={splits_q['dm12_q'].median():.2f}")
    print(f"  Satellites splits dans SDSS_withAGN : {len(sp_sat_gz)}/{len(sp_sat)} ; "
          f"p_E>=0.8 : {fE_sp*100:.1f}%, p_S>=0.8 : {fS_sp*100:.1f}%, sSFR<-11 : {(sp_sat['sSFR']<-11).mean()*100:.1f}%")
    # Comparaison directe p_E >= 0.8 chez CG4 non-split et Control4C dans 94-219 kpc
    print(f"  Pour comparaison (94–219 kpc, p_E>=0.8 / (p_E>=0.8 ou p_S>=0.8)) : "
          f"CG4={(cg_w['morphology']=='Elliptical').sum()}/{(cg_w['morphology'].isin(['Elliptical','Spiral'])).sum()} "
          f"({(cg_w['morphology']=='Elliptical').sum()/(cg_w['morphology'].isin(['Elliptical','Spiral'])).sum()*100:.1f}%), "
          f"4C={(c4_w['morphology']=='Elliptical').sum()}/{(c4_w['morphology'].isin(['Elliptical','Spiral'])).sum()} "
          f"({(c4_w['morphology']=='Elliptical').sum()/(c4_w['morphology'].isin(['Elliptical','Spiral'])).sum()*100:.1f}%), "
          f"Splits (p_E>=0.8/(E+S))={(sp_sat_gz['p_E']>=0.8).sum()}/{((sp_sat_gz['p_E']>=0.8)|(sp_sat_gz['p_S']>=0.8)).sum()} "
          f"({(sp_sat_gz['p_E']>=0.8).sum()/((sp_sat_gz['p_E']>=0.8)|(sp_sat_gz['p_S']>=0.8)).sum()*100:.1f}%)")

    # Empreintes exactes au niveau QUARTET (centre RA_c, Dec_c, zq)
    print("\n  Empreintes célestes exactes (par quartet) :")
    all_q_sets = [
        ("CG4 non scindés (62)", cg_q),
        ("CG4 splits (16)", splits_q),
        ("Control4C (703)", c4_q),
        ("Control4C 94–219 kpc", c4_q[c4_q["rij"].between(94, 219)]),
        ("Control4C < 94 kpc", c4_q[c4_q["rij"] < 94]),
    ]
    for name, qdf in all_q_sets:
        ra, dec, z = qdf["RA_c"], qdf["Dec_c"], qdf["zq"]
        allwise = np.ones(len(qdf), bool)
        ls_south = dec < 32.375  # DECaLS (DR9/DR10 South)
        ls_north = dec >= 32.375  # BASS + MzLS (DR9 North, inclus dans GZ DESI)
        fashi_dec = dec.between(-14.0, 66.0) & (z < 0.088)
        alfalfa = dec.between(0.0, 36.0) & ra.between(112.5, 247.5) & (z < 0.06)
        print(f"    {name:24s} (N={len(qdf):3d}) : AllWISE=100%, LS/GZ-DESI=100% "
              f"(DECaLS {ls_south.mean()*100:4.1f}% + BASS/MzLS {ls_north.mean()*100:4.1f}%), "
              f"zone δ FASHI={fashi_dec.mean()*100:5.1f}%, empreinte ALFALFA={alfalfa.mean()*100:5.1f}%")
    values.write()


if __name__ == "__main__":
    main()
