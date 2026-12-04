"""Tour 3 (Claude, 30 novembre 2026) : deux vérifications qui conditionnent le plan d'action.

1. Pente de détection H I avec la compacité (Gemini tour 2, Codex dernière passe : +36 et +32 pts/dex).
   Elle est mesurée par quartet (au moins une source H I à moins de 90″ d'un membre, |Δv| ≤ 300 km/s,
   vitesses héliocentriques). Deux variables peuvent la produire sans déficit de gaz :
     - la composition : les cœurs serrés ont plus de membres éteints (papier II) ;
     - la géométrie : l'aire couverte par les quatre disques de recherche de 90″ croît avec R_ij.
   On ajoute ces deux variables au modèle de Codex et on regarde ce qui reste de la pente.
2. Arrondissement des satellites éteints (Gemini, Codex). Qwen propose d'en faire LE test structurel :
   s'il s'agit d'un effet de cœur dense, e doit croître avec R_ij dans les cœurs ordinaires (Control4C,
   sans étiquette CG). Spécification unique déclarée avant calcul : satellites, sSFR < −11,
   e = 1 − deVAB_r (SDSS), R_ij ≤ 450 kpc ; témoin négatif : satellites sSFR ≥ −11.

Exploratoire. Réutilise les jointures de Gemini et la construction des détections de Codex.
Exécution depuis la racine de CG_3 : python -m cg3 --only claude_tour3_derniere_passe
Les valeurs citées dans l'article sont écrites dans paper/values/claude_tour3_derniere_passe.tex.
"""

import contextlib
import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

from cg3 import paths
from cg3.latex_values import ValueStore

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "claude_tests"))
with contextlib.redirect_stdout(io.StringIO()):
    import tour2_controle_positif as pairs

VALUES = ValueStore("claude_tour3_derniere_passe", source=__file__)
FETCH = paths.WP0_FETCHED
C = 299792.458
RNG = np.random.default_rng(20261130)


def fit(frame, formula, terms, scale=100, digits=1):
    """OLS à erreurs groupées par hôte : (texte, effectif, {terme: (estimation, borne basse, borne haute)}),
    estimations multipliées par *scale*."""
    res = smf.ols(formula, frame, missing="drop").fit(
        cov_type="cluster", cov_kwds={"groups": frame.loc[frame.index, "host_uid"]}, use_t=True)
    out, numbers = [], {}
    for t in terms:
        lo, hi = res.conf_int().loc[t]
        out.append(f"{t} {scale * res.params[t]:+.{digits}f} [{scale * lo:+.{digits}f} ; {scale * hi:+.{digits}f}]")
        numbers[t] = (scale * res.params[t], scale * lo, scale * hi)
    return " ; ".join(out), int(res.nobs), numbers


def union_disks(galaxies, radius=90.0, n=6000):
    """Aire de l'union des disques de recherche autour des membres, en unités de disque (1 à 4)."""
    out = {}
    for quid, g in galaxies.groupby("quartet_uid"):
        dec0 = np.deg2rad(g.Dec.mean())
        x = (g.RA.to_numpy() - g.RA.mean()) * np.cos(dec0) * 3600
        y = (g.Dec.to_numpy() - g.Dec.mean()) * 3600
        lo_x, hi_x, lo_y, hi_y = x.min() - radius, x.max() + radius, y.min() - radius, y.max() + radius
        px = RNG.uniform(lo_x, hi_x, n)
        py = RNG.uniform(lo_y, hi_y, n)
        inside = ((px[:, None] - x) ** 2 + (py[:, None] - y) ** 2 <= radius ** 2).any(axis=1)
        out[quid] = inside.mean() * (hi_x - lo_x) * (hi_y - lo_y) / (np.pi * radius ** 2)
    return pd.Series(out, name="n_disk")


def hi_part(galaxies, quartets):
    print("=== 1. Pente de détection H I : appauvrissement, composition ou géométrie ? ===")
    pc = pd.read_csv(paths.PARENT_GALAXIES, dtype={"objid": str}, usecols=["objid", "zobs"])
    gs = galaxies.loc[galaxies["sample"].isin(["CG4", "Control4C"])].merge(pc, on="objid", how="left", validate="m:1")
    keys = pd.read_csv(FETCH / "gal_coord_key.tsv", sep="\t", dtype=str)
    src = gs[["quartet_uid", "objid", "zobs"]].merge(keys, on="objid", validate="m:1")
    q = quartets.loc[quartets["sample"].isin(["CG4", "Control4C"])].copy()
    # Composition : fraction de membres formant des étoiles parmi ceux qui ont une sSFR.
    comp = gs.groupby("quartet_uid").agg(n_valid=("sSFR", lambda s: s.notna().sum()),
                                         n_sf=("sSFR", lambda s: (s >= -11).sum()))
    q = q.merge(comp, on="quartet_uid", how="left")
    q["f_sf"] = q.n_sf / q.n_valid.where(q.n_valid > 0)
    q = q.merge(union_disks(gs).rename_axis("quartet_uid").reset_index(), on="quartet_uid", how="left")
    print("Corrélations de Spearman avec log R_ij :",
          {c: round(q[["lrij", c]].corr("spearman").iloc[0, 1], 2) for c in ["f_sf", "n_disk", "logMstar_q"]})
    for c, key in (("f_sf", "fsf"), ("n_disk", "ndisk"), ("logMstar_q", "mstar")):
        VALUES.add(f"hi_spearman_rij_{key}", q[["lrij", c]].corr("spearman").iloc[0, 1], 2, signed=True)
    for survey, name, file, sid, vel, mass, mask in [
        ("alfalfa", "ALFALFA α.100", "alfalfa_gal90.tsv", "AGC", "Vhel", "logMHI", q.in_alfalfa.astype(bool)),
        ("fashi", "FASHI DR1 (δ ≥ 30°)", "fashi_gal90.tsv", "FASHI", "cz", "logMass", q.Dec_c.ge(30)),
    ]:
        data = pd.read_csv(FETCH / file, sep="\t")
        v = data.merge(src, left_on="_1", right_on="coord_key")
        v = v.loc[v[mass].notna() & v[sid].notna() & v._r.le(90) & (v[vel] - C * v.zobs).abs().le(300)]
        q["det"] = q.quartet_uid.isin(v.quartet_uid).astype(int)
        frame = q.loc[mask].dropna(subset=["logM180", "lrij", "logMstar_q", "zq", "f_sf", "n_disk"])
        print(f"\n{name} : {len(frame)} quartets, taux de détection {frame.det.mean():.1%}")
        VALUES.add_count(f"hi_{survey}_quartets", len(frame))
        VALUES.add_percent(f"hi_{survey}_detection_rate", frame.det.mean(), 1)
        base = "det ~ logM180 + lrij + logMstar_q + zq"
        for model, label, formula, terms in [
            ("codex", "modèle de Codex", base, ["lrij"]),
            ("sf", "+ fraction de membres formant des étoiles", base + " + f_sf", ["lrij", "f_sf"]),
            ("disk", "+ aire des disques de recherche", base + " + n_disk", ["lrij", "n_disk"]),
            ("both", "+ les deux", base + " + f_sf + n_disk", ["lrij", "f_sf", "n_disk"]),
        ]:
            txt, n, numbers = fit(frame, formula, terms)
            print(f"  {label:42s} (n={n}) : {txt}")
            for term, (est, lo, hi) in numbers.items():
                term_key = {"lrij": "slope", "f_sf": "fsf", "n_disk": "ndisk"}[term]
                VALUES.add_estimate(f"hi_{survey}_{model}_{term_key}", est, lo, hi, 1,
                                    note="detection points per dex of R_ij" if term == "lrij" else "detection points")


def structure_part(galaxies):
    print("\n=== 2. Arrondissement des satellites éteints dans les cœurs ordinaires (Control4C) ===")
    g = galaxies.loc[galaxies.rank_dist.gt(1) & galaxies["sample"].isin(["CG4", "Control4C"])
                     & galaxies.rij.le(450)].dropna(subset=["e_dev", "sSFR", "lgm", "lnel", "logM180", "z", "lrbgg"])
    for subset, label, sel in (("quenched", "éteints (sSFR < −11)", g.sSFR < -11),
                               ("sf", "témoin : formant des étoiles (sSFR ≥ −11)", g.sSFR >= -11)):
        c = g.loc[sel & g["sample"].eq("Control4C")]
        a, n, slope = fit(c, "e_dev ~ lrij + lgm + lnel + logM180 + z", ["lrij"], scale=1, digits=3)
        b, _, with_bgg = fit(c, "e_dev ~ lrij + lgm + lnel + logM180 + z + lrbgg", ["lrij", "lrbgg"], scale=1, digits=3)
        VALUES.add_count(f"shape_{subset}_n", n)
        VALUES.add_estimate(f"shape_{subset}_slope", *slope["lrij"], 3, note="e per dex of R_ij, Control4C")
        VALUES.add_estimate(f"shape_{subset}_slope_at_rbgg", *with_bgg["lrij"], 3)
        VALUES.add_estimate(f"shape_{subset}_rbgg_slope", *with_bgg["lrbgg"], 3)
        print(f"  {label:42s} (n={n}) : pente de e par dex de R_ij {a.split(' ', 1)[1]} ; avec rayon à la BGG : {b}")
    cg = g.loc[(g.sSFR < -11)]
    med = cg.groupby("sample").rij.median()
    print(f"  R_ij médian des satellites éteints : CG4 {med['CG4']:.0f} kpc, Control4C {med['Control4C']:.0f} kpc ;"
          f" e médian CG4 {cg.loc[cg['sample'].eq('CG4'), 'e_dev'].median():.3f},"
          f" Control4C {cg.loc[cg['sample'].eq('Control4C'), 'e_dev'].median():.3f}")
    for sample, key in (("CG4", "cg4"), ("Control4C", "control")):
        VALUES.add(f"shape_quenched_rij_median_{key}", med[sample], 0, note="kpc")
        VALUES.add(f"shape_quenched_e_median_{key}", cg.loc[cg["sample"].eq(sample), "e_dev"].median(), 3)


if __name__ == "__main__":
    with np.errstate(invalid="ignore"), contextlib.redirect_stdout(io.StringIO()):
        galaxies, quartets = pairs.aw.load_all_merged()
    hi_part(galaxies, quartets)
    structure_part(galaxies)
    VALUES.write()
