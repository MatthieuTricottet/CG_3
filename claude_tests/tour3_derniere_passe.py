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
Depuis CG_3 : python3 claude_tests/tour3_derniere_passe.py > claude_tests/tour3_derniere_passe.txt
"""

import contextlib
import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "claude_tests"))
with contextlib.redirect_stdout(io.StringIO()):
    import tour2_controle_positif as pairs

FETCH = ROOT / "gemini_tests/wp0_fetched"
C = 299792.458
RNG = np.random.default_rng(20261130)


def fit(frame, formula, terms, scale=100, digits=1):
    res = smf.ols(formula, frame, missing="drop").fit(
        cov_type="cluster", cov_kwds={"groups": frame.loc[frame.index, "host_uid"]}, use_t=True)
    out = []
    for t in terms:
        lo, hi = res.conf_int().loc[t]
        out.append(f"{t} {scale * res.params[t]:+.{digits}f} [{scale * lo:+.{digits}f} ; {scale * hi:+.{digits}f}]")
    return " ; ".join(out), int(res.nobs)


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
    pc = pd.read_csv(ROOT / "paper 2 data/PC_Gals.csv", dtype={"objid": str}, usecols=["objid", "zobs"])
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
    for name, file, sid, vel, mass, mask in [
        ("ALFALFA α.100", "alfalfa_gal90.tsv", "AGC", "Vhel", "logMHI", q.in_alfalfa.astype(bool)),
        ("FASHI DR1 (δ ≥ 30°)", "fashi_gal90.tsv", "FASHI", "cz", "logMass", q.Dec_c.ge(30)),
    ]:
        data = pd.read_csv(FETCH / file, sep="\t")
        v = data.merge(src, left_on="_1", right_on="coord_key")
        v = v.loc[v[mass].notna() & v[sid].notna() & v._r.le(90) & (v[vel] - C * v.zobs).abs().le(300)]
        q["det"] = q.quartet_uid.isin(v.quartet_uid).astype(int)
        frame = q.loc[mask].dropna(subset=["logM180", "lrij", "logMstar_q", "zq", "f_sf", "n_disk"])
        print(f"\n{name} : {len(frame)} quartets, taux de détection {frame.det.mean():.1%}")
        base = "det ~ logM180 + lrij + logMstar_q + zq"
        for label, formula, terms in [
            ("modèle de Codex", base, ["lrij"]),
            ("+ fraction de membres formant des étoiles", base + " + f_sf", ["lrij", "f_sf"]),
            ("+ aire des disques de recherche", base + " + n_disk", ["lrij", "n_disk"]),
            ("+ les deux", base + " + f_sf + n_disk", ["lrij", "f_sf", "n_disk"]),
        ]:
            txt, n = fit(frame, formula, terms)
            print(f"  {label:42s} (n={n}) : {txt}")


def structure_part(galaxies):
    print("\n=== 2. Arrondissement des satellites éteints dans les cœurs ordinaires (Control4C) ===")
    g = galaxies.loc[galaxies.rank_dist.gt(1) & galaxies["sample"].isin(["CG4", "Control4C"])
                     & galaxies.rij.le(450)].dropna(subset=["e_dev", "sSFR", "lgm", "lnel", "logM180", "z", "lrbgg"])
    for label, sel in (("éteints (sSFR < −11)", g.sSFR < -11), ("témoin : formant des étoiles (sSFR ≥ −11)", g.sSFR >= -11)):
        c = g.loc[sel & g["sample"].eq("Control4C")]
        a, n = fit(c, "e_dev ~ lrij + lgm + lnel + logM180 + z", ["lrij"], scale=1, digits=3)
        b, _ = fit(c, "e_dev ~ lrij + lgm + lnel + logM180 + z + lrbgg", ["lrij", "lrbgg"], scale=1, digits=3)
        print(f"  {label:42s} (n={n}) : pente de e par dex de R_ij {a.split(' ', 1)[1]} ; avec rayon à la BGG : {b}")
    cg = g.loc[(g.sSFR < -11)]
    med = cg.groupby("sample").rij.median()
    print(f"  R_ij médian des satellites éteints : CG4 {med['CG4']:.0f} kpc, Control4C {med['Control4C']:.0f} kpc ;"
          f" e médian CG4 {cg.loc[cg['sample'].eq('CG4'), 'e_dev'].median():.3f},"
          f" Control4C {cg.loc[cg['sample'].eq('Control4C'), 'e_dev'].median():.3f}")


if __name__ == "__main__":
    with np.errstate(invalid="ignore"), contextlib.redirect_stdout(io.StringIO()):
        galaxies, quartets = pairs.aw.load_all_merged()
    hi_part(galaxies, quartets)
    structure_part(galaxies)
