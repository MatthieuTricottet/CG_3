"""Audit du plan CG3.

Depuis CG_3 : python -m cg3 --only codex_audit_plan (ou python brainstorm/codex_tests/audit_plan.py).
Les valeurs citées dans l'article sont écrites dans paper/values/codex_audit_plan.tex.
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.optimize import brentq
from scipy.stats import norm

from cg3 import paths
from cg3.latex_values import ValueStore

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "claude_tests"))
import tour2_controle_positif as pairs

VALUES = ValueStore("codex_audit_plan", source=__file__)
FETCH = paths.WP0_FETCHED
C = 299792.458


def effect(frame, formula, term):
    """Écart en points et IC 95 % avec covariance regroupée par hôte Lim."""
    fit = smf.ols(formula, frame, missing="raise").fit(
        cov_type="cluster", cov_kwds={"groups": frame.host_uid}, use_t=True)
    return (100 * np.r_[fit.params[term], fit.conf_int().loc[term]]).round(1)


def optical(galaxies, nb, tag):
    """Borne Delta/A de la branche optique ; *tag* préfixe les clés de valeurs (paper2 ou parent)."""
    s = galaxies.loc[galaxies["sample"].isin(["CG4", "Control4C"])
                     & galaxies.rij.between(94, 219) & galaxies.rank_dist.gt(1)]
    s = s.merge(nb, on="objid", validate="1:1")
    s = s.loc[s.zsrc_self.isin(pairs.SPEC_SRC)].dropna(
        subset=["gzd_disturbed", "lgm", "lrij", "lnel", "logM180", "lrbgg", "z"])
    s["p30"] = s.rp_phys.lt(30).astype(int)
    print("Paire projetée concordante parmi les satellites analysables :")
    counts = s.groupby("sample").p30.agg(["sum", "size"])
    print(counts)
    for sample, key in (("CG4", "cg4"), ("Control4C", "control")):
        VALUES.add_count(f"{tag}_p30_{key}", int(counts.loc[sample, "sum"]))
        VALUES.add_count(f"{tag}_satellites_{key}", int(counts.loc[sample, "size"]))
    form = "p30 ~ is_cg + lrij + lgm + lnel + logM180 + lrbgg + z"
    print("Écart ajusté de fréquence P30 (pts)", effect(s, form, "is_cg"))
    VALUES.add_estimate(f"{tag}_p30_excess", *effect(s, form, "is_cg"), 1, note="points")
    # Delta et A utilisent les mêmes hôtes et le même score, sans ajuster sur theta_nn.
    # A compare P30 aux satellites sans voisin majeur projeté à moins de 100 kpc.
    covariates = ["lrij", "lgm", "lnel", "logM180", "lrbgg", "z"]
    cal = s.loc[s.p30.eq(1) | s.rp_any.ge(100)]
    print("Calibration P30 / sans voisin : ", len(cal[cal.p30.eq(1)]), len(cal[cal.p30.eq(0)]))
    VALUES.add_count(f"{tag}_calibration_p30", len(cal[cal.p30.eq(1)]))
    VALUES.add_count(f"{tag}_calibration_isolated", len(cal[cal.p30.eq(0)]))
    host_ids = pd.Index(s.host_uid.unique())
    n_host = len(host_ids)
    rng = np.random.default_rng(20261130)
    weights = rng.multinomial(n_host, np.full(n_host, 1/n_host), size=3999)
    def bootstrap_term(frame, columns):
        X = np.column_stack((np.ones(len(frame)), frame[columns].to_numpy()))
        y = frame.gzd_disturbed.to_numpy()
        # Statistiques suffisantes par hôte pour rééchantillonner les deux modèles ensemble.
        G = len(columns) + 1
        XtX = np.zeros((n_host, G, G))
        Xty = np.zeros((n_host, G))
        for host, rows in frame.groupby("host_uid").indices.items():
            i = host_ids.get_loc(host)
            XtX[i] = X[rows].T @ X[rows]
            Xty[i] = X[rows].T @ y[rows]
        lhs = (weights @ XtX.reshape(n_host, -1)).reshape(-1, G, G)
        rhs = weights @ Xty
        draws = np.linalg.solve(lhs, rhs[:, :, None])[:, 1, 0]
        return np.linalg.lstsq(X, y, rcond=None)[0][1], draws
    delta, d_draws = bootstrap_term(s, ["is_cg", *covariates])
    amplitude, a_draws = bootstrap_term(cal, ["p30", "is_cg", *covariates])
    print("Hôtes, Delta et A en points et IC bootstrap bilatéraux", n_host,
          100*np.r_[delta, np.quantile(d_draws, [.025, .975])],
          100*np.r_[amplitude, np.quantile(a_draws, [.025, .975])])
    VALUES.add_count(f"{tag}_hosts", n_host)
    VALUES.add_estimate(f"{tag}_delta", delta, *np.quantile(d_draws, [.025, .975]), 2, scale=100,
                        note="points, GZ DESI 1 - MNo, CG4 - Control4C")
    VALUES.add_estimate(f"{tag}_amplitude", amplitude, *np.quantile(a_draws, [.025, .975]), 2, scale=100,
                        note="points, P30 calibration")
    def upper_score(u):
        # Inversion de Wald jointe (type Fieller), seuil unilatéral fixé à 95 %.
        se = np.std(d_draws-u*a_draws, ddof=1)
        return delta-u*amplitude + norm.ppf(.95)*se
    if upper_score(0) >= 0 and upper_score(1) < 0:
        bound = brentq(upper_score, 0, 1)
        print("Borne supérieure unilatérale sur Delta/A :", bound)
        VALUES.add(f"{tag}_bound", bound, 3, note="one-sided 95 percent upper bound on Delta/A")
        VALUES.add_percent(f"{tag}_bound_percent", bound)
    else:
        print("Pas de borne supérieure intérieure identifiable par ce test sur [0, 1].")


def exact_cores(galaxies):
    pc = pd.read_csv(paths.PARENT_GALAXIES, dtype={"objid": str})
    elig = pc.loc[pc.M_r.le(pc.M_BGG + 3) & pc.Group.ne(3688)].sort_values(["Group", "rank_dist"])
    cores = elig.groupby("Group").head(4)
    members = cores.groupby("Group").objid.agg(frozenset)
    registered = galaxies.groupby("quartet_uid").objid.agg(frozenset)
    assert len(members) == 764 and members.map(len).eq(4).all() and registered.is_unique
    mapping = members.map(pd.Series(registered.index, index=registered))
    unseen = cores.loc[cores.Group.isin(mapping.index[mapping.isna()])]
    extra = pairs.vg.build_quartet_geometry(unseen)
    print("Cœurs sans quartet WP0, total et dans 94–219 kpc :", len(extra), extra.rij.between(94, 219).sum())
    VALUES.add_count("parent_cores", len(members))
    VALUES.add_count("parent_unseen_cores", len(extra))
    VALUES.add_count("parent_unseen_window", int(extra.rij.between(94, 219).sum()))
    g = galaxies.loc[galaxies.quartet_uid.isin(mapping.dropna())]
    verified = g.loc[g.rij.between(94, 219)].groupby("sample").quartet_uid.nunique()
    print("Quartets d'identité vérifiée dans 94–219 kpc", verified.to_dict())
    VALUES.add_count("parent_window_cg4", verified["CG4"])
    VALUES.add_count("parent_window_control", verified["Control4C"])
    return g


def radio(galaxies, quartets):
    pc = pd.read_csv(paths.PARENT_GALAXIES, dtype={"objid": str},
                     usecols=["objid", "z", "zobs"])
    gs = galaxies.loc[galaxies["sample"].isin(["CG4", "Control4C"]),
                      ["quartet_uid", "sample", "objid", "z"]]
    gs = gs.merge(pc, on="objid", how="left", suffixes=("", "_pc"), validate="m:1")
    assert np.allclose(gs.z, gs.z_pc) and gs.zobs.notna().all()
    offsets = (C*(gs.z-gs.zobs)).groupby(gs["sample"]).median()
    print("Médiane de c(z-zobs) [km/s]", offsets)
    VALUES.add("velocity_offset_median_cg4", offsets["CG4"], 0, note="km/s, c(z - zobs)")
    VALUES.add("velocity_offset_median_control", offsets["Control4C"], 0, note="km/s, c(z - zobs)")
    keys = pd.read_csv(FETCH / "gal_coord_key.tsv", sep="\t", dtype=str)
    sources = gs.merge(keys, on="objid", validate="m:1")
    rings = pd.read_csv(FETCH / "fashi_sky_density.csv")
    q = quartets.loc[quartets["sample"].isin(["CG4", "Control4C"])].merge(
        rings, on="quartet_uid", how="left", validate="1:1")
    q["ALF"] = q.in_alfalfa
    q["FAS"] = q.Dec_c.ge(30) & q.fashi_n_ring_2deg.ge(5)
    window = q.rij.between(94, 219)
    print("Quartets dans les masques approchés des deux relevés (94–219 kpc)")
    print(q.loc[window].groupby(["sample", "ALF", "FAS"]).size())
    for name, file, sid, vel, mass in [
        ("ALF", "alfalfa_gal90.tsv", "AGC", "Vhel", "logMHI"),
        ("FAS", "fashi_gal90.tsv", "FASHI", "cz", "logMass"),
    ]:
        data = pd.read_csv(FETCH / file, sep="\t")
        v = data.merge(sources, left_on="_1", right_on="coord_key", suffixes=("_radio", ""))
        v = v.loc[v[mass].notna() & v[sid].notna() & v._r.le(90)].copy()
        for zcol in ["z", "zobs"]:
            chosen = v.loc[(v[vel]-C*v[zcol]).abs().le(300)]
            det = q.quartet_uid.isin(chosen.quartet_uid)
            q["det"] = det.astype(int)
            sample = q.loc[window & q[name]].dropna(subset=["lrij", "logMstar_q", "lnel", "zq"])
            contrast = effect(sample, "det ~ is_cg + lrij + logMstar_q + lnel + zq", "is_cg")
            detections = sample.groupby("sample").det.agg(["sum", "size"])
            print(name, zcol, detections.to_dict("index"), "contraste en points", contrast)
            prefix = f"radio_{name.lower()}_{zcol}"
            for group, key in (("CG4", "cg4"), ("Control4C", "control")):
                VALUES.add_count(f"{prefix}_detected_{key}", int(detections.loc[group, "sum"]))
                VALUES.add_count(f"{prefix}_quartets_{key}", int(detections.loc[group, "size"]))
            VALUES.add_estimate(f"{prefix}_contrast", *contrast, 1, note="detection points, CG4 - Control4C")
            # Pour la pente, reprendre le domaine géométrique du calcul publié dans le fil.
            mask = q.ALF if name == "ALF" else q.Dec_c.ge(30)
            all_sizes = q.loc[mask].dropna(subset=["logM180", "lrij", "logMstar_q", "zq"])
            slope = effect(all_sizes, "det ~ logM180 + lrij + logMstar_q + zq", "lrij")
            print("Pente en points/dex", slope)
            VALUES.add_estimate(f"{prefix}_slope", *slope, 1, note="detection points per dex of R_ij")


if __name__ == "__main__":
    with np.errstate(invalid="ignore"):
        galaxies, quartets = pairs.aw.load_all_merged()
    nb = pairs.voisins(galaxies.drop_duplicates("objid"), pairs.lire_lim())
    print("Échantillon de référence du papier II")
    optical(galaxies, nb, "paper2")
    print("Cœurs parents retrouvés exactement dans WP0")
    optical(exact_cores(galaxies), nb, "parent")
    radio(galaxies, quartets)
    VALUES.write()
