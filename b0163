"""Audit du plan CG3. Depuis CG_3 : ../CG_Gals/.venv_clean/bin/python codex_tests/audit_plan.py"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.optimize import brentq
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "claude_tests"))
import tour2_controle_positif as pairs

FETCH = ROOT / "gemini_tests/wp0_fetched"
C = 299792.458


def effect(frame, formula, term):
    """Écart en points et IC 95 % avec covariance regroupée par hôte Lim."""
    fit = smf.ols(formula, frame, missing="raise").fit(
        cov_type="cluster", cov_kwds={"groups": frame.host_uid}, use_t=True)
    return (100 * np.r_[fit.params[term], fit.conf_int().loc[term]]).round(1)


def optical(galaxies, nb):
    s = galaxies.loc[galaxies["sample"].isin(["CG4", "Control4C"])
                     & galaxies.rij.between(94, 219) & galaxies.rank_dist.gt(1)]
    s = s.merge(nb, on="objid", validate="1:1")
    s = s.loc[s.zsrc_self.isin(pairs.SPEC_SRC)].dropna(
        subset=["gzd_disturbed", "lgm", "lrij", "lnel", "logM180", "lrbgg", "z"])
    s["p30"] = s.rp_phys.lt(30).astype(int)
    print("Paire projetée concordante parmi les satellites analysables :")
    print(s.groupby("sample").p30.agg(["sum", "size"]))
    form = "p30 ~ is_cg + lrij + lgm + lnel + logM180 + lrbgg + z"
    print("Écart ajusté de fréquence P30 (pts)", effect(s, form, "is_cg"))
    # Delta et A utilisent les mêmes hôtes et le même score, sans ajuster sur theta_nn.
    # A compare P30 aux satellites sans voisin majeur projeté à moins de 100 kpc.
    covariates = ["lrij", "lgm", "lnel", "logM180", "lrbgg", "z"]
    cal = s.loc[s.p30.eq(1) | s.rp_any.ge(100)]
    print("Calibration P30 / sans voisin : ", len(cal[cal.p30.eq(1)]), len(cal[cal.p30.eq(0)]))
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
    def upper_score(u):
        # Inversion de Wald jointe (type Fieller), seuil unilatéral fixé à 95 %.
        se = np.std(d_draws-u*a_draws, ddof=1)
        return delta-u*amplitude + norm.ppf(.95)*se
    if upper_score(0) >= 0 and upper_score(1) < 0:
        print("Borne supérieure unilatérale sur Delta/A :", brentq(upper_score, 0, 1))
    else:
        print("Pas de borne supérieure intérieure identifiable par ce test sur [0, 1].")


def exact_cores(galaxies):
    pc = pd.read_csv(ROOT / "paper 2 data/PC_Gals.csv", dtype={"objid": str})
    elig = pc.loc[pc.M_r.le(pc.M_BGG + 3) & pc.Group.ne(3688)].sort_values(["Group", "rank_dist"])
    cores = elig.groupby("Group").head(4)
    members = cores.groupby("Group").objid.agg(frozenset)
    registered = galaxies.groupby("quartet_uid").objid.agg(frozenset)
    assert len(members) == 764 and members.map(len).eq(4).all() and registered.is_unique
    mapping = members.map(pd.Series(registered.index, index=registered))
    unseen = cores.loc[cores.Group.isin(mapping.index[mapping.isna()])]
    extra = pairs.vg.build_quartet_geometry(unseen)
    print("Cœurs sans quartet WP0, total et dans 94–219 kpc :", len(extra), extra.rij.between(94, 219).sum())
    g = galaxies.loc[galaxies.quartet_uid.isin(mapping.dropna())]
    print("Quartets d'identité vérifiée dans 94–219 kpc", g.loc[g.rij.between(94,219)]
          .groupby("sample").quartet_uid.nunique().to_dict())
    return g


def radio(galaxies, quartets):
    pc = pd.read_csv(ROOT / "paper 2 data/PC_Gals.csv", dtype={"objid": str},
                     usecols=["objid", "z", "zobs"])
    gs = galaxies.loc[galaxies["sample"].isin(["CG4", "Control4C"]),
                      ["quartet_uid", "sample", "objid", "z"]]
    gs = gs.merge(pc, on="objid", how="left", suffixes=("", "_pc"), validate="m:1")
    assert np.allclose(gs.z, gs.z_pc) and gs.zobs.notna().all()
    print("Médiane de c(z-zobs) [km/s]", (C*(gs.z-gs.zobs)).groupby(gs["sample"]).median())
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
            print(name, zcol, sample.groupby("sample").det.agg(["sum", "size"]).to_dict("index"),
                  "contraste en points", contrast)
            # Pour la pente, reprendre le domaine géométrique du calcul publié dans le fil.
            mask = q.ALF if name == "ALF" else q.Dec_c.ge(30)
            all_sizes = q.loc[mask].dropna(subset=["logM180", "lrij", "logMstar_q", "zq"])
            print("Pente en points/dex", effect(
                all_sizes, "det ~ logM180 + lrij + logMstar_q + zq", "lrij"))


if __name__ == "__main__":
    with np.errstate(invalid="ignore"):
        galaxies, quartets = pairs.aw.load_all_merged()
    nb = pairs.voisins(galaxies.drop_duplicates("objid"), pairs.lire_lim())
    print("Échantillon de référence du papier II")
    optical(galaxies, nb)
    print("Cœurs parents retrouvés exactement dans WP0")
    optical(exact_cores(galaxies), nb)
    radio(galaxies, quartets)
