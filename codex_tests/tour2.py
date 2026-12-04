"""Recalculs hors ligne pour la deuxième contribution Codex à brainstorm.md.

Depuis CG_3 : ../CG_Gals/.venv_clean/bin/python codex_tests/tour2.py
Les identifiants catalogue sont lus sous forme de chaînes.
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "gemini_tests"))
import verif_donnees_gemini as geom
from analyse_wp0_complete import load_all_merged

DATA = ROOT / "paper 2 data"
FROZEN = ROOT.parent / "CG_Gals/results/referee_freeze_20261120"


def linear_contrast(fit, weights):
    vector = np.zeros(len(fit.params))
    for name, weight in weights.items():
        vector[fit.params.index.get_loc(name)] = weight
    test = fit.t_test(vector)
    return np.r_[test.effect, test.conf_int().ravel()]


def structural(gals):
    frozen = pd.read_csv(FROZEN / "tables/01_frozen_galaxy_labels.csv", dtype={"objid": str})
    keys = ["sample", "objid"]
    sat = gals.loc[(gals.rank_dist > 1) & gals["sample"].isin(["CG4", "Control4C"])
                   & gals.rij.between(94, 219)].copy()
    sat = sat.merge(frozen[keys + ["quenched", "group_uid", "physical_host_id", "ssfr_valid"]],
                    on=keys, validate="1:1")
    assert (sat.host_pc.astype(int).astype(str).radd("Lim:") == sat.physical_host_id).all()
    common = sat[["sSFR", "d4000_n", "h_alpha_eqw", "lgm", "logM180", "lrij", "lnel", "lrbgg", "ltnn", "z"]].notna().all(axis=1)
    sat["fixed"] = (sat.sSFR < -11).where(sat.sSFR.notna()).astype(float)
    sat["paperII"] = sat.quenched.where(sat.ssfr_valid)
    sat["old"] = (sat.d4000_n >= 1.6).where(sat.d4000_n.notna()).astype(float)
    sat["weakHa"] = (sat.h_alpha_eqw >= -3).where(sat.h_alpha_eqw.notna()).astype(float)
    covars = "lrij + lgm + lnel + logM180 + lrbgg + z + ltnn"
    print("Interaction. Chaque ligne donne CG−4C pour Q=1, Q=0, puis leur différence [IC 95 %].")
    for y, classifier in [("e_dev", "fixed"), ("e", "fixed"), ("e_dev", "paperII"),
                          ("e_dev", "old"), ("e_dev", "weakHa"), ("RR", "fixed")]:
        d = sat.loc[common].dropna(subset=[y, classifier]).copy()
        d["Q"] = d[classifier]
        assert d[y].between(0, 1).all() and d.Q.isin([0, 1]).all()
        # Saturer les pentes en Q reproduit les ajustements séparés, en estimant leur covariance.
        fit = smf.ols(f"{y} ~ Q * (is_cg + {covars})", d).fit(
            cov_type="cluster", cov_kwds={"groups": d.physical_host_id}, use_t=True)
        effects = [linear_contrast(fit, w) for w in
                   [{"is_cg": 1, "Q:is_cg": 1}, {"is_cg": 1}, {"Q:is_cg": 1}]]
        print(y, classifier, len(d), d.physical_host_id.nunique(),
              pd.crosstab(d.is_cg, d.Q).to_numpy().tolist(), np.round(effects, 4).tolist())

    # Comparaison de contrôle : poids égal à chaque paire, même appariement que le papier II.
    pairs = pd.read_csv(FROZEN / "median_separation/tables/02_compact_matched_pair_ids.csv")
    pairs = pairs.query("match == 'compact_match'").reset_index(drop=True)
    # Les bornes exactes des appariements de l'article peuvent différer des bornes arrondies.
    missing = (set(pairs.cg_quartet) | set(pairs.control_quartet)) - set(sat.group_uid)
    assert not missing, missing
    quiescent = sat.loc[common & sat.fixed.eq(1)].groupby("group_uid").e_dev.mean()
    d = pd.DataFrame({"delta": pairs.cg_quartet.map(quiescent) - pairs.control_quartet.map(quiescent),
                      "component": pairs.component}).dropna()
    blocks = d.groupby("component").delta.agg(["sum", "count"])
    rng = np.random.default_rng(20261130)
    draws = rng.integers(len(blocks), size=(9999, len(blocks)))
    b = blocks["sum"].to_numpy()[draws].sum(axis=1) / blocks["count"].to_numpy()[draws].sum(axis=1)
    print("Paires avec éteints dans les deux bras", len(d), "blocs", len(blocks),
          np.round(np.r_[d.delta.mean(), np.quantile(b, [.025, .975])], 4))


def sky_vectors(ra, dec):
    ra, dec = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack((np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)))


def identify_neighbours(groups, lim):
    """Identifier tous les voisins compatibles dans 3 theta_G et leur hôte Lim."""
    xyz = sky_vectors(lim[3], lim[4])
    tree = cKDTree(xyz)
    centres = sky_vectors(groups.RA_c, groups.Dec_c)
    radii = 2*np.sin(1.5*groups.theta_G_arcsec.to_numpy()/206264.8)
    candidates = tree.query_ball_point(centres, radii)
    obj_to_logL = dict(zip(lim[1], lim[12]))
    assert all(ids.issubset(obj_to_logL.keys()) for ids in groups.ids)
    flags = []
    for (host, g), idx in zip(groups.iterrows(), candidates):
        cand = lim.iloc[idx]
        dv = np.abs(geom.C_KMS*(cand[7]-g.zq)/(1+g.zq))
        cut = max(obj_to_logL[o] for o in g.ids)-1.2
        kept = cand.loc[(~cand[1].isin(g.ids)) & (cand[12] >= cut) & (dv <= 1000)]
        assert kept[2].gt(0).all()
        inside = kept[2].eq(host)
        spec = ~kept[10].isin([3, 4])
        flags.append([inside.any(), (~inside).any(), (inside & spec).any(), (~inside & spec).any()])
    names = ["internal", "external", "internal_spec", "external_spec"]
    flags = pd.DataFrame(flags, index=groups.index, columns=names, dtype=int)
    assert (flags[names[:2]].any(axis=1) == (groups.theta_ratio_dv < 3)).all()
    return groups.join(flags)


def parent_cores(gals, quartets):
    pc = pd.read_csv(DATA / "PC_Gals.csv", dtype={"objid": str})
    eligible = pc.loc[pc.M_r <= pc.M_BGG + 3].sort_values(["Group", "rank_dist"])
    cores = eligible.groupby("Group").head(4).copy()
    assert cores.groupby("Group").size().eq(4).all() and cores.objid.is_unique
    keys = gals.groupby("quartet_uid").objid.agg(frozenset)
    assert keys.is_unique
    groups = cores.groupby("Group").objid.agg(frozenset).to_frame("ids")
    groups["uid"] = groups.ids.map(pd.Series(keys.index, index=keys))
    groups["origin"] = groups.uid.str.split("_").str[0].fillna("other")
    print("Parents et origine", groups.origin.value_counts().to_dict())
    # Réutiliser les mesures sur les memberships exactement identiques, recalculer les autres.
    geometry_cols = ["rij", "theta_G_arcsec", "RA_c", "Dec_c", "zq"]
    props = geometry_cols + ["theta_ratio_dv", "n_elig", "logM180"]
    known = groups[["uid"]].join(quartets.set_index("quartet_uid")[props], on="uid")
    rem = cores.loc[cores.Group.isin(groups.index[groups.uid.isna()])]
    q = geom.build_quartet_geometry(rem)
    lim = pd.read_csv(DATA / "SDSS(L) galaxy.dat", sep=r"\s+", header=None, comment="#",
                      usecols=[1, 2, 3, 4, 7, 10, 12], dtype={1: str})
    lim = lim.loc[lim[7] <= .06]
    iso = geom.compute_isolation_ratio(q, rem, *(lim[k].to_numpy() for k in [3, 4, 7, 12, 1]))
    new = q[geometry_cols].join(iso[["theta_ratio_dv"]])
    new["n_elig"] = eligible.groupby("Group").size()
    new["logM180"] = pc.groupby("Group").logM_180.first()
    known.loc[new.index, props] = new[props]
    assert known[props].notna().all().all()
    groups = groups.join(known[props])
    # Les hôtes du papier II ont une classification avant et après récupération DR7.
    frozen = pd.read_csv(FROZEN / "tables/01_frozen_galaxy_labels.csv", dtype={"objid": str})
    for col in ["original_label", "frozen_label"]:
        assert frozen.groupby("objid")[col].nunique().max() == 1
    labels = frozen.drop_duplicates("objid").set_index("objid")
    sdss = pd.read_pickle(DATA / "processed_sample.pkl")["SDSS_withAGN"].copy()
    sdss.index = sdss.objid.astype(str)
    assert sdss.index.is_unique
    fallback = pd.Series(np.select([sdss.p_E.gt(.5), sdss.p_S.gt(.5)], ["E", "S"], default="?"),
                         index=sdss.index)
    sat = cores.loc[cores.rank_dist > 1].copy()
    assert sat.groupby("Group").size().eq(3).all()
    for col in ["original_label", "frozen_label"]:
        values = sat.objid.map(labels[col]).fillna(sat.objid.map(fallback))
        sat[col] = values.map({"E": 1., "S": 0.})
        groups[col] = sat.groupby("Group")[col].mean()
    groups["n_classified"] = sat.groupby("Group").frozen_label.count()
    # Lim 3688 a un redshift aberrant signalé dans le papier II.
    return identify_neighbours(groups.drop(index=3688), lim)


def cell_audit(d):
    # Reconstruire le calcul de Gemini avec les mêmes bornes ; séparer calcul des
    # effectifs et affectation des poids pour mettre en évidence l'effet du clipping.
    yes, no = d[d.iso == 1], d[d.iso == 0]
    cols = ["lr", "ln"]
    edges = []
    for key in cols:
        bounds = yes[key].quantile(np.linspace(0, 1, 5)).to_numpy()
        bounds[[0, -1]] += [-1e-6, 1e-6]
        edges.append(np.unique(bounds))
    ha, hb = [np.histogramdd(x[cols].to_numpy(), bins=edges)[0] for x in [yes, no]]
    shared = (ha > 0) & (hb > 0)
    weights = np.divide(ha, hb, out=np.zeros_like(ha), where=shared)
    def cell_idx(frame):
        return tuple(np.clip(np.digitize(frame[k], bins) - 1, 0, len(bins)-2)
                     for k, bins in zip(cols, edges))
    in_box = np.logical_and.reduce([no[k].between(b[0], b[-1]) for k, b in zip(cols, edges)])
    a, b = shared[cell_idx(yes)], weights[cell_idx(no)]
    for label, w in [("avec clipping", b), ("support strict", b*in_box)]:
        delta = np.average(yes.original_label, weights=a) - np.average(no.original_label, weights=w)
        print(label, "isolés et témoins pondérés", a.sum(), (w > 0).sum(),
              "hors support avec poids positif", ((w > 0)&~in_box).sum(), "écart", round(100*delta, 2))


def isolation(groups):
    d = groups.loc[(groups.rij <= 450) & (groups.n_elig >= 5)].copy()
    d["lr"] = np.log10(d.rij)
    d["ln"] = np.log10(d.n_elig)
    d["iso"] = (d.theta_ratio_dv >= 3).astype(int)
    ctrl = d.loc[d.origin == "Control4C"].dropna(subset=["original_label"])
    cell_audit(ctrl)
    for kind in ["original_label", "frozen_label"]:
        for label, data in [("4C", d[d.origin == "Control4C"]), ("4C+CG exacts", d[d.origin != "other"]),
                            ("parent", d)]:
            v = data.dropna(subset=[kind])
            fit = smf.ols(f"{kind} ~ iso + lr + ln + logM180", v).fit(cov_type="HC3", use_t=True)
            print(kind, label, "iso/tous", v.iso.sum(), len(v),
                  np.round(100*linear_contrast(fit, {"iso": 1}), 2))
    v = d.dropna(subset=["frozen_label"])
    print("Voisins dans le parent", v.groupby(["internal", "external"]).frozen_label.agg(["size", "mean"]))
    print("Si les voisins z_src 3/4 sont omis", pd.crosstab(v.internal_spec, v.external_spec).to_numpy().tolist())
    fit = smf.ols("frozen_label ~ internal * external + lr + ln + logM180", v).fit(
        cov_type="HC3", use_t=True)
    for term in ["internal", "external", "internal:external"]:
        print(term, np.round(100*linear_contrast(fit, {term: 1}), 2))
    print("Externe seul moins interne seul", np.round(100*linear_contrast(
        fit, {"external": 1, "internal": -1}), 2))
    print("Géométrie admissible, puis nombre de satellites classés",
          len(d), d.n_classified.value_counts().sort_index().to_dict())
    complete = v.loc[v.n_classified.eq(3)]
    for label, data in [("4C", complete[complete.origin == "Control4C"]), ("parent", complete)]:
        fit = smf.ols("frozen_label ~ iso + lr + ln + logM180", data).fit(cov_type="HC3", use_t=True)
        print("Trois étiquettes requises", label, data.iso.sum(), len(data),
              np.round(100*linear_contrast(fit, {"iso": 1}), 2))

    # Les deux estimations d'isolement partagent des hôtes. Tirer une fois chaque
    # échantillon parent et en extraire son sous-échantillon témoin à chaque tirage.
    X = np.column_stack((np.ones(len(v)), v[["iso", "lr", "ln", "logM180"]].to_numpy()))
    y = v.frozen_label.to_numpy()
    is_ctrl = v.origin.eq("Control4C").to_numpy()
    def coefficient(indices):
        return np.linalg.lstsq(X[indices], y[indices], rcond=None)[0][1]
    def change(indices):
        return coefficient(indices) - coefficient(indices[is_ctrl[indices]])
    rng = np.random.default_rng(764)
    point = change(np.arange(len(v)))
    draws = [change(rng.integers(len(v), size=len(v))) for _ in range(3999)]
    print("Variation parent moins 4C (mêmes tirages d'hôtes)",
          np.round(100*np.r_[point, np.quantile(draws, [.025, .975])], 2))


if __name__ == "__main__":
    with np.errstate(invalid="ignore"):  # Le chargeur calcule aussi des indices MgFe inutilisés ici.
        galaxies, quartets = load_all_merged()
    structural(galaxies)
    isolation(parent_cores(galaxies, quartets))
