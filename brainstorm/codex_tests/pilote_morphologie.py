"""Reproduit les deux calculs exploratoires du 30 novembre 2026, sans écrire de données.

Depuis CG_3 : python -m cg3 --only codex_pilote_morphologie (ou python brainstorm/codex_tests/pilote_morphologie.py)
Les valeurs citées dans l'article sont écrites dans paper/values/codex_pilote_morphologie.tex.
Entrées : tables gelées du papier II (data/paper2_freeze) et cache VizieR de l'audit DS18
(data/external/cg_gals_audit), copiés depuis CG_Gals et ~/.cache/cg_gals_audit le 4 décembre 2026.
"""

import argparse
import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from astropy.coordinates import angular_separation
from astropy.cosmology import Planck15
from scipy.special import softmax

from cg3 import paths
from cg3.latex_values import ValueStore

CLASSES = ["tardif", "S0", "E"]
GEOMETRY = Path("median_separation/tables")
SEED = 20261130
# Abréviations des clés de valeurs (paper/values) : classes, plans d'appariement, ajustements du gradient.
CLASS_KEYS = {"tardif": "late", "S0": "s0", "E": "e", "absent": "absent"}
DESIGN_KEYS = {"compact_match": "match", "compact_match_sigma": "matchsig"}


def load_satellites(freeze, cache, extend):
    rows = pd.read_csv(freeze / "tables/01_frozen_galaxy_labels.csv",
                       dtype={"objid": str, "dr7objid": str})
    unique = rows.drop_duplicates("objid").set_index("objid")
    photo = pd.read_csv(cache / "photoobjdr7_map.csv", dtype=str).set_index("dr8objid")
    assert photo.index.is_unique and photo.dr7objid.is_unique
    wanted = set(photo.dr7objid) | set(unique.dr7objid.dropna())
    # Octets du ReadMe VizieR J/MNRAS/476/3661 (indices Python à partir de zéro).
    with gzip.open(cache / "ds18/catalog.dat.gz", "rt") as stream:
        records = [(s[:19].strip(), float(s[111:119]), float(s[120:131]))
                   for s in stream if s[:19].strip() in wanted]
    ds = pd.DataFrame(records, columns=["dr7", "T", "p"]).set_index("dr7")
    assert ds.index.is_unique and ds.p.between(0, 1).all()
    initial = photo.dr7objid.reindex(unique.index)
    initial = initial.where(initial.isin(ds.index))
    valid = (unique.sep_arcsec.le(1.5) & unique.bridge_collision.eq(False)
             & unique.dr7objid.isin(ds.index))
    alternate = unique.dr7objid.where(valid)
    both = initial.notna() & alternate.notna()
    assert initial[both].eq(alternate[both]).all()
    selected = initial.fillna(alternate) if extend else initial
    assert selected.dropna().is_unique
    print(f"DS18 : {initial.count()} → {selected.count()} / {len(unique)} galaxies distinctes")
    rows["dr7"] = rows.objid.map(selected)
    rows = rows.join(ds, on="dr7", validate="m:1")
    sat = rows.loc[rows["rank"].gt(1) & rows["sample"].isin(["CG4", "Control4C"])].copy()
    assert sat.groupby("group_uid").size().eq(3).all()
    return sat


def classify(frame, cut):
    return np.select([frame["T"].isna(), frame["T"].gt(0), frame.p.gt(cut)],
                     ["absent", "tardif", "S0"], default="E")


def pair_contrasts(sat, pairs, cut):
    """Écarts de fractions CG4 − 4C par paire appariée ; renvoie {plan: résultats} (fractions, pas points)."""
    results = {}
    counts = pd.crosstab(sat.group_uid, classify(sat, cut)).reindex(
        columns=[*CLASSES, "absent"], fill_value=0)
    for design, group in pairs.groupby("match"):
        left, right = (counts.loc[group[k]].reset_index(drop=True)
                       for k in ["cg_quartet", "control_quartet"])
        assert group.cg_quartet.is_unique and group.control_quartet.is_unique
        def fractions(arm):
            return arm[CLASSES].div(3 - arm.absent, axis=0)
        delta = (fractions(left) - fractions(right)).dropna()
        comp = group.component.reset_index(drop=True).loc[delta.index]
        grouped = delta.groupby(comp)
        sums, sizes = grouped.sum().to_numpy(), grouped.size().to_numpy()
        rng = np.random.default_rng(SEED)
        draws = rng.integers(len(sizes), size=(9999, len(sizes)))
        boot = sums[draws].sum(axis=1) / sizes[draws].sum(axis=1)[:, None]
        print(f"\n{design}, seuil {cut}, {len(delta)}/{len(group)} paires, {len(sizes)} blocs")
        print("Effectifs sur toutes les paires (CG4, 4C) :", left.sum().to_dict(), right.sum().to_dict())
        lo, hi = np.quantile(boot, [.025, .975], axis=0)
        print(pd.DataFrame(100 * np.array([delta.mean(), lo, hi]).T, index=CLASSES,
                           columns=["écart (points)", "bas", "haut"]).round(2))
        # Bornes descriptives pour les quartets observés, avec trois satellites par bras.
        bound = [(left.S0 - right.S0 - right.absent).mean(),
                 (left.S0 + left.absent - right.S0).mean()]
        print("Bornes S0 si les absents sont reclassés :", np.round(100 * np.array(bound) / 3, 2))
        results[design] = dict(pairs=len(delta), total=len(group), blocks=len(sizes), delta=delta.mean(),
                               low=lo, high=hi, s0_bounds=np.array(bound) / 3)
    return results


def gradient_sample(sat, freeze, data):
    selected = (sat["sample"].eq("Control4C") & sat.med_Rij.between(94, 450)
                & sat.mass_valid & sat["T"].notna())
    c = sat.loc[selected].dropna(subset=["host_mass", "logMstar", "z_numeric", "N_Lim"])
    pos = pd.read_csv(data / "Control4C_Gals.csv", dtype={"objid": str},
                      usecols=["objid", "RA", "Dec", "RA_BGG", "Dec_BGG"])
    c = c.merge(pos, on="objid", validate="1:1")
    q = pd.read_csv(freeze / GEOMETRY / "02_quartet_geometry.csv",
                    usecols=["group_uid", "quartet_z"])
    c = c.merge(q, on="group_uid", validate="m:1")
    angle = angular_separation(*np.deg2rad([c.RA, c.Dec, c.RA_BGG, c.Dec_BGG]))
    c["radius"] = angle * Planck15.angular_diameter_distance(c.quartet_z.to_numpy()).to_value("kpc")
    assert c.radius.gt(0).all() and c.N_Lim.gt(0).all()
    c["x"] = np.log2(c.med_Rij / 150)
    c["r"] = np.log2(c.radius / 150)
    c["n"] = np.log2(c.N_Lim)
    c["m"] = c.logMstar - 10.5
    c["z"] = (c.z_numeric - .03) / .01
    c["h"] = c.host_mass - 13
    # Population de standardisation commune aux quatre modèles.
    radial_bounds = []
    for separation in [150, 300]:
        near = c.loc[np.abs(np.log10(c.med_Rij / separation)) <= .10]
        radial_bounds.append(near.radius.quantile([.05, .95]).to_numpy())
    low, high = max(v[0] for v in radial_bounds), min(v[1] for v in radial_bounds)
    target = c.radius.between(low, high)
    print(f"\nGradient 4C : {len(c)} satellites / {c.physical_host_id.nunique()} hôtes.")
    print(f"Standardisation : {target.sum()} satellites, rayon BGG entre {low:.2f} et {high:.2f} kpc.")
    return c, target


def gradient(c, target, cut, adjustments):
    columns = ["x", "m", "z", "h", *adjustments]
    X = sm.add_constant(c[columns], has_constant="add")
    y = pd.Categorical(classify(c, cut), categories=CLASSES).codes
    fit = sm.MNLogit(y, X).fit(disp=False, cov_type="cluster",
                                 cov_kwds={"groups": c.physical_host_id})
    assert fit.mle_retvals["converged"]
    # Standardisation marginale puis méthode delta avec covariance groupée par hôte.
    matrices = [X.loc[target].assign(x=value).to_numpy() for value in [0., 1.]]
    params = fit.params.to_numpy()
    def contrast(vector):
        theta = vector.reshape(params.shape, order="F")
        averages = []
        for matrix in matrices:
            logits = np.column_stack([np.zeros(len(matrix)), matrix @ theta])
            averages.append(softmax(logits, axis=1).mean(axis=0))
        return averages[0] - averages[1]
    param_vector = params.ravel(order="F")  # Ordre des blocs dans cov_params().
    eps = 1e-5
    offsets = np.eye(len(param_vector)) * eps
    jac = np.stack([(contrast(param_vector + v) - contrast(param_vector - v)) / (2 * eps)
                    for v in offsets], axis=1)
    delta = contrast(param_vector)
    se = np.sqrt(np.diag(jac @ fit.cov_params().to_numpy() @ jac.T))
    print(f"Seuil {cut}, termes {columns}")
    print(pd.DataFrame(100 * np.stack([delta, delta - 1.96*se, delta + 1.96*se], axis=1),
                       index=CLASSES, columns=["150 − 300 kpc (points)", "bas", "haut"]).round(2))
    return delta, se


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze", type=Path, default=paths.PAPER2_FREEZE)
    parser.add_argument("--data", type=Path, default=paths.PAPER2_DATA)
    parser.add_argument("--cache", type=Path, default=paths.CG_GALS_AUDIT_CACHE)
    parser.add_argument("--audit-original", action="store_true", help="Utiliser uniquement le pont DS18 du papier II.")
    args = parser.parse_args()
    values = ValueStore("codex_pilote_morphologie", source=__file__)
    sat = load_satellites(args.freeze, args.cache, not args.audit_original)
    pairs = pd.read_csv(args.freeze / GEOMETRY / "02_compact_matched_pair_ids.csv")
    table = pd.crosstab(sat["sample"], classify(sat, .5))
    print(table)
    for sample, row in table.iterrows():
        for cls, count in row.items():
            values.add_count(f"{sample.lower()}_{CLASS_KEYS[cls]}", int(count))
    for cut in [.5, .4, .6]:
        for design, res in pair_contrasts(sat, pairs, cut).items():
            prefix = f"{DESIGN_KEYS[design]}_c{round(cut * 10)}"
            if cut == .5:
                values.add_count(f"{DESIGN_KEYS[design]}_pairs", res["pairs"])
                values.add_count(f"{DESIGN_KEYS[design]}_blocks", res["blocks"])
            for i, cls in enumerate(CLASSES):
                values.add_estimate(f"{prefix}_{CLASS_KEYS[cls]}", res["delta"][cls], res["low"][i], res["high"][i],
                                    2, scale=100, note="points, CG4 - 4C matched pairs")
            values.add(f"{prefix}_s0_bound_low", res["s0_bounds"][0], 2, scale=100)
            values.add(f"{prefix}_s0_bound_high", res["s0_bounds"][1], 2, scale=100)
    c, target = gradient_sample(sat, args.freeze, args.data)
    values.add_count("gradient_satellites", len(c))
    values.add_count("gradient_hosts", c.physical_host_id.nunique())
    values.add_count("gradient_standardised", int(target.sum()))
    for adjust in [[], ["n"], ["r"], ["n", "r"]]:
        delta, se = gradient(c, target, .5, adjust)
        tag = "".join(adjust) or "base"
        for i, cls in enumerate(CLASSES):
            values.add_estimate(f"gradient_{tag}_{CLASS_KEYS[cls]}", delta[i], delta[i] - 1.96 * se[i],
                                delta[i] + 1.96 * se[i], 2, scale=100, note="points, 150 minus 300 kpc")
    values.write()


if __name__ == "__main__":
    main()
