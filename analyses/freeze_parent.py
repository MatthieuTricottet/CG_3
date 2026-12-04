"""Build the R-2026-04 parent tables from the local SDSS and WP0 snapshots."""

import hashlib
import json
from pathlib import Path
import sys
import tempfile

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.parent_sample import census_tables, historical_membership, radio_associations, select_members

# Use the same geometry and Lim neighbour search as the WP0 / isolation pilots.
sys.path.insert(0, str(paths.BRAINSTORM_DIR / "codex_tests"))
from tour2 import geom, identify_neighbours


def build_freeze():
    pc = pd.read_csv(paths.PARENT_GALAXIES, dtype={"objid": str, "specobjid": str})
    members, n_elig = select_members(pc)
    archive = pd.read_csv(paths.WP0_GALAXIES_MASTER, dtype={"objid": str},
                          usecols=["quartet_uid", "sample", "objid", "rij"])
    cores = geom.build_quartet_geometry(members)[["rij", "RA_c", "Dec_c", "theta_G_arcsec", "zq"]]
    cores = cores.join(n_elig).join(historical_membership(members, archive))
    wp0_sizes = pd.read_csv(paths.WP0_QUARTETS_MASTER).set_index("quartet_uid").rij
    exact = cores[cores.exact_uid.notna()]
    np.testing.assert_allclose(exact.rij, exact.exact_uid.map(wp0_sizes), rtol=1e-8)
    cores["in_window"] = cores.rij.between(94, 219)
    cores["in_isolation_domain"] = cores.rij.le(450) & n_elig.ge(5)
    cores["logM180"] = members.groupby("Group").logM_180.first()

    lim = pd.read_csv(paths.LIM_GALAXIES, sep=r"\s+", comment="#", header=None,
                      usecols=[0, 1, 2, 3, 4, 7, 10, 12], dtype={1: str})
    lim = lim.loc[lim[7].le(.06)]
    # PC retains the Lim row ID, which also resolves repeated SDSS survey IDs.
    provenance = lim.set_index(0, verify_integrity=True)
    if not (members.Id.map(provenance[1]).eq(members.objid) & members.Id.map(provenance[2]).eq(members.Group)).all():
        raise ValueError("Optical object or host disagrees with the source Lim row")
    members["z_src"] = members.Id.map(provenance[10]).astype(int)
    members["has_spec_z"] = members.z_src.isin([0, 1, 2, 5, 6])
    cores["ids"] = members.groupby("Group").objid.agg(frozenset)
    iso = geom.compute_isolation_ratio(cores, members, *(lim[k].to_numpy() for k in [3, 4, 7, 12, 1]))
    cores = identify_neighbours(cores.join(iso.theta_ratio_dv), lim).drop(columns="ids")

    # Use the per-object Paper II consensus and the same uncovered-object fallback as the isolation pilot.
    labels = pd.read_csv(paths.FROZEN_GALAXY_LABELS, dtype={"objid": str},
                         usecols=["objid", "frozen_label"]).drop_duplicates().set_index("objid")
    old = pd.read_pickle(paths.PROCESSED_SAMPLE)["SDSS_withAGN"]
    fallback = pd.Series(np.select([old.p_E.gt(.5), old.p_S.gt(.5)], ["E", "S"], default="missing"),
                         index=old.objid.astype(str))
    members["es_label"] = members.objid.map(labels.frozen_label).fillna(members.objid.map(fallback))
    members["log_mass"] = members.lgm_tot_p50.where(np.isfinite(members.lgm_tot_p50) & members.lgm_tot_p50.gt(0))
    keys = pd.read_csv(paths.WP0_FETCHED / "gal_coord_key.tsv", sep="\t", dtype=str)
    members = members.merge(keys, how="left", on="objid", validate="1:1")
    members["coord_target"] = members.coord_key.notna()
    gz = pd.read_csv(paths.WP0_FETCHED / "gz_desi.tsv", sep="\t", usecols=["_1", "_r", "MNo"])
    gz = gz[gz["_r"].between(0, 3)].sort_values("_r", kind="stable").drop_duplicates("_1").set_index("_1")
    score = members.coord_key.map(gz.MNo)
    members["disturbance"] = (1 - score).where(score.between(0, 1))
    members["primary_complete"] = members.has_spec_z & members.log_mass.notna() & members.disturbance.notna()
    tr = pd.read_csv(paths.WP0_FETCHED / "ls_dr9_tractor.csv", dtype={"objid": str}).set_index("objid")
    targets = archive.loc[archive["sample"].isin(["CG4", "CG4_Split"]) | archive.rij.le(219), "objid"]
    members["tractor_target"] = members.objid.isin(targets)
    members["tractor_type"] = members.objid.map(tr.type)
    eps = np.hypot(tr.shape_e1, tr.shape_e2)
    free = tr.type.isin(["SER", "DEV", "EXP"]) & tr.shape_r.gt(0) & eps.between(0, 1, inclusive="left")
    members["tractor_shape"] = members.objid.isin(tr.index[free])

    cores["n_coord_target"] = members.groupby("Group").coord_target.sum()
    for survey, sid, vel, mass in (("alfalfa", "AGC", "Vhel", "logMHI"), ("fashi", "FASHI", "cz", "logMass")):
        data = pd.read_csv(paths.WP0_FETCHED / f"{survey}_gal90.tsv", sep="\t", dtype={sid: str})
        candidates = radio_associations(members, data, sid, vel, mass)
        by_source = candidates.groupby(["Group", sid]).size().rename("anchors").reset_index()
        cores[f"{survey}_ids"] = by_source.groupby("Group")[sid].agg("|".join)
        cores[f"{survey}_ambiguous_ids"] = by_source[by_source.anchors.gt(1)].groupby("Group")[sid].agg("|".join)
        counts = candidates.groupby("Group")[sid].nunique().reindex(cores.index, fill_value=0)
        # A partial roster can establish a hit, but cannot establish a zero for the whole core.
        cores[f"n_{survey}"] = counts.where(cores.n_coord_target.eq(4) | counts.gt(0)).astype("Int64")
        members[f"{survey}_ids"] = members.objid.map(candidates.groupby("objid")[sid].agg("|".join))

    roster = members.pivot(index="Group", columns="core_rank", values="objid")
    roster.columns = ["bgg_objid", "sat1_objid", "sat2_objid", "sat3_objid"]
    cores = cores.join(roster)
    satellites = members[members.core_rank.gt(1)].copy()
    cores["n_es"] = satellites.es_label.isin(["E", "S"]).groupby(satellites.Group).sum()
    satellites = satellites.join(cores[["sample", "in_window"]], on="Group")
    columns = ["Group", "core_rank", "rank_dist", "sample", "in_window", "objid", "specobjid", "RA", "Dec", "M_r",
               "z", "zobs", "z_src", "has_spec_z", "log_mass", "es_label", "coord_target", "disturbance",
               "primary_complete", "tractor_target", "tractor_type", "tractor_shape", "alfalfa_ids", "fashi_ids"]
    satellites = satellites[columns].sort_values(["Group", "core_rank"])
    attrition, isolation = census_tables(cores, satellites)
    return {paths.PARENT_CORES: cores.reset_index(), paths.PARENT_SATELLITES: satellites,
            paths.PARENT_ATTRITION: attrition, paths.PARENT_ISOLATION: isolation}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    tables = build_freeze()
    frozen_inputs = [paths.PARENT_GALAXIES, paths.LIM_GALAXIES, paths.FROZEN_GALAXY_LABELS, paths.PROCESSED_SAMPLE,
                     paths.WP0_GALAXIES_MASTER, paths.WP0_QUARTETS_MASTER, paths.PROJECT_ROOT / "requirements.lock",
                     *(paths.WP0_FETCHED / name for name in ("gal_coord_key.tsv", "gz_desi.tsv", "ls_dr9_tractor.csv",
                                                              "alfalfa_gal90.tsv", "fashi_gal90.tsv"))]
    hashes = {p.relative_to(paths.PROJECT_ROOT).as_posix(): digest(p) for p in frozen_inputs}
    paths.PARENT_FREEZE.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=paths.PARENT_FREEZE) as staging:
        for path, table in tables.items():
            copy = Path(staging) / path.name
            table.to_csv(copy, index=False, float_format="%.12g")
            hashes[path.relative_to(paths.PROJECT_ROOT).as_posix()] = digest(copy)
        manifest = Path(staging) / "sha256.json"
        manifest.write_text(json.dumps(hashes, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        for path in [*tables, paths.PARENT_FREEZE / manifest.name]:
            (Path(staging) / path.name).replace(path)
    for path, table in tables.items():
        print(f"{path.name}: {len(table)} rows")


if __name__ == "__main__":
    main()
