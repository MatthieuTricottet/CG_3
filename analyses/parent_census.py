"""Publish the R-2026-04 census denominators as manuscript values."""

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import ValueStore, write_text_atomic


def partial_members_map(cores, satellites, historical):
    """Positions relative to each BGG, in arcminutes, for the two audited cores."""
    data = {}
    for host in (2050, 3073):
        core = cores.loc[cores.Group.eq(host)].iloc[0]
        old = historical[historical.quartet_uid.eq(core.overlap_uids)].set_index("objid")
        sat = satellites[satellites.Group.eq(host)].set_index("objid")
        shared = sat.index.intersection(old.index)
        parent_only = sat.index.difference(old.index)
        archive_only = old.index.difference([core.bgg_objid, *shared])
        if (len(shared), len(parent_only), len(archive_only)) != (2, 1, 1):
            raise ValueError(f"Unexpected overlap for Lim {host}")
        pos = pd.concat([old.loc[[core.bgg_objid]], sat.loc[shared], sat.loc[parent_only], old.loc[archive_only]])
        bgg = pos.iloc[0]
        data[f"east{host}"] = (pos.RA - bgg.RA).to_numpy() * np.cos(np.deg2rad(bgg.Dec)) * 60
        data[f"north{host}"] = (pos.Dec - bgg.Dec).to_numpy() * 60
    data["role"] = ["bgg", "shared", "shared", "parent", "historical"]
    return pd.DataFrame(data)


def main():
    values = ValueStore("codex_parent_census", source=__file__)
    cores = pd.read_csv(paths.PARENT_CORES, dtype={"bgg_objid": str})
    satellites = pd.read_csv(paths.PARENT_SATELLITES, dtype={"objid": str})
    attrition = pd.read_csv(paths.PARENT_ATTRITION).set_index(["domain", "sample"])
    cells = pd.read_csv(paths.PARENT_ISOLATION)
    values.add_count("census_cores", len(cores))
    values.add_count("census_satellites", len(satellites))
    archive = pd.read_csv(paths.WP0_QUARTETS_MASTER)
    for arm, name in (("CG4", "cg"), ("CG4_Split", "split")):
        values.add_count(f"census_archive_{name}", archive["sample"].eq(arm).sum())
    values.add_count("census_iso_cores", cells.cores.sum())
    values.add_count("census_iso_es", cells.with_es.sum())
    window = cores[cores.in_window]
    values.add_count("census_window", len(window))
    samples = {"CG4": "cg", "Control4C": "control", "unmatched": "other"}
    window_metrics = ("satellites", "spectra", "mass", "gz", "primary", "primary_hosts", "tractor",
                      "radio_target_cores")
    for (domain, sample), row in attrition.iterrows():
        metrics = ("cores", *window_metrics) if domain == "window" else ("cores",)
        for metric in metrics:
            values.add_count(f"census_{domain}_{samples[sample]}_{metric}", row[metric])
    for row in cells.itertuples():
        for metric in ("cores", "with_es"):
            values.add_count(f"census_cell_{row.internal}{row.external}_{metric}", getattr(row, metric))
    for row in window[window["sample"].eq("unmatched")].itertuples():
        values.add(f"census_lim_{row.Group}_rij", row.rij, 1, note="proper kpc")
        values.add_count(f"census_lim_{row.Group}_overlap", row.overlap_n)
    historical = pd.read_csv(paths.WP0_GALAXIES_MASTER, usecols=["objid", "quartet_uid", "RA", "Dec"], dtype={"objid": str})
    positions = partial_members_map(cores, satellites, historical)
    write_text_atomic(paths.MEMBERSHIP_FIG_DATA, positions.to_csv(sep=" ", index=False, float_format="%.5f"))
    values.write()
    print(attrition.to_string())
    print(cells.to_string(index=False))


if __name__ == "__main__":
    main()
