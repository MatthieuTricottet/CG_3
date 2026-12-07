"""R-2026-19: historical non-split quartets against the inclusive parent of SDSS cores."""

import sys

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.all_core_pairs import adjusted_difference, measure_quartets
from cg3.latex_values import ValueStore, write_text_atomic
from cg3.p30_origin import MEMBER_COLUMNS

sys.path.insert(0, str(paths.BRAINSTORM_DIR / "gemini_tests"))
from verif_donnees_gemini import da_kpc


def load_inputs():
    cores = pd.read_csv(paths.PARENT_CORES, dtype=dict.fromkeys(MEMBER_COLUMNS, str))
    historical = pd.read_csv(paths.WP0_GALAXIES_MASTER, dtype={"objid": str},
                             usecols=["sample", "quartet_uid", "host_pc", "rij", "rank_M", "objid"])
    historical = historical.loc[historical["sample"].eq("CG4")].sort_values(["quartet_uid", "rank_M"])
    rosters = []
    for row in cores.itertuples(index=False):
        rosters.append((f"parent_{row.Group}", row.Group, False, row.rij,
                        tuple(getattr(row, column) for column in MEMBER_COLUMNS)))
    for uid, group in historical.groupby("quartet_uid"):
        if (group.rank_M.tolist() != [1, 2, 3, 4] or group.host_pc.nunique() != 1
                or group.rij.nunique() != 1):
            raise ValueError(f"{uid}: ambiguous membership, rank or geometry")
        rosters.append((uid, int(group.host_pc.iloc[0]), True, group.rij.iloc[0], tuple(group.objid)))
    rosters = pd.DataFrame(rosters, columns=["uid", "Group", "is_cg", "rij", "members"])
    window = rosters.loc[rosters.rij.between(94, 219)]

    # Join through the Lim row retained by Paper II. This resolves repeated survey IDs.
    pc = pd.read_csv(paths.PARENT_GALAXIES, dtype={"objid": str}, usecols=["Id", "Group", "objid", "z"])
    lim = pd.read_csv(paths.LIM_GALAXIES, sep=r"\s+", comment="#", header=None,
                      usecols=[0, 1, 2, 3, 4, 7, 10, 13], dtype={1: str})
    lim.columns = ["Id", "objid", "Group", "ra", "dec", "zcmb", "zsrc", "log_mass"]
    needed = set().union(*window.members)
    galaxies = pc.loc[pc.objid.isin(needed)].merge(lim, on=["Id", "Group", "objid"], validate="1:1")
    if set(galaxies.objid) != needed:
        raise ValueError("A quartet member did not resolve to its frozen Lim row")
    galaxies["log_mass"] = galaxies.log_mass.where(galaxies.log_mass.gt(0) & np.isfinite(galaxies.log_mass))
    galaxies["has_spec"] = galaxies.zsrc.isin([0, 1, 2, 5, 6]) & np.isfinite(galaxies.zcmb)
    galaxies["da_kpc"] = da_kpc(galaxies.z)
    galaxies["usable"] = galaxies.has_spec & galaxies.log_mass.notna()
    return window, galaxies.set_index("objid", drop=False)


def main():
    values = ValueStore("codex_all_core_pairs", source=__file__)
    window, galaxies = load_inputs()
    rows = measure_quartets(window, galaxies)
    common = set(rows.loc[rows.is_cg, "members"]) & set(rows.loc[~rows.is_cg, "members"])
    rows["shared"] = rows.members.isin(common)
    for name, arm in (("cg", rows[rows.is_cg]), ("all", rows[~rows.is_cg]),
                      ("common", rows[rows.is_cg & rows.shared]),
                      ("off", rows[rows.is_cg & ~rows.shared])):
        positive = int(arm.positives.sum())
        unique_pairs = len(set().union(*arm.pairs))
        for key, n in dict(n=len(arm), satellites=3 * len(arm), positive=positive, pairs=unique_pairs,
                           hosts=arm.Group.nunique(), complete=arm.complete.sum(),
                           missing_spec=arm.missing_spec.sum(), missing_mass=arm.missing_mass.sum()).items():
            values.add_count(f"acp_{name}_{key}", n)
        values.add_percent(f"acp_{name}_rate", arm.fraction.mean(), 1)
        print(f"{name}: {len(arm)} quartets, {arm.Group.nunique()} hosts, {positive}/{3*len(arm)} "
              f"satellites, {unique_pairs} distinct pairs, {arm.complete.sum()} complete quartets; "
              f"member slots lacking spectra/mass: {arm.missing_spec.sum()}/{arm.missing_mass.sum()}")
    values.add_count("acp_hosts", rows.Group.nunique())
    for name, frame in (("inclusive", rows), ("complete", rows.loc[rows.complete])):
        est, low, high, singular = adjusted_difference(frame)
        values.add_estimate(f"acp_{name}", est, low, high, 1, scale=100)
        values.add_count(f"acp_{name}_singular", singular)
        print(f"{name}: adjusted {100*est:+.2f} [{100*low:+.2f}, {100*high:+.2f}] points; "
              f"{singular} singular host draws")
    export = rows.assign(members=rows.members.map(lambda ids: "|".join(sorted(ids))),
                         pairs=rows.pairs.map(lambda pairs: "|".join("+".join(p) for p in sorted(pairs))))
    write_text_atomic(paths.OUTPUT_DIR / "optical" / "all_core_pairs.csv", export.to_csv(index=False))
    values.write()


if __name__ == "__main__":
    main()
