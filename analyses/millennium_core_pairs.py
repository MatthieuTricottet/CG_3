"""Apply R-2026-19 to a membership-linked mock light cone (input schema in data/README.md)."""

import argparse
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.all_core_pairs import adjusted_difference, measure_quartets

sys.path.insert(0, str(paths.BRAINSTORM_DIR / "gemini_tests"))
from verif_donnees_gemini import ang_sep_rad, da_kpc


def load_galaxies(path, h):
    """Convert the cone's native h-scaled magnitudes, masses and comoving positions."""
    data = pd.read_csv(path, dtype={"objid": str, "Group": str})
    columns = ["ra", "dec", "z_obs", "z_cosmo", "sdss_r_obs", "abs_r", "stellarMass",
               "x", "y", "z"]
    if not np.isfinite(data[columns].to_numpy(dtype=float)).all() or not (0 < h < 2):
        raise ValueError("Invalid mock photometry, redshift, coordinates or simulation h")
    if data[["objid", "Group"]].isna().any().any() or not data.objid.is_unique:
        raise ValueError("Expected complete, unique cone galaxy IDs and populated host IDs")
    if (data.stellarMass <= 0).any():
        raise ValueError("Expected positive stellar mass in solar masses/h")
    data["M_r"] = data.abs_r + 5 * np.log10(h)
    data["log_mass"] = np.log10(data.stellarMass / h)
    data["zcmb"] = data.z_obs
    data["da_kpc"] = da_kpc(data.z_obs)
    data["has_spec"] = data["usable"] = True
    for axis in "xyz":
        data[f"{axis}_cMpc"] = data[axis] / h
    return data.set_index("objid", drop=False)


def window_quartets(galaxies, cg_members):
    """Build the two populations independently in redshift space, before inspecting true distances."""
    if cg_members[["uid", "objid"]].isna().any().any() or cg_members.duplicated(["uid", "objid"]).any():
        raise ValueError("Incomplete or duplicate galaxy identity in a mock CG")
    if not cg_members.objid.isin(galaxies.index).all():
        raise ValueError("A published compact-group member is absent from the input galaxy table")
    observed = galaxies.loc[galaxies.sdss_r_obs.le(17.77)]
    rosters = []

    def add(uid, group, is_cg):
        brightest = group.iloc[0]
        if not (brightest.M_r <= -21.81 and .005 <= brightest.z_obs <= .0452):
            return
        if group.M_r.max() > brightest.M_r + 3 or len(group) != 4:
            return
        ra, dec = group.ra.to_numpy(), group.dec.to_numpy()
        angles = [ang_sep_rad(ra[i], dec[i], ra[j], dec[j]) for i, j in combinations(range(4), 2)]
        rij = np.median(angles) * da_kpc(group.z_obs.mean())
        if 94 <= rij <= 219:
            rosters.append((uid, brightest.Group, is_cg, rij, tuple(group.objid)))

    # Sort stably so that ties use the same galaxy identity in both populations.
    by_light = observed.reset_index(drop=True).sort_values(["M_r", "objid"]).set_index("objid", drop=False)
    for host, group in by_light.groupby("Group", sort=False):
        bgg = group.iloc[0]
        if len(group) < 4 or bgg.M_r > -21.81 or not .005 <= bgg.z_obs <= .0452:
            continue
        satellites = group.iloc[1:].loc[lambda g: g.M_r.le(bgg.M_r + 3)]
        if len(satellites) < 3:
            continue
        angles = ang_sep_rad(bgg.ra, bgg.dec, satellites.ra, satellites.dec)
        closest = satellites.iloc[np.argsort(angles.to_numpy(), kind="stable")[:3]]
        add(f"parent_{host}", pd.concat([group.iloc[:1], closest]), False)
    for uid, group in cg_members.groupby("uid", sort=False):
        if len(group) != 4 or not group.objid.isin(by_light.index).all():
            continue
        quartet = by_light.loc[group.objid].reset_index(drop=True).sort_values(["M_r", "objid"])
        if quartet.Group.nunique() == 1:
            add(uid, quartet, True)
    return pd.DataFrame(rosters, columns=["uid", "Group", "is_cg", "rij", "members"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--galaxies", type=Path, required=True, help="Light-cone galaxies with host assignments")
    parser.add_argument("--cg-members", type=Path, required=True, help="Redshift-space compact-group memberships")
    parser.add_argument("--h", type=float, required=True, help="Native simulation H0 / 100")
    args = parser.parse_args()
    galaxies = load_galaxies(args.galaxies, args.h)
    cg_members = pd.read_csv(args.cg_members, dtype={"uid": str, "objid": str})
    rosters = window_quartets(galaxies, cg_members)
    if rosters.is_cg.nunique() != 2:
        raise ValueError("The mock has insufficient common-window coverage for the two populations")
    for label, limit in (("projected P30", None), ("P30 and true separation <60 kpc", 60)):
        rows = measure_quartets(rosters, galaxies, max_true_kpc=limit)
        print(label)
        for is_cg, group in rows.groupby("is_cg"):
            print(f"  {'CG4' if is_cg else 'all cores'}: {group.positives.sum()}/{3*len(group)} satellites, "
                  f"{len(set().union(*group.pairs))} distinct pairs, {group.Group.nunique()} hosts")
        est, low, high, singular = adjusted_difference(rows)
        print(f"  adjusted CG4 - all cores: {100*est:+.2f} [{100*low:+.2f}, {100*high:+.2f}] points "
              f"({singular} singular host draws)")


if __name__ == "__main__":
    main()
