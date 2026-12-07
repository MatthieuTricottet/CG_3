"""R-2026-06 comparison of velocity-concordant and discordant image configurations."""

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import ValueStore, write_text_atomic
from cg3.visual_control import CALIPERS, component_interval, match_appearance
from optical_pairs import load_sample


def main():
    values = ValueStore("codex_visual_control", source=__file__)
    s = load_sample()
    phot = pd.read_csv(paths.VISUAL_PHOTOMETRY, dtype={"objid": str}).set_index("objid", verify_integrity=True)
    mag = phot.petroMag_r.where(phot.petroMag_r.between(0, 40))
    seeing = pd.read_csv(paths.VISUAL_PSF, dtype={"objid": str})
    s = s.merge(seeing[["objid", "region", "psf_r_arcsec"]], on="objid", how="left", validate="1:1")
    radius = s.objid.map(phot.petroR50_r)
    s["log_resolution"] = np.log10(radius.where(radius.gt(0))/s.psf_r_arcsec.where(s.psf_r_arcsec.gt(0)))
    cohorts = {}
    for flag, label in (("p30", "slow"), ("fast", "fast"), ("projected", "projected")):
        d = s.loc[s[flag]].copy()
        d["delta_mag"] = d[f"{label}_objid"].map(mag) - d.objid.map(mag)
        d["log_theta"] = np.log10(d[f"{label}_theta"].where(d[f"{label}_theta"].gt(0)))
        d["neighbour_host"] = d[f"{label}_host"].astype(int)
        d["neighbour_objid"] = d[f"{label}_objid"]
        columns = ["Group", "objid", "neighbour_host", "neighbour_objid", "region", *CALIPERS.index, "disturbance"]
        cohorts[label] = d[columns].replace([np.inf, -np.inf], np.nan).dropna().sort_values("objid")
        values.add_count(f"visual_{label}_candidates", len(d))
        values.add_count(f"visual_{label}_complete", len(cohorts[label]))
    rosters = []
    for label in ("slow", "fast"):
        pairs = match_appearance(cohorts[label], cohorts["projected"])
        n, point, lo, hi = component_interval(pairs)
        values.add_count(f"visual_{label}_pairs", len(pairs))
        values.add_count(f"visual_{label}_components", n)
        if n >= 2:
            values.add_estimate(f"visual_{label}_delta", point, lo, hi, 1, scale=100)
        elif n == 1:
            values.add(f"visual_{label}_delta", point, 1, signed=True, scale=100)
        rosters.append(pairs.assign(velocity_class=label))
        print(f"{label}: {len(pairs)} matches, {n} components; difference and interval (points):",
              100*np.array([point, lo, hi]))
    print("Cohorts with complete appearance measurements:", {k: len(v) for k, v in cohorts.items()})
    matches = pd.concat(rosters)
    write_text_atomic(paths.OPTICAL_ROSTER.with_name("visual_matches.csv"), matches.to_csv(index=False))
    chart = pd.DataFrame(dict(row=matches.velocity_class.map({"slow": 0, "fast": -1}),
                              difference=100*(matches.physical_disturbance - matches.projected_disturbance)))
    write_text_atomic(paths.VISUAL_FIG_DATA, chart.to_csv(sep=" ", index=False, float_format="%.6f"))
    values.write()


if __name__ == "__main__":
    main()
