"""Registered optical comparisons with distinct galaxy identities in the SDSS cores."""

import sys

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import ValueStore, write_text_atomic
from cg3.optical import bootstrap_effect, canonical_galaxies, companion_roster

sys.path.insert(0, str(paths.BRAINSTORM_DIR / "gemini_tests"))
from verif_donnees_gemini import ang_sep_rad, da_kpc


def load_sample(exclude=None):
    """Window satellites with their R-2026-05 classes (``exclude``: see companion_roster)."""
    s = pd.read_csv(paths.PARENT_SATELLITES, dtype={"objid": str})
    s = s[s.in_window & s.primary_complete & s["sample"].isin(["CG4", "Control4C"])]
    pc = pd.read_csv(paths.PARENT_GALAXIES, dtype={"objid": str}, usecols=["Id", "objid", "RA_BGG", "Dec_BGG"])
    s = s.merge(pc, on="objid", validate="1:1")
    q = pd.read_csv(paths.PARENT_CORES, usecols=["Group", "rij", "logM180", "n_elig", "zq"])
    s = s.merge(q, on="Group", validate="m:1")
    lim = pd.read_csv(paths.LIM_GALAXIES, sep=r"\s+", comment="#", header=None, dtype={1: str},
                      usecols=[0, 1, 2, 3, 4, 7, 10, 13])
    lim.columns = ["Id", "objid", "lim_host", "ra", "dec", "zcmb", "zsrc", "log_mass"]
    lim = canonical_galaxies(lim, pc)
    s["da_kpc"] = da_kpc(s.z)
    s = s.merge(companion_roster(s, lim, exclude), on="objid", validate="1:1")
    s["is_cg"] = s["sample"].eq("CG4")
    s["log_rij"] = np.log10(s.rij)
    s["log_nelig"] = np.log10(s.n_elig)
    rbgg = ang_sep_rad(s.RA, s.Dec, s.RA_BGG, s.Dec_BGG)*da_kpc(s.zq)
    s["log_rbgg"] = np.log10(np.maximum(rbgg, 1.))
    return s


def main():
    values = ValueStore("codex_optical_pairs", source=__file__)
    s = load_sample()
    covariates = ["log_rij", "log_mass", "log_nelig", "logM180", "log_rbgg", "z"]
    hosts = pd.Index(s.Group.unique())
    rng = np.random.default_rng(20261130)
    weights = rng.multinomial(len(hosts), np.full(len(hosts), 1/len(hosts)), size=3999)
    values.add_count("opt_hosts", len(hosts))
    for sample, tag in (("CG4", "cg"), ("Control4C", "control")):
        arm = s[s["sample"].eq(sample)]
        values.add_count(f"opt_{tag}_n", len(arm))
        for flag in ["p30", "fast", "reference"]:
            values.add_count(f"opt_{tag}_{flag}", arm[flag].sum())
    for flag in ["p30", "fast", "reference"]:
        values.add_count(f"opt_{flag}_n", s[flag].sum())

    results = []
    for name, frame, y, predictors in (
        ("frequency", s, "p30", ["is_cg", *covariates]),
        ("score", s, "disturbance", ["is_cg", *covariates]),
        ("slow", s[s.p30 | s.reference], "disturbance", ["p30", "is_cg", *covariates]),
        ("fast", s[s.fast | s.reference], "disturbance", ["fast", "is_cg", *covariates]),
    ):
        estimate, boot = bootstrap_effect(frame, y, predictors, hosts, weights)
        lo, hi = np.nanquantile(boot, [.025, .975])
        failed = np.isnan(boot).sum()
        values.add_estimate(f"opt_{name}", estimate, lo, hi, 2, scale=100)
        values.add_count(f"opt_{name}_singular", failed)
        print(f"{name}: {estimate*100:+.2f} [{lo*100:+.2f}, {hi*100:+.2f}] points; {failed} singular draws")
        results.append((name, estimate*100, (estimate-lo)*100, (hi-estimate)*100))
    chart = pd.DataFrame(results, columns=["contrast", "estimate", "minus", "plus"])
    chart["row"] = [4, 3, 2, 1]
    write_text_atomic(paths.OPTICAL_FIG_DATA, chart.to_csv(sep=" ", index=False, float_format="%.6f"))
    columns = ["Group", "sample", "objid", "p30", "fast", "projected", "reference",
               "slow_objid", "slow_theta", "fast_objid", "fast_theta", "projected_objid", "projected_theta"]
    write_text_atomic(paths.OPTICAL_ROSTER, s[columns].to_csv(index=False))
    values.write()


if __name__ == "__main__":
    main()
