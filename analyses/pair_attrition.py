"""R-2026-23: internal slow pairs and the availability of the primary optical measurements.

Descriptive census, documented after an exploratory calculation (no adjusted contrast, no
bootstrap). For the satellites of the exact-match CG4 and Control4C cores in the common window,
count those with a slow companion among the other core members (R-2026-19 definition), separately
inside and outside the primary optical sample (spectroscopic redshift, stellar mass and
Galaxy Zoo DESI score).
"""

import sys

import pandas as pd

from cg3 import paths
from cg3.all_core_pairs import measure_quartets, quartet_pairs
from cg3.latex_values import ValueStore

sys.path.insert(0, str(paths.ANALYSES_DIR))
from all_core_pairs import load_inputs  # noqa: E402

ARMS = (("cg", "CG4"), ("ctrl", "Control4C"))


def satellite_flags() -> pd.DataFrame:
    """One row per satellite of a parent core in the window, with its internal-pair flag.

    The flag is the per-target detection of R-2026-19 (rp and dv at the target's redshift),
    which is directed: a satellite paired with another member is not always detected itself.
    """
    window, galaxies = load_inputs()
    parent = window.loc[~window.is_cg]
    totals = measure_quartets(parent, galaxies)          # also checks host identifiers
    records = []
    for roster in parent.itertuples(index=False):
        flags, _ = quartet_pairs(galaxies.loc[list(roster.members)])
        records += [(roster.Group, objid, bool(flag)) for objid, flag in zip(roster.members[1:], flags)]
    flags = pd.DataFrame(records, columns=["Group", "objid", "internal"])
    if flags.internal.sum() != totals.positives.sum():
        raise ValueError("Per-satellite flags disagree with the R-2026-19 positive counts")
    return flags


def main() -> None:
    values = ValueStore("claude_pair_attrition", source=__file__)
    flags = satellite_flags()
    satellites = pd.read_csv(paths.PARENT_SATELLITES, dtype={"objid": str},
                             usecols=["objid", "Group", "sample", "in_window", "primary_complete"])
    satellites = satellites.loc[satellites.in_window & satellites["sample"].isin(["CG4", "Control4C"])]
    data = satellites.merge(flags, on=["Group", "objid"], how="left", validate="1:1")
    if data.internal.isna().any():
        raise ValueError("A window satellite has no internal-pair flag")
    data["internal"] = data.internal.astype(bool)
    data["primary_complete"] = data.primary_complete.astype(bool)

    rates = {}
    for tag, arm in ARMS:
        group = data.loc[data["sample"].eq(arm)]
        for subset, frame in (("all", group), ("meas", group.loc[group.primary_complete]),
                              ("unmeas", group.loc[~group.primary_complete])):
            n, positive = len(frame), int(frame.internal.sum())
            rates[tag, subset] = positive / n
            values.add_count(f"pattr_{tag}_{subset}_n", n)
            values.add_count(f"pattr_{tag}_{subset}_pos", positive)
            values.add_percent(f"pattr_{tag}_{subset}_rate", positive / n, 1)
            print(f"{arm:9s} {subset:6s}: {positive:3d}/{n:3d} = {100 * positive / n:5.1f}%")
        removed = int(group.loc[~group.primary_complete].internal.sum()) / int(group.internal.sum())
        values.add_percent(f"pattr_{tag}_removed_share", removed, 0,
                           note="share of the arm's internal-pair satellites outside the primary sample")
        print(f"{arm:9s} internal-pair satellites outside the primary sample: {100 * removed:.0f}%")
    for subset in ("all", "meas"):
        diff = rates["cg", subset] - rates["ctrl", subset]
        values.add(f"pattr_diff_{subset}", diff, 1, signed=True, scale=100,
                   note="points, raw CG4 - Control4C internal-pair rate")
        print(f"raw CG4 - Control4C ({subset}): {100 * diff:+.1f} points")
    values.write()


if __name__ == "__main__":
    main()
