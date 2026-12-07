"""R-2026-15. Range of adjusted P30 contrasts over unresolved redshifts."""

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import ValueStore, write_text_atomic
from cg3.optical import classification_bounds, host_contrast_weights
from cg3.p30_origin import MEMBER_COLUMNS, other_members
from optical_completed import load_full_parent_sample
from p30_origin import COVARIATES, SEED_COMPLETED, host_draws, registered_raw


def check_reference(value, producer, key):
    """Compare coefficients in fraction units to the archived value in points."""
    expected = registered_raw(producer, key)
    if not np.isclose(100 * value, expected, rtol=1e-5, atol=1e-6):
        raise ValueError(f"{key}: recovered {100 * value:.6f} points, expected {expected}")


def record_bounds(values, tag, frame, weights, confirmed, unknown):
    low, high = classification_bounds(weights, confirmed, unknown)
    if not np.isfinite(low[0]) or not np.isfinite(low[1:]).any():
        raise ValueError("No identifiable contrast in the sample or its host draws")
    boot_low = np.nanquantile(low[1:], 0.025)
    boot_high = np.nanquantile(high[1:], 0.975)
    baseline = weights[0] @ confirmed
    print(f"{tag}: spectroscopic difference {100 * baseline:+.2f} points")
    for arm in ("CG4", "Control4C"):
        subset = frame["sample"].eq(arm)
        print(f"  {arm}: {confirmed[subset].sum()} confirmed and {unknown[subset].sum()} "
              f"uncertain among {subset.sum()} satellites")
    print(f"  sample range [{100 * low[0]:+.2f}, {100 * high[0]:+.2f}] points")
    print(f"  host-bootstrap outer percentiles [{100 * boot_low:+.2f}, {100 * boot_high:+.2f}] points")
    values.add_count(f"p30s_{tag}_unknown", unknown.sum())
    for name, value in (("low", low[0]), ("high", high[0]),
                        ("boot_low", boot_low), ("boot_high", boot_high)):
        values.add(f"p30s_{tag}_{name}", value, 1, signed=True, scale=100, note="percentage points")


def followup_table(frame):
    """One row per satellite and candidate, with signed changes from the confirmed-only fit."""
    rows = frame.loc[frame["unknown_external"],
                     ["Group", "sample", "objid", "zobs", "noz30_objids", "all_shift_pp",
                      "external_shift_pp"]].explode("noz30_objids").rename(
        columns={"noz30_objids": "candidate_objid", "objid": "satellite_objid", "zobs": "satellite_zhel"})
    sdss = pd.read_csv(paths.ZC_SDSS, usecols=["objid", "ra", "dec", "r0"], dtype={"objid": str})
    phot = sdss.drop_duplicates().rename(columns={"objid": "candidate_objid", "ra": "candidate_ra_deg",
                                                  "dec": "candidate_dec_deg", "r0": "candidate_r0"})
    rows = rows.merge(phot, on="candidate_objid", how="left", validate="m:1")
    if rows[["candidate_ra_deg", "candidate_dec_deg", "candidate_r0"]].isna().any().any():
        raise ValueError("Missing follow-up candidate photometry")
    return rows.sort_values("external_shift_pp", key=abs, ascending=False, kind="stable")


def main():
    values = ValueStore("codex_p30_sensitivity", source=__file__)
    parent = load_full_parent_sample()
    w = parent.loc[parent.in_window & parent["sample"].isin(["CG4", "Control4C"])].copy()
    cores = pd.read_csv(paths.PARENT_CORES, dtype={k: str for k in MEMBER_COLUMNS})
    members = other_members(cores)
    w["external"] = [bool(set(ids) - members[target]) for target, ids in zip(w.objid, w.slow_objids)]
    has_candidate = w.noz30_objids.map(bool)
    w["unknown_external"] = has_candidate & ~w.external
    if not (w.noz30_only == (has_candidate & ~w.p30_comp)).all():
        raise ValueError("Candidate identifiers do not reproduce the registered classification")

    hosts, draws = host_draws(w.Group, SEED_COMPLETED)
    samples = np.vstack((np.ones(len(hosts), dtype=int), draws))
    weights = host_contrast_weights(w, ["is_cg", *COVARIATES], hosts, samples)
    singular = np.isnan(weights[1:, 0]).sum()
    print(f"{len(w)} satellites, {len(hosts)} hosts, {len(draws)} host draws ({singular} singular)")
    values.add_count("p30s_singular", singular)
    check_reference(weights[0] @ w.p30_comp, "gemini_optical_completed", "optc_win_freq")
    check_reference(weights[0] @ (w.p30_comp | w.noz30_only), "gemini_optical_completed", "optc_win_freq_allphot")
    check_reference(weights[0] @ w.external, "claude_p30_origin", "p30o_comp_nomember_freq")
    for tag, outcome, missing in (("all", "p30_comp", "noz30_only"),
                                  ("external", "external", "unknown_external")):
        record_bounds(values, tag, w, weights, w[outcome], w[missing])
        w[f"{tag}_shift_pp"] = np.where(w[missing], 100 * weights[0], 0.0)

    targets = followup_table(w)
    values.add_count("p30s_candidates", targets.candidate_objid.nunique())
    print(f"{targets.candidate_objid.nunique()} distinct follow-up candidates for "
          f"{targets.satellite_objid.nunique()} satellites ({len(targets)} candidate-satellite links).")
    print("Signed shifts assume the candidate supplies the first slow companion for that outcome. "
          "Shifts for two candidates of one satellite do not add.")
    if targets.candidate_objid.is_unique and targets.satellite_objid.is_unique and len(targets) >= 3:
        for tag in ("all", "external"):
            shifts = targets[f"{tag}_shift_pp"].abs()
            top = shifts.nlargest(3)
            groups = ", ".join(targets.loc[top.index, "Group"].astype(str))
            print(f"  {tag}: spectra of the neighbours of Lim {groups} would narrow the sample range "
                  f"from {shifts.sum():.2f} to {shifts.sum() - top.sum():.2f} points.")
    write_text_atomic(paths.P30_FOLLOWUP, targets.to_csv(index=False, float_format="%.8f"))
    values.write()


if __name__ == "__main__":
    main()
