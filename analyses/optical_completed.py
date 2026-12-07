"""R-2026-12: Completed-redshift optical pair reanalysis and full-parent visual control.

Part A (common compactness window, 94 <= <R_ij> <= 219 kpc, exact CG4/Control4C):
  Re-evaluates R-2026-05 (P30 excess, Delta_Y, A_slow, A_fast) after adding
  spectroscopic companions missed by SDSS fibre collisions (R-2026-11) and
  photometrically purifying the >100 kpc isolated reference.

Part B (all 764 frozen parent hosts, 2,067 primary-complete satellites):
  Calibrates A_slow, A_fast, and A_proj against the purified isolated reference
  across the full parent, and executes the exact R-2026-06 appearance-matched
  visual control (same four strict calipers, zero relaxation) with the expanded
  pool of velocity-discordant neighbours (|Delta v| > 1000 km/s).
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import ValueStore, write_text_atomic
from cg3.optical import bootstrap_effect, canonical_galaxies
from cg3.optical_completed import (
    COMPANION_DMAG,
    build_appearance_cohort,
    completed_companion_roster,
    component_interval_keys,
    dedup_absent_against_lim,
)
from cg3.visual_control import match_appearance
from cg3.zcompletion import attach_redshifts, clean_parent, read_lim

sys.path.insert(0, str(paths.BRAINSTORM_DIR / "gemini_tests"))
from verif_donnees_gemini import ang_sep_rad, da_kpc

N_BOOT = 3999
SEED = 20261205


def load_full_parent_sample(exclude=None) -> pd.DataFrame:
    """Load all primary-complete satellites across all 764 frozen hosts with completed companions.

    ``exclude`` is passed to :func:`completed_companion_roster` (R-2026-14).
    """
    s = pd.read_csv(paths.PARENT_SATELLITES, dtype={"objid": str})
    s = s[s.primary_complete].copy().reset_index(drop=True)

    pc = pd.read_csv(paths.PARENT_GALAXIES, dtype={"objid": str}, usecols=["Id", "objid", "RA_BGG", "Dec_BGG"])
    s = s.merge(pc, on="objid", validate="1:1")

    cores = pd.read_csv(paths.PARENT_CORES)
    s = s.merge(cores[["Group", "rij", "logM180", "n_elig", "zq"]], on="Group", validate="m:1")

    psf = pd.read_csv(paths.VISUAL_PSF_PARENT, dtype={"objid": str})
    s = s.merge(psf[["objid", "region", "psf_r_arcsec"]], on="objid", how="left", validate="1:1")

    # Canonical Lim catalogue for R-2026-05 parity
    lim_opt = pd.read_csv(
        paths.LIM_GALAXIES,
        sep=r"\s+",
        comment="#",
        header=None,
        dtype={1: str},
        usecols=[0, 1, 2, 3, 4, 7, 10, 13],
    )
    lim_opt.columns = ["Id", "objid", "lim_host", "ra", "dec", "zcmb", "zsrc", "log_mass"]
    lim_opt = canonical_galaxies(lim_opt, pc)

    # Clean photometric parent & recovered redshifts from R-2026-11
    lim_zc = read_lim(paths.LIM_GALAXIES)
    phot = attach_redshifts(
        clean_parent(pd.read_csv(paths.ZC_SDSS, dtype={"objid": str}), pd.read_csv(paths.ZC_LEGACY)),
        lim_zc,
        pd.read_csv(paths.ZC_DESI, dtype={"targetid": str}),
        pd.read_csv(paths.ZC_LAMOST),
        pd.read_csv(paths.ZC_NED, dtype={"objid": str}),
    )
    phot_distinct = phot.drop_duplicates("objid").reset_index(drop=True)
    absent_dedup = dedup_absent_against_lim(phot[phot.missing], lim_zc)

    s["da_kpc"] = da_kpc(s.z.to_numpy(dtype=float))
    roster = completed_companion_roster(s, lim_opt, phot_distinct, absent_dedup, cores, exclude)
    s = s.merge(roster, on="objid", validate="1:1")

    s["is_cg"] = s["sample"].eq("CG4").astype(float)
    s["log_rij"] = np.log10(s.rij.to_numpy(dtype=float))
    s["log_nelig"] = np.log10(s.n_elig.to_numpy(dtype=float))
    rbgg = ang_sep_rad(s.RA, s.Dec, s.RA_BGG, s.Dec_BGG) * da_kpc(s.zq)
    s["log_rbgg"] = np.log10(np.maximum(rbgg, 1.0))
    return s


def main() -> None:
    values = ValueStore("gemini_optical_completed", source=__file__)
    s_all = load_full_parent_sample()
    covariates = ["log_rij", "log_mass", "log_nelig", "logM180", "log_rbgg", "z"]

    # ------------------------------------------------------------------ Part A: Common window
    w = s_all[s_all.in_window & s_all["sample"].isin(["CG4", "Control4C"])].copy().reset_index(drop=True)
    w_hosts = pd.Index(w.Group.unique())
    rng_w = np.random.default_rng(SEED)
    w_draws = rng_w.multinomial(len(w_hosts), np.full(len(w_hosts), 1.0 / len(w_hosts)), size=N_BOOT)

    w["p30_allphot"] = w.p30_comp | w.noz30_only

    values.add_count("optc_win_hosts", len(w_hosts))
    values.add_count("optc_win_n", len(w))
    for samp, tag in (("CG4", "cg"), ("Control4C", "ctrl")):
        arm = w[w["sample"].eq(samp)]
        values.add_count(f"optc_win_{tag}_n", len(arm))
        values.add_count(f"optc_win_{tag}_p30", int(arm.p30_comp.sum()))
        values.add_count(f"optc_win_{tag}_fast", int(arm.fast_comp.sum()))
        values.add_count(f"optc_win_{tag}_proj", int(arm.proj_comp.sum()))
        values.add_count(f"optc_win_{tag}_ref", int(arm.ref_clean.sum()))
        values.add_count(f"optc_win_{tag}_noz30", int(arm.noz30_only.sum()))
    values.add_count("optc_win_p30_n", int(w.p30_comp.sum()))
    values.add_count("optc_win_p30_new_n", int(w.p30_from_new.sum()))
    values.add_count("optc_win_fast_n", int(w.fast_comp.sum()))
    values.add_count("optc_win_proj_n", int(w.proj_comp.sum()))
    values.add_count("optc_win_ref_n", int(w.ref_clean.sum()))
    values.add_count("optc_win_noz30_n", int(w.noz30_only.sum()))
    # The frozen SDSS DR17 photometric query selects extinction-corrected r < 17.77.
    for domain, sample in (("win", w), ("all", s_all)):
        ref_mag = sample.loc[sample.ref_clean, "target_r0"]
        values.add_count(f"optc_{domain}_ref_missing_mag", int(ref_mag.isna().sum()))
        values.add_count(f"optc_{domain}_ref_faint", int((ref_mag > 17.77 - COMPANION_DMAG).sum()))

    print("=== Part A: Common compactness window (94-219 kpc, exact CG4 vs Control4C) ===")
    print(f"Satellites: {len(w)} ({w.is_cg.sum():.0f} CG4, {(1-w.is_cg).sum():.0f} Control4C) in {len(w_hosts)} hosts")
    print(f"Completed classes: P30={int(w.p30_comp.sum())} (new={int(w.p30_from_new.sum())}), "
          f"fast={int(w.fast_comp.sum())}, proj={int(w.proj_comp.sum())}, "
          f"ref_clean={int(w.ref_clean.sum())}, noz30_only={int(w.noz30_only.sum())}")

    fig_rows = []
    for name, frame, y, preds, fig_y in (
        ("win_freq", w, "p30_comp", ["is_cg", *covariates], 7.0),
        ("win_freq_allphot", w, "p30_allphot", ["is_cg", *covariates], None),
        ("win_score", w, "disturbance", ["is_cg", *covariates], None),
        ("win_slow", w[w.p30_comp | w.ref_clean], "disturbance", ["p30_comp", "is_cg", *covariates], 6.0),
        ("win_fast", w[w.fast_comp | w.ref_clean], "disturbance", ["fast_comp", "is_cg", *covariates], 5.0),
        ("win_proj", w[w.proj_comp | w.ref_clean], "disturbance", ["proj_comp", "is_cg", *covariates], None),
    ):
        est, boot = bootstrap_effect(frame, y, preds, w_hosts, w_draws)
        lo, hi = np.nanquantile(boot, [0.025, 0.975])
        fail = int(np.isnan(boot).sum())
        values.add_estimate(f"optc_{name}", est, lo, hi, 2, scale=100.0)
        values.add_count(f"optc_{name}_singular", fail)
        print(f"  {name:18s}: {est*100:+6.2f} [{lo*100:+6.2f}, {hi*100:+6.2f}] pts (singular={fail})")
        if fig_y is not None:
            fig_rows.append((name, fig_y, est * 100, (est - lo) * 100, (hi - est) * 100))

    # ------------------------------------------------------------------ Part B: All 764 parent hosts
    a_hosts = pd.Index(s_all.Group.unique())
    rng_a = np.random.default_rng(SEED + 1)
    a_draws = rng_a.multinomial(len(a_hosts), np.full(len(a_hosts), 1.0 / len(a_hosts)), size=N_BOOT)

    values.add_count("optc_all_hosts", len(a_hosts))
    values.add_count("optc_all_n", len(s_all))
    values.add_count("optc_all_p30_n", int(s_all.p30_comp.sum()))
    values.add_count("optc_all_fast_n", int(s_all.fast_comp.sum()))
    values.add_count("optc_all_proj_n", int(s_all.proj_comp.sum()))
    values.add_count("optc_all_ref_n", int(s_all.ref_clean.sum()))

    print("\n=== Part B: All 764 parent hosts (calibration & appearance-matched visual control) ===")
    print(f"Satellites: {len(s_all)} in {len(a_hosts)} hosts | P30={int(s_all.p30_comp.sum())}, "
          f"fast={int(s_all.fast_comp.sum())}, proj={int(s_all.proj_comp.sum())}, "
          f"ref_clean={int(s_all.ref_clean.sum())}")

    for name, frame, y, preds, fig_y in (
        ("all_slow", s_all[s_all.p30_comp | s_all.ref_clean], "disturbance", ["p30_comp", "is_cg", *covariates], 4.0),
        ("all_fast", s_all[s_all.fast_comp | s_all.ref_clean], "disturbance", ["fast_comp", "is_cg", *covariates], 3.0),
        ("all_proj", s_all[s_all.proj_comp | s_all.ref_clean], "disturbance", ["proj_comp", "is_cg", *covariates], 2.0),
    ):
        est, boot = bootstrap_effect(frame, y, preds, a_hosts, a_draws)
        lo, hi = np.nanquantile(boot, [0.025, 0.975])
        fail = int(np.isnan(boot).sum())
        values.add_estimate(f"optc_{name}", est, lo, hi, 2, scale=100.0)
        values.add_count(f"optc_{name}_singular", fail)
        print(f"  {name:18s}: {est*100:+6.2f} [{lo*100:+6.2f}, {hi*100:+6.2f}] pts (singular={fail})")
        fig_rows.append((name, fig_y, est * 100, (est - lo) * 100, (hi - est) * 100))

    # Appearance-matched visual control across all 764 parent hosts (exact R-2026-06 calipers!)
    cohorts = {
        "slow": build_appearance_cohort(s_all, "p30_comp", "slow"),
        "fast": build_appearance_cohort(s_all, "fast_comp", "fast"),
        "projected": build_appearance_cohort(s_all, "proj_comp", "projected"),
    }
    for label, c in cohorts.items():
        values.add_count(f"optc_vis_{label}_complete", len(c))
    print("  Complete appearance cohorts (all 764 hosts):", {k: len(v) for k, v in cohorts.items()})

    rosters = []
    for label, fig_y in (("slow", 1.0), ("fast", 0.0)):
        matched = match_appearance(cohorts[label], cohorts["projected"])
        n_comp, diff, lo, hi = component_interval_keys(matched, seed=SEED, n_draws=N_BOOT)
        values.add_count(f"optc_vis_{label}_pairs", len(matched))
        values.add_count(f"optc_vis_{label}_comp", n_comp)
        if n_comp >= 2:
            values.add_estimate(f"optc_vis_{label}_delta", diff, lo, hi, 2, scale=100.0)
            fig_rows.append((f"vis_{label}", fig_y, diff * 100, (diff - lo) * 100, (hi - diff) * 100))
        elif n_comp == 1:
            values.add(f"optc_vis_{label}_delta", diff, 2, signed=True, scale=100.0)
        if len(matched) > 0:
            mean_phys = float(matched.physical_disturbance.mean())
            mean_proj = float(matched.projected_disturbance.mean())
            values.add(f"optc_vis_{label}_mean_phys", mean_phys, 1, scale=100.0)
            values.add(f"optc_vis_{label}_mean_proj", mean_proj, 1, scale=100.0)
            print(f"  visual_{label:11s}: {len(matched):2d} pairs ({n_comp:2d} components), "
                  f"phys={mean_phys*100:.1f} vs proj={mean_proj*100:.1f}, "
                  f"diff={diff*100:+.2f} [{lo*100:+.2f}, {hi*100:+.2f}] pts")
            rosters.append(matched.assign(velocity_class=label))
        else:
            print(f"  visual_{label:11s}: 0 matched pairs")

    # Save figure table and roster
    fig_df = pd.DataFrame(fig_rows, columns=["contrast", "row", "est", "minus", "plus"])
    write_text_atomic(paths.OPTICAL_COMPLETED_FIG_DATA, fig_df.to_csv(sep=" ", index=False, float_format="%.6f"))

    roster_cols = [
        "Group", "sample", "in_window", "objid", "p30_comp", "fast_comp", "proj_comp", "ref_clean",
        "noz30_only", "p30_from_new", "slow_objid", "slow_theta", "slow_src",
        "fast_objid", "fast_theta", "fast_src", "projected_objid", "projected_theta", "projected_src",
    ]
    paths.OPTICAL_COMPLETED_ROSTER.parent.mkdir(parents=True, exist_ok=True)
    write_text_atomic(paths.OPTICAL_COMPLETED_ROSTER, s_all[roster_cols].to_csv(index=False))
    if rosters:
        all_matched = pd.concat(rosters, ignore_index=True)
        if "projected_neighbour_dv" in all_matched.columns:
            dv_min = int(round(float(all_matched["projected_neighbour_dv"].min())))
            dv_max = int(round(float(all_matched["projected_neighbour_dv"].max())))
            values.add_count("optc_vis_proj_dv_min", dv_min)
            values.add_count("optc_vis_proj_dv_max", dv_max)
            print(f"  Matched discordant neighbour |Delta v| range: {dv_min}--{dv_max} km/s")
        write_text_atomic(
            paths.OPTICAL_COMPLETED_ROSTER.with_name("visual_matches_parent.csv"),
            all_matched.to_csv(index=False),
        )
    values.write()


if __name__ == "__main__":
    main()
