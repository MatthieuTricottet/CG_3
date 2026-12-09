"""R-2026-17: Galaxy Zoo DESI sub-vote decomposition (MM vs MMaD + MMiD) of R-2026-12.

Decomposes the primary composite disturbance score
    Y = 1 - p_MNo = p_MM + p_MMaD + p_MMiD
into:
  - p_MM   : merging / overlapping galaxies vote fraction
  - p_dist : p_MMaD + p_MMiD (major + minor tidal disturbance vote fractions)
on the EXACT frozen cohorts and appearance-matched pairs of R-2026-12, with zero
modification to matching calipers, covariates, or host-bootstrap draws.
"""

from __future__ import annotations

import re
import sys

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import ValueStore
from cg3.optical import bootstrap_effect
from cg3.optical_completed import component_interval_keys
from cg3.zcompletion import nearest

sys.path.insert(0, str(paths.BRAINSTORM_DIR / "gemini_tests"))
from verif_donnees_gemini import ang_sep_rad, da_kpc

N_BOOT = 3999
SEED = 20261205

# Registered positive control: MM + (MMaD + MMiD) must add up to these R-2026-12 contrasts.
R12_REFERENCES = {
    "win": "optc_win_score",
    "vis_slow": "optc_vis_slow_delta",
    "vis_fast": "optc_vis_fast_delta",
}


def r12_reference(key: str) -> float:
    """Unrounded R-2026-12 value (points), read from its archived fragment."""
    text = (paths.VALUES_DIR / "gemini_optical_completed.tex").read_text(encoding="utf-8")
    match = re.search(r"^\\defval\{" + key + r"\}\{.*\}% raw=([-+0-9.eE]+)", text, flags=re.M)
    if match is None:
        raise KeyError(f"{key} not found in gemini_optical_completed")
    return float(match[1])


def additivity_control(values: ValueStore, tag: str, y_est: float, mm_est: float, dist_est: float) -> None:
    """Compare MM + dist with the composite contrast and with its registered R-2026-12 value.

    The composite contrast on Y = 1 - p_MNo must reproduce R-2026-12 exactly (same rows, same
    model); a failure there is an error. The registered control (sum of sub-vote contrasts equal
    to R-2026-12) is reported, not enforced: the catalogue rounds each vote fraction to 0.01, so
    MM + MMaD + MMiD differs from 1 - p_MNo by up to 0.01 per galaxy.
    """
    expected = r12_reference(R12_REFERENCES[tag])
    if not np.isclose(100.0 * y_est, expected, rtol=1e-5, atol=1e-6):
        raise ValueError(f"{tag}: composite contrast {100 * y_est:.6f} pts, R-2026-12 has {expected}")
    total = mm_est + dist_est
    gap = total - y_est
    values.add(f"gzsv_ctrl_{tag}_sum", total, 1, signed=True, scale=100.0)
    values.add(f"gzsv_ctrl_{tag}_ref", y_est, 1, signed=True, scale=100.0)
    values.add(f"gzsv_ctrl_{tag}_gap", gap, 1, signed=True, scale=100.0)
    print(f"  control {tag:8s}: MM + dist = {100 * total:+.2f} pts vs R-2026-12 {100 * y_est:+.2f} pts "
          f"(gap {100 * gap:+.2f} pts, from per-galaxy rounding residuals)")


def load_gz_subvotes(sats: pd.DataFrame) -> pd.DataFrame:
    """Attach frozen GZ DESI merger/disturbance sub-votes (<3 arcsec) to satellites."""
    gz = pd.read_csv(
        paths.WP0_FETCHED / "gz_desi.tsv",
        sep="\t",
        comment="#",
        usecols=["RAJ2000", "DEJ2000", "MNo", "MM", "MMaD", "MMiD"],
    )
    for col in ("RAJ2000", "DEJ2000", "MNo", "MM", "MMaD", "MMiD"):
        gz[col] = pd.to_numeric(gz[col], errors="coerce")
    gz = gz.dropna(subset=["RAJ2000", "DEJ2000", "MNo", "MM", "MMaD", "MMiD"]).reset_index(drop=True)

    idx, ok = nearest(sats.RA, sats.Dec, gz.RAJ2000, gz.DEJ2000, 3.0)
    out = pd.DataFrame({"objid": sats.objid.to_numpy(dtype=str)})
    for col in ("MNo", "MM", "MMaD", "MMiD"):
        out[f"gz_{col}"] = np.where(ok, gz[col].to_numpy(dtype=float)[idx], np.nan)
    out["gz_y_check"] = 1.0 - out["gz_MNo"]
    out["gz_dist_only"] = out["gz_MMaD"] + out["gz_MMiD"]
    out["gz_sum_check"] = out["gz_MM"] + out["gz_dist_only"]
    denom = (1.0 - out["gz_MM"]).to_numpy(dtype=float)
    num = out["gz_dist_only"].to_numpy(dtype=float)
    out["gz_dist_cf"] = np.divide(num, denom, out=np.full_like(denom, np.nan), where=denom > 0.0)
    return out


def main() -> None:
    values = ValueStore("gemini_gz_subvotes", source=__file__)

    sats = pd.read_csv(paths.PARENT_SATELLITES, dtype={"objid": str})
    sats = sats[sats.primary_complete].copy().reset_index(drop=True)
    pc = pd.read_csv(paths.PARENT_GALAXIES, dtype={"objid": str}, usecols=["objid", "RA_BGG", "Dec_BGG"])
    cores = pd.read_csv(paths.PARENT_CORES, usecols=["Group", "rij", "logM180", "n_elig", "zq"])
    roster = pd.read_csv(paths.OPTICAL_COMPLETED_ROSTER, dtype={"objid": str})

    s = sats.merge(pc, on="objid", validate="1:1")
    s = s.merge(cores, on="Group", validate="m:1")
    s = s.merge(
        roster[["objid", "p30_comp", "fast_comp", "proj_comp", "ref_clean"]],
        on="objid",
        validate="1:1",
    )
    subvotes = load_gz_subvotes(s)
    s = s.merge(subvotes, on="objid", validate="1:1")

    # Verify exact additive identity: 1 - p_MNo == MM + MMaD + MMiD
    max_add_err = float(np.nanmax(np.abs(s["gz_y_check"] - s["gz_sum_check"])))
    max_y_err = float(np.nanmax(np.abs(s["disturbance"] - s["gz_y_check"])))
    if max_add_err > 0.025 or max_y_err > 0.025:
        raise ValueError(f"GZ DESI sub-vote identity check failed: add={max_add_err:.4f}, y={max_y_err:.4f}")
    residual = s["disturbance"] - s["gz_sum_check"]
    n_resid = int((residual.abs() > 1e-9).sum())
    values.add("gzsv_ctrl_max_resid", max_add_err, 2)
    values.add_count("gzsv_ctrl_n_resid", n_resid)
    values.add_count("gzsv_ctrl_n", int(residual.notna().sum()))
    min_non_mm = float(np.nanmin(1.0 - s["gz_MM"]))
    n_non_mm_zero = int(((1.0 - s["gz_MM"]) <= 0.0).sum())
    values.add("gzsv_min_one_minus_mm", min_non_mm, 2)
    values.add_count("gzsv_n_non_mm_zero", n_non_mm_zero)
    print(f"Identity check: max |1-MNo - (MM+MMaD+MMiD)| = {max_add_err:.4f}, "
          f"max |disturbance - (1-MNo)| = {max_y_err:.4f}; "
          f"{n_resid} of {int(residual.notna().sum())} satellites have a nonzero rounding residual; "
          f"min(1 - MM) = {min_non_mm:.2f} (<=0 count: {n_non_mm_zero})")

    s["is_cg"] = s["sample"].eq("CG4").astype(float)
    s["log_rij"] = np.log10(s.rij.to_numpy(dtype=float))
    s["log_nelig"] = np.log10(s.n_elig.to_numpy(dtype=float))
    rbgg = ang_sep_rad(s.RA, s.Dec, s.RA_BGG, s.Dec_BGG) * da_kpc(s.zq)
    s["log_rbgg"] = np.log10(np.maximum(rbgg, 1.0))

    covariates = ["log_rij", "log_mass", "log_nelig", "logM180", "log_rbgg", "z"]
    outcomes = (
        ("mm", "gz_MM"),
        ("dist", "gz_dist_only"),
        ("dist_cf", "gz_dist_cf"),
        ("major", "gz_MMaD"),
        ("minor", "gz_MMiD"),
    )

    # ------------------------------------------------------------------ 1. Common window CG4 - Control4C
    w = s[s.in_window & s["sample"].isin(["CG4", "Control4C"])].copy().reset_index(drop=True)
    w_hosts = pd.Index(w.Group.unique())
    w_draws = np.random.default_rng(SEED).multinomial(
        len(w_hosts), np.full(len(w_hosts), 1.0 / len(w_hosts)), size=N_BOOT
    )
    print("\n=== 1. Common window CG4 - Control4C sub-votes (N=653, 242 hosts) ===")
    win_est = {}
    for tag, col in outcomes:
        est, boot = bootstrap_effect(w, col, ["is_cg", *covariates], w_hosts, w_draws)
        lo, hi = np.nanquantile(boot, [0.025, 0.975])
        win_est[tag] = est
        values.add_estimate(f"gzsv_win_cg_{tag}", est, lo, hi, 1, scale=100.0)
        print(f"  win CG4-Ctrl {tag:5s}: {est*100:+6.2f} [{lo*100:+6.2f}, {hi*100:+6.2f}] pts")
    y_win, _ = bootstrap_effect(w, "disturbance", ["is_cg", *covariates], w_hosts, w_draws)
    additivity_control(values, "win", y_win, win_est["mm"], win_est["dist"])

    # ------------------------------------------------------------------ 2. Full parent vs purified ref
    a_hosts = pd.Index(s.Group.unique())
    a_draws = np.random.default_rng(SEED + 1).multinomial(
        len(a_hosts), np.full(len(a_hosts), 1.0 / len(a_hosts)), size=N_BOOT
    )
    print("\n=== 2. Full parent increments vs purified isolated ref (N=2067, 761 hosts) ===")
    all_est = {}
    for cname, flag in (("slow", "p30_comp"), ("fast", "fast_comp"), ("proj", "proj_comp")):
        sub = s[s[flag] | s.ref_clean]
        for tag, col in outcomes:
            est, boot = bootstrap_effect(sub, col, [flag, "is_cg", *covariates], a_hosts, a_draws)
            lo, hi = np.nanquantile(boot, [0.025, 0.975])
            all_est[(cname, tag)] = est
            values.add_estimate(f"gzsv_all_{cname}_{tag}", est, lo, hi, 1, scale=100.0)
            print(f"  all {cname:4s} {tag:5s}: {est*100:+6.2f} [{lo*100:+6.2f}, {hi*100:+6.2f}] pts")
    # Common-window contrast expected in the non-merger share if only the R-2026-12 slow-pair
    # excess differed between CG4 and Control4C (mixture model Delta = A * Delta_f).
    expected_cf = r12_reference("optc_win_freq") * all_est[("slow", "dist_cf")]
    values.add("gzsv_expected_win_dist_cf", expected_cf, 1, signed=True,
               note="points, optc_win_freq x gzsv_all_slow_dist_cf")
    print(f"  expected win CG4-Ctrl dist_cf from slow-pair excess: {expected_cf:+.2f} pts")

    # ------------------------------------------------------------------ 3. Exact R-2026-12 matched pairs
    matches = pd.read_csv(
        paths.OPTICAL_COMPLETED_ROSTER.with_name("visual_matches_parent.csv"),
        dtype={"physical_objid": str, "projected_objid": str},
    )
    sv_idx = s.set_index("objid")[["gz_MM", "gz_dist_only", "gz_dist_cf", "gz_MMaD", "gz_MMiD", "disturbance"]]
    print("\n=== 3. Exact R-2026-12 appearance-matched visual control sub-votes ===")
    for vclass in ("slow", "fast"):
        m = matches[matches.velocity_class == vclass].copy().reset_index(drop=True)
        vis_diff = {}
        for tag, col in (*outcomes, ("y", "disturbance")):
            pair_df = m[[
                "physical_Group", "physical_neighbour_host_key",
                "projected_Group", "projected_neighbour_host_key",
            ]].copy()
            pair_df["physical_disturbance"] = m["physical_objid"].map(sv_idx[col]).to_numpy(dtype=float)
            pair_df["projected_disturbance"] = m["projected_objid"].map(sv_idx[col]).to_numpy(dtype=float)
            n_comp, diff, lo, hi = component_interval_keys(pair_df, seed=SEED, n_draws=N_BOOT)
            vis_diff[tag] = diff
            if tag == "y":
                continue
            mean_phys = float(pair_df["physical_disturbance"].mean())
            mean_proj = float(pair_df["projected_disturbance"].mean())
            values.add_estimate(f"gzsv_vis_{vclass}_{tag}", diff, lo, hi, 1, scale=100.0)
            values.add(f"gzsv_vis_{vclass}_{tag}_phys", mean_phys, 1, scale=100.0)
            values.add(f"gzsv_vis_{vclass}_{tag}_proj", mean_proj, 1, scale=100.0)
            print(f"  vis {vclass:4s} {tag:5s} (N={len(m)}, comp={n_comp}): "
                  f"phys={mean_phys*100:4.1f} vs proj={mean_proj*100:4.1f}, "
                  f"diff={diff*100:+6.2f} [{lo*100:+6.2f}, {hi*100:+6.2f}] pts")
        additivity_control(values, f"vis_{vclass}", vis_diff["y"], vis_diff["mm"], vis_diff["dist"])

    values.write()


if __name__ == "__main__":
    main()
