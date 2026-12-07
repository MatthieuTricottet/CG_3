"""R-2026-14: origin of the CG4 - Control4C excess of slow close companions (P30).

The registered searches (R-2026-05, R-2026-12) take the nearest slow companion of a
satellite anywhere in the galaxy catalogue, so it can be the BGG or another satellite
of the same core. Three parts, fixed in docs/registre_analyses.md before any calculation:

A. Descriptive: is the nearest slow companion of each P30 satellite of the window a
   member of the same core, another galaxy of the same Lim host, or another galaxy?
B. Two contrast variants: the adjusted CG4 - Control4C P30 frequency once the three
   other core members are removed from the candidate neighbours, with the models,
   covariates, seeds and host draws of R-2026-05 (Lim only) and R-2026-12 part A
   (completed redshifts).
C. Selection only: the same frequencies inside the cores of the triaxial toy model of
   claude_pilote_orientation_jouet (no interactions, no bound pairs), CG-like minus all
   cores at matched <R_ij> and host mass.
"""

from __future__ import annotations

import re
import sys

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import ValueStore
from cg3.optical import bootstrap_effect
from cg3.p30_origin import CORE, HOST, MEMBER_COLUMNS, OTHER, classify_roster, other_members

sys.path.insert(0, str(paths.ANALYSES_DIR))
sys.path.insert(0, str(paths.BRAINSTORM_DIR / "claude_tests"))
import optical_completed  # noqa: E402  (registered producer of R-2026-12)
import optical_pairs  # noqa: E402  (registered producer of R-2026-05)
import pilote_orientation_jouet as toy  # noqa: E402

COVARIATES = ["log_rij", "log_mass", "log_nelig", "logM180", "log_rbgg", "z"]
N_BOOT = 3999
SEED_LIM, SEED_COMPLETED, SEED_TOY = 20261130, 20261205, 20261130
TOY_HOSTS, TOY_VIEWS, TOY_BOOT = 20000, 4, 1000
ARMS = (("CG4", "cg"), ("Control4C", "ctrl"))


def registered_raw(producer: str, key: str) -> float:
    """Raw value of a registered key, read from the comment of its fragment."""
    text = (paths.VALUES_DIR / f"{producer}.tex").read_text(encoding="utf-8")
    match = re.search(r"^\\defval\{" + key + r"\}\{.*\}% raw=([-+0-9.eE]+)", text, flags=re.M)
    if match is None:
        raise KeyError(f"{key} not found in {producer}")
    return float(match[1])


def host_draws(groups: pd.Series, seed: int) -> tuple[pd.Index, np.ndarray]:
    """The host index and multinomial draws of R-2026-05 and R-2026-12 (same order, same seed)."""
    hosts = pd.Index(groups.unique())
    rng = np.random.default_rng(seed)
    return hosts, rng.multinomial(len(hosts), np.full(len(hosts), 1 / len(hosts)), size=N_BOOT)


def frequency_contrast(frame: pd.DataFrame, flag: str, hosts: pd.Index, draws: np.ndarray):
    """Adjusted CG4 - Control4C difference in the frequency of *flag*, with its percentile interval."""
    frame = frame.assign(**{flag: frame[flag].astype(float)})
    estimate, boot = bootstrap_effect(frame, flag, ["is_cg", *COVARIATES], hosts, draws)
    lo, hi = np.nanquantile(boot, [0.025, 0.975])
    return estimate, lo, hi, int(np.isnan(boot).sum())


def describe(values: ValueStore, prefix: str, frame: pd.DataFrame, flag: str) -> None:
    """Part A counts by arm: P30 satellites, kind of nearest companion, P30 without core members."""
    for sample, tag in ARMS:
        arm = frame[frame["sample"].eq(sample)]
        values.add_count(f"{prefix}_{tag}_n", len(arm))
        values.add_count(f"{prefix}_{tag}_p30", int(arm[flag].sum()))
        for kind in (CORE, HOST, OTHER):
            values.add_count(f"{prefix}_{tag}_{kind}", int(arm.companion_kind.eq(kind).sum()))
        values.add_count(f"{prefix}_{tag}_nomember", int(arm.p30_nomember.sum()))
        values.add_count(f"{prefix}_{tag}_core_also_other",
                         int((arm.companion_kind.eq(CORE) & arm.p30_nomember).sum()))
        values.add_percent(f"{prefix}_{tag}_core_level", arm.companion_kind.eq(CORE).mean(), 1)
        print(f"  {sample:9s}: {len(arm):3d} satellites, P30 {int(arm[flag].sum()):2d} "
              f"(nearest companion: core {int(arm.companion_kind.eq(CORE).sum())}, "
              f"host {int(arm.companion_kind.eq(HOST).sum())}, other {int(arm.companion_kind.eq(OTHER).sum())}); "
              f"P30 without core members {int(arm.p30_nomember.sum())}")


def roster_part(values: ValueStore, prefix: str, base: pd.DataFrame, cut: pd.DataFrame, flag: str,
                host_column: str, seed: int, registered: tuple[str, str],
                members: dict[str, frozenset[str]]) -> None:
    """Parts A and B for one roster; *registered* names the fragment key the baseline must reproduce."""
    if not base.objid.equals(cut.objid):
        raise ValueError("The two rosters do not list the same satellites in the same order")
    frame = base.copy()
    frame["p30_nomember"] = cut[flag].to_numpy(dtype=bool)
    if (frame.p30_nomember & ~frame[flag].astype(bool)).any():
        raise ValueError("Removing candidates created a P30 satellite")
    frame["companion_kind"] = classify_roster(frame, members, host=host_column).where(frame[flag].astype(bool))
    describe(values, prefix, frame, flag)
    hosts, draws = host_draws(frame.Group, seed)
    est0, *_ = frequency_contrast(frame, flag, hosts, draws)
    expected = registered_raw(*registered) / 100
    if not np.isclose(est0, expected, rtol=1e-4, atol=1e-6):
        raise ValueError(f"Baseline {registered[1]} not reproduced: {100 * est0:.4f} vs {100 * expected:.4f}")
    est, lo, hi, singular = frequency_contrast(frame, "p30_nomember", hosts, draws)
    values.add_estimate(f"{prefix}_nomember_freq", est, lo, hi, 1, scale=100,
                        note="points, CG4 - Control4C, P30 without the other core members")
    values.add_count(f"{prefix}_nomember_freq_singular", singular)
    print(f"  baseline P30 contrast reproduced: {100 * est0:+.2f} points ({registered[1]})")
    print(f"  without core members: {100 * est:+.2f} [{100 * lo:+.2f}, {100 * hi:+.2f}] points "
          f"({singular} singular draws)")


def toy_part(values: ValueStore) -> None:
    """Part C: slow companions inside the cores of the triaxial toy model (selection only)."""
    rng = np.random.default_rng(SEED_TOY)
    d = toy.simulate(rng, TOY_HOSTS, TOY_VIEWS, "triaxial", 35.0, 0.3)
    window = (d["rij"] >= 94) & (d["rij"] <= 219)
    cg = window & d["cg4"].astype(bool)
    values.add_count("p30o_toy_window_cores", int(window.sum()))
    values.add_count("p30o_toy_window_cg", int(cg.sum()))
    for key in ("p30_core", "p30_host"):
        level_all, level_cg = d[key][window].mean(), d[key][cg].mean()
        est, lo, hi, _, _ = toy.matched_contrast(d, key, rng, extra="logm", nboot=TOY_BOOT)
        values.add_percent(f"p30o_toy_{key}_level_all", level_all, 1)
        values.add_percent(f"p30o_toy_{key}_level_cg", level_cg, 1)
        values.add_estimate(f"p30o_toy_{key}", est, lo, hi, 1, scale=100,
                            note="points, CG-like - all cores at matched R_ij and log M, toy model")
        print(f"  {key}: window level {100 * level_all:.1f}% (CG-like {100 * level_cg:.1f}%), "
              f"CG-like - all at matched R_ij and M: {100 * est:+.2f} [{100 * lo:+.2f}, {100 * hi:+.2f}] points")


def main() -> None:
    values = ValueStore("claude_p30_origin", source=__file__)
    cores = pd.read_csv(paths.PARENT_CORES, dtype={column: str for column in MEMBER_COLUMNS})
    members = other_members(cores)

    print("=== R-2026-05 roster (Lim only), common window ===")
    roster_part(values, "p30o_lim", optical_pairs.load_sample(), optical_pairs.load_sample(exclude=members),
                "p30", "slow_host", SEED_LIM, ("codex_optical_pairs", "opt_frequency"), members)

    print("\n=== R-2026-12 roster (completed redshifts), common window ===")
    def window(frame: pd.DataFrame) -> pd.DataFrame:
        keep = frame.in_window & frame["sample"].isin(["CG4", "Control4C"])
        return frame[keep].reset_index(drop=True)
    roster_part(values, "p30o_comp", window(optical_completed.load_full_parent_sample()),
                window(optical_completed.load_full_parent_sample(exclude=members)),
                "p30_comp", "slow_host_key", SEED_COMPLETED, ("gemini_optical_completed", "optc_win_freq"), members)

    print("\n=== Triaxial toy model (selection only) ===")
    toy_part(values)

    # Disturbance contrast that the P30 excess alone would produce if each extra slow-pair
    # satellite carried the calibrated slow-pair increment: A_slow x (f_CG - f_ctrl).
    # Product of two archived point estimates; no interval is attached.
    print("\n=== Disturbance contrast implied by the P30 excess (point estimates) ===")
    for tag, producer, freq_key, slope_key in (
        ("lim", "codex_optical_pairs", "opt_frequency", "opt_slow"),
        ("comp", "gemini_optical_completed", "optc_win_freq", "optc_win_slow"),
    ):
        freq = registered_raw(producer, freq_key)
        slope = registered_raw(producer, slope_key)
        expected = slope * freq / 100.0
        values.add(f"p30o_{tag}_expected_dy", expected, 1, signed=True)
        print(f"  {tag}: A_slow = {slope:+.2f} pts x excess {freq:+.2f} pts -> expected Delta_Y = {expected:+.2f} pts")
    values.write()


if __name__ == "__main__":
    main()
