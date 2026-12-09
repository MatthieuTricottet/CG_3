"""Internal close pairs in rebuilt SDSS parent cores with recovered redshifts (R-2026-20)."""

from __future__ import annotations

import numpy as np
import pandas as pd

from cg3.optical import bootstrap_effect, sky_vectors
from cg3.zcompletion import C_KMS

MAG_WINDOW = 2.5
PAIR_RP_KPC = 30.0
PAIR_DV_KMS = 300.0


def quartet_internal_pairs_mag(
    members: pd.DataFrame,
    *,
    max_rp_kpc: float = PAIR_RP_KPC,
    max_dv_kms: float = PAIR_DV_KMS,
    max_dmag: float = MAG_WINDOW,
) -> tuple[np.ndarray, set[tuple[str, str]]]:
    """Return per-satellite internal-pair flags (length 3) and unordered pair set.

    Row 0 is the brightest member (candidate neighbour only, excluded as target),
    matching :func:`cg3.all_core_pairs.quartet_pairs`. Uses heliocentric velocities
    ``z_hel``, angular-diameter distance ``da_kpc``, and uniform r-band magnitudes
    ``r0`` so frozen Lim members and incoming recovered-redshift members are treated
    on the exact same footing.
    """
    ids = members["objid"].to_numpy(dtype=str)
    if len(ids) != 4 or len(set(ids)) != 4:
        raise ValueError("A quartet must contain four distinct galaxy identifiers")
    vectors = sky_vectors(members["ra"].to_numpy(dtype=float), members["dec"].to_numpy(dtype=float))
    chords = np.linalg.norm(vectors[:, None] - vectors[None, :], axis=2)
    angles = 2.0 * np.arcsin(np.clip(chords / 2.0, 0.0, 1.0))
    z_hel = members["z_hel"].to_numpy(dtype=float)
    r0 = members["r0"].to_numpy(dtype=float)
    good = (
        members["has_spec"].to_numpy(dtype=bool)
        & np.isfinite(z_hel)
        & np.isfinite(r0)
        & np.isfinite(members["da_kpc"].to_numpy(dtype=float))
    )
    rp = angles * members["da_kpc"].to_numpy(dtype=float)[:, None]
    dv = C_KMS * np.abs(z_hel[:, None] - z_hel) / (1.0 + z_hel[:, None])
    dmag = np.abs(r0[:, None] - r0)
    detected = (
        (rp < max_rp_kpc)
        & (dv <= max_dv_kms)
        & (dmag <= max_dmag)
        & good[:, None]
        & good
    )
    np.fill_diagonal(detected, False)
    detected[0] = False  # Brightest member is candidate neighbour only.
    pairs = {tuple(sorted((ids[i], ids[j]))) for i, j in zip(*np.nonzero(detected), strict=True)}
    return detected.any(axis=1)[1:], pairs


def measure_quartets_mag(rosters: pd.DataFrame, galaxies: pd.DataFrame) -> pd.DataFrame:
    """Measure internal close-pair fractions for every quartet in *rosters*."""
    measurements = []
    for roster in rosters.itertuples(index=False):
        members = galaxies.loc[list(roster.members)]
        flags, pairs = quartet_internal_pairs_mag(members)
        measurements.append(
            dict(
                uid=roster.uid,
                Group=int(roster.Group),
                is_cg=bool(roster.is_cg),
                changed=bool(getattr(roster, "changed", False)),
                entered=bool(getattr(roster, "entered", False)),
                members=frozenset(roster.members),
                brightest=str(roster.members[0]),
                rij=float(roster.rij),
                positives=int(flags.sum()),
                fraction=float(flags.mean()),
                pairs=pairs,
                complete=bool(
                    members["has_spec"].all()
                    and members["r0"].notna().all()
                    and members["z_hel"].notna().all()
                ),
                missing_mag=int(members["r0"].isna().sum()),
                fallback_mag=int(members["r0_fallback"].sum()) if "r0_fallback" in members.columns else 0,
            )
        )
    result = pd.DataFrame(measurements)
    # Identical quartets shared by both arms must yield identical measurements.
    for _, shared in result.groupby("members", sort=False):
        if len(shared) > 1:
            if (
                len(shared) != 2
                or shared["is_cg"].nunique() != 2
                or shared["Group"].nunique() != 1
                or shared["brightest"].nunique() != 1
                or shared["positives"].nunique() != 1
                or shared["pairs"].iloc[0] != shared["pairs"].iloc[1]
            ):
                raise ValueError("Inconsistent measurements for a shared quartet")
    return result


def adjusted_inclusive_difference(
    frame: pd.DataFrame, *, seed: int = 20261209, n_draws: int = 3999
) -> tuple[float, float, float, int]:
    """CG-minus-all-cores difference at fixed log10(<R_ij>), joint physical-host bootstrap."""
    work = frame.assign(log_rij=np.log10(frame["rij"].to_numpy(dtype=float)))
    hosts = pd.Index(sorted(work["Group"].unique()))
    draws = np.random.default_rng(seed).multinomial(
        len(hosts), np.full(len(hosts), 1.0 / len(hosts)), size=n_draws
    )
    est, samples = bootstrap_effect(work, "fraction", ["is_cg", "log_rij"], hosts, draws)
    if not np.isfinite(samples).any():
        raise ValueError("No identifiable host bootstrap fits")
    lo, hi = np.nanquantile(samples, [0.025, 0.975])
    return float(est), float(lo), float(hi), int(np.isnan(samples).sum())


def common_percentile_window(
    cg_rij: np.ndarray, parent_rij: np.ndarray, *, lo_pct: float = 5.0, hi_pct: float = 95.0
) -> tuple[float, float]:
    """Intersection of [lo_pct, hi_pct] ranges of historical CG4 and parent cores."""
    cg_lo, cg_hi = np.percentile(np.asarray(cg_rij, dtype=float), [lo_pct, hi_pct])
    pa_lo, pa_hi = np.percentile(np.asarray(parent_rij, dtype=float), [lo_pct, hi_pct])
    lo, hi = float(max(cg_lo, pa_lo)), float(min(cg_hi, pa_hi))
    if lo >= hi:
        raise ValueError(f"Empty percentile overlap: [{lo:.2f}, {hi:.2f}]")
    return lo, hi


def paired_rebuild_shift(
    frozen: pd.DataFrame, rebuilt: pd.DataFrame, *, seed: int = 20261209, n_draws: int = 3999
) -> tuple[float, float, float, int]:
    """Rebuilt-minus-frozen change of the adjusted CG-minus-all-cores difference.

    Both fits reuse the same multinomial draws over the union of physical hosts, so a host
    present in both rosters is resampled with the same multiplicity in each fit.
    """
    columns = ["is_cg", "log_rij"]
    a = frozen.assign(log_rij=np.log10(frozen["rij"].to_numpy(dtype=float)))
    b = rebuilt.assign(log_rij=np.log10(rebuilt["rij"].to_numpy(dtype=float)))
    hosts = pd.Index(sorted(set(a["Group"]) | set(b["Group"])))
    draws = np.random.default_rng(seed).multinomial(
        len(hosts), np.full(len(hosts), 1.0 / len(hosts)), size=n_draws
    )
    est_a, samples_a = bootstrap_effect(a, "fraction", columns, hosts, draws)
    est_b, samples_b = bootstrap_effect(b, "fraction", columns, hosts, draws)
    shift = samples_b - samples_a
    if not np.isfinite(shift).any():
        raise ValueError("No identifiable paired host bootstrap fits")
    lo, hi = np.nanquantile(shift, [0.025, 0.975])
    return float(est_b - est_a), float(lo), float(hi), int(np.isnan(shift).sum())
