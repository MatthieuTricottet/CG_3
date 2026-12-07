"""Internal spectroscopic neighbours in overlapping quartet samples (R-2026-19)."""

import numpy as np
import pandas as pd

from cg3.optical import bootstrap_effect, sky_vectors


def quartet_pairs(members, *, max_true_kpc=None):
    """Return three per-satellite flags and the set of unordered confirmed pairs.

    The brightest member is first. Both rp and rest-frame dv use the target's
    distance/redshift, just as in the original SDSS optical companion search.
    For a mock, Cartesian coordinates are in comoving Mpc in a common
    observer-centred frame. Convert differences to physical kpc at the
    pair's mean cosmological redshift.
    """
    ids = members.objid.to_numpy()
    if len(ids) != 4 or len(set(ids)) != 4:
        raise ValueError("A quartet must contain four distinct galaxy identifiers")
    vectors = sky_vectors(members.ra, members.dec)
    chords = np.linalg.norm(vectors[:, None] - vectors[None, :], axis=2)
    angles = 2 * np.arcsin(np.clip(chords / 2, 0, 1))
    z = members.zcmb.to_numpy()
    mass = members.log_mass.to_numpy()
    good = members.usable.to_numpy(dtype=bool)
    rp = angles * members.da_kpc.to_numpy()[:, None]
    dv = 299792.458 * np.abs(z[:, None] - z) / (1 + z[:, None])
    detected = ((rp < 30) & (dv <= 300) & (np.abs(mass[:, None] - mass) <= 1)
                & good[:, None] & good)
    np.fill_diagonal(detected, False)
    if max_true_kpc is not None:
        xyz = members[["x_cMpc", "y_cMpc", "z_cMpc"]].to_numpy(dtype=float)
        zcos = members.z_cosmo.to_numpy(dtype=float)
        if not np.isfinite(xyz).all() or not np.isfinite(zcos).all():
            raise ValueError("Missing real-space coordinate in the selected mock quartet")
        physical_kpc = 1000 * np.linalg.norm(xyz[:, None] - xyz[None, :], axis=2)
        physical_kpc /= 1 + (zcos[:, None] + zcos) / 2
        detected &= physical_kpc < max_true_kpc
    detected[0] = False  # The brightest member is a candidate neighbour only.
    pairs = {tuple(sorted((ids[i], ids[j]))) for i, j in zip(*np.nonzero(detected), strict=True)}
    return detected.any(axis=1)[1:], pairs


def measure_quartets(rosters, galaxies, *, max_true_kpc=None):
    """Measure each quartet independently, retaining the physical host for joint inference."""
    measurements = []
    for roster in rosters.itertuples(index=False):
        members = galaxies.loc[list(roster.members)]
        if not members.Group.eq(roster.Group).all():
            raise ValueError(f"{roster.uid}: galaxy and quartet host identifiers disagree")
        flags, pairs = quartet_pairs(members, max_true_kpc=max_true_kpc)
        measurements.append(dict(uid=roster.uid, Group=roster.Group, is_cg=roster.is_cg,
                                 members=frozenset(roster.members), brightest=roster.members[0], rij=roster.rij,
                                 positives=int(flags.sum()), fraction=flags.mean(), pairs=pairs,
                                 complete=bool(members.usable.all()),
                                 missing_spec=int((~members.has_spec).sum()),
                                 missing_mass=int(members.log_mass.isna().sum())))
    result = pd.DataFrame(measurements)
    for _, shared in result.groupby("members", sort=False):
        if len(shared) > 1:
            if (len(shared) != 2 or shared.is_cg.nunique() != 2 or shared.Group.nunique() != 1
                    or shared.brightest.nunique() != 1 or shared.positives.nunique() != 1
                    or shared.pairs.iloc[0] != shared.pairs.iloc[1]
                    or not np.isclose(*shared.rij)):
                raise ValueError("Inconsistent measurements or repeated membership for a shared quartet")
    return result


def adjusted_difference(frame):
    """Inclusive CG-minus-parent difference at fixed log size; resample shared hosts jointly."""
    frame = frame.assign(log_rij=np.log10(frame.rij))
    hosts = pd.Index(sorted(frame.Group.unique()))
    draws = np.random.default_rng(20261207).multinomial(
        len(hosts), np.full(len(hosts), 1 / len(hosts)), size=3999)
    estimate, samples = bootstrap_effect(frame, "fraction", ["is_cg", "log_rij"], hosts, draws)
    if not np.isfinite(samples).any():
        raise ValueError("No identifiable host bootstrap fits")
    return estimate, *np.nanquantile(samples, [.025, .975]), int(np.isnan(samples).sum())
