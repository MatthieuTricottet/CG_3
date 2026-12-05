"""Origin of the P30 companion excess: core members versus other galaxies (R-2026-14).

The registered companion searches (R-2026-05, R-2026-12) look for the nearest slow
neighbour of each satellite in the whole galaxy catalogue, so the companion can be
the BGG or another satellite of the same core. These functions say which kind of
galaxy each slow companion is, build the exclusion lists that remove the other
core members from the search, and count slow companions inside toy-model cores.
"""

from __future__ import annotations

from collections.abc import Mapping

import numpy as np
import pandas as pd

MEMBER_COLUMNS = ("bgg_objid", "sat1_objid", "sat2_objid", "sat3_objid")
CORE, HOST, OTHER = "core", "host", "other"


def other_members(cores: pd.DataFrame) -> dict[str, frozenset[str]]:
    """Map each core member's SDSS objid to the objids of the three other members of its core.

    Raises ValueError if a galaxy belongs to two cores or a core lists a member twice,
    since the exclusion would then be ambiguous.
    """
    result: dict[str, frozenset[str]] = {}
    for row in cores[list(MEMBER_COLUMNS)].astype(str).itertuples(index=False):
        members = list(row)
        if len(set(members)) != len(members):
            raise ValueError(f"Core with repeated member: {members}")
        for objid in members:
            if objid in result:
                raise ValueError(f"Galaxy {objid} belongs to two cores")
            result[objid] = frozenset(m for m in members if m != objid)
    return result


def classify_companion(target_objid: str, target_group: int, companion_objid: object,
                       companion_host: object, members: Mapping[str, frozenset[str]]) -> str | None:
    """Say whether a companion is another member of the target's core, of its Lim host, or neither.

    ``companion_host`` is the companion's Lim group, either as a number or as the
    ``LIM:<group>`` key of the completed roster (``BG:...`` for galaxies absent from Lim).
    Returns None when there is no companion.
    """
    if companion_objid is None or (isinstance(companion_objid, float) and np.isnan(companion_objid)):
        return None
    if str(companion_objid) in members.get(str(target_objid), frozenset()):
        return CORE
    host = companion_host
    if isinstance(host, str):
        host = int(host[4:]) if host.startswith("LIM:") else None
    elif host is not None and not (isinstance(host, float) and np.isnan(host)):
        host = int(host)
    else:
        host = None
    return HOST if host is not None and host == int(target_group) else OTHER


def classify_roster(roster: pd.DataFrame, members: Mapping[str, frozenset[str]], *,
                    companion: str = "slow_objid", host: str = "slow_host") -> pd.Series:
    """Classify the companion of every row of a roster (columns objid, Group and the two named)."""
    return pd.Series([classify_companion(r.objid, r.Group, getattr(r, companion), getattr(r, host), members)
                      for r in roster.itertuples(index=False)], index=roster.index, dtype=object)


def slow_companion_flags(positions: np.ndarray, velocities: np.ndarray, log_lum: np.ndarray,
                         targets: np.ndarray, core: np.ndarray, *, rp_max: float = 30.0,
                         dv_max: float = 300.0, dlog_max: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    """Flag toy-model satellites with a slow companion among the core members and among all galaxies.

    Parameters
    ----------
    positions
        Projected positions (kpc), shape (n, 2), of every eligible galaxy of the host.
    velocities
        Line-of-sight velocities (km/s), shape (n,).
    log_lum
        log10 luminosities, shape (n,), the proxy for stellar mass.
    targets
        Indices of the satellites whose companions are sought.
    core
        Indices of the four core members (BGG and three satellites).

    Returns two boolean arrays aligned with *targets*: a companion among the other
    core members, and a companion among all other galaxies of the host. A companion
    lies at projected separation < rp_max, |Delta v| <= dv_max and |Delta log L| <= dlog_max.
    """
    positions, velocities, log_lum = np.asarray(positions), np.asarray(velocities), np.asarray(log_lum)
    in_core = np.zeros(len(positions), dtype=bool)
    in_core[np.asarray(core)] = True
    with_core, with_any = [], []
    for t in np.asarray(targets):
        ok = ((np.linalg.norm(positions - positions[t], axis=1) < rp_max)
              & (np.abs(velocities - velocities[t]) <= dv_max)
              & (np.abs(log_lum - log_lum[t]) <= dlog_max))
        ok[t] = False
        with_core.append(bool(np.any(ok & in_core)))
        with_any.append(bool(np.any(ok)))
    return np.array(with_core), np.array(with_any)
