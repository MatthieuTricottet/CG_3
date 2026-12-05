import numpy as np
import pandas as pd
import pytest

from cg3 import p30_origin as po
from cg3.optical import companion_roster


def cores_table():
    return pd.DataFrame({"Group": [10, 20],
                         "bgg_objid": ["1", "5"], "sat1_objid": ["2", "6"],
                         "sat2_objid": ["3", "7"], "sat3_objid": ["4", "8"]})


def test_other_members_lists_the_three_other_members():
    members = po.other_members(cores_table())
    assert members["2"] == frozenset({"1", "3", "4"})
    assert members["5"] == frozenset({"6", "7", "8"})
    assert len(members) == 8


def test_other_members_refuses_shared_or_repeated_members():
    shared = cores_table()
    shared.loc[1, "sat1_objid"] = "2"
    with pytest.raises(ValueError):
        po.other_members(shared)
    repeated = cores_table()
    repeated.loc[0, "sat2_objid"] = "2"
    with pytest.raises(ValueError):
        po.other_members(repeated)


@pytest.mark.parametrize("companion, host, expected", [
    ("3", 10, po.CORE),            # another satellite of the same core
    ("1", "LIM:10", po.CORE),      # the BGG, completed-roster host key
    ("99", 10, po.HOST),           # same Lim host, not a core member
    ("99", "LIM:10", po.HOST),
    ("99", 11, po.OTHER),
    ("99", "BG:12345", po.OTHER),  # absent from Lim
    ("6", 20, po.OTHER),           # member of another core, other host
    (None, None, None),
    (np.nan, np.nan, None),
])
def test_classify_companion(companion, host, expected):
    members = po.other_members(cores_table())
    assert po.classify_companion("2", 10, companion, host, members) == expected


def test_classify_roster_uses_named_columns():
    members = po.other_members(cores_table())
    roster = pd.DataFrame({"objid": ["2", "6", "7"], "Group": [10, 20, 20],
                           "slow_objid": ["1", "99", None], "slow_host_key": ["LIM:10", "LIM:30", None]})
    got = po.classify_roster(roster, members, host="slow_host_key")
    assert list(got) == [po.CORE, po.OTHER, None]


def test_slow_companion_flags_separates_core_and_host_companions():
    # 0 = BGG, 1-3 = core satellites, 4 = other host galaxy
    pos = np.array([[0, 0], [100, 0], [120, 0], [0, 100], [0, 120]], dtype=float)
    vel = np.array([0, 0, 100, 0, 50], dtype=float)
    logl = np.array([11.0, 10.5, 10.4, 10.0, 10.2])
    with_core, with_any = po.slow_companion_flags(pos, vel, logl, np.array([1, 2, 3]), np.array([0, 1, 2, 3]))
    assert list(with_core) == [True, True, False]   # 1 and 2 are a core pair; 3 only has galaxy 4
    assert list(with_any) == [True, True, True]


def test_slow_companion_flags_applies_velocity_and_luminosity_cuts():
    pos = np.array([[0, 0], [10, 0], [20, 0]], dtype=float)
    vel = np.array([0, 400, 0], dtype=float)          # 1 is too fast for 0 and 2
    logl = np.array([11.5, 10.0, 10.2])               # 0 is more than 1 dex brighter than 1 and 2
    with_core, with_any = po.slow_companion_flags(pos, vel, logl, np.array([1, 2]), np.array([0, 1, 2]))
    assert list(with_core) == [False, False]
    assert list(with_any) == [False, False]


def test_companion_roster_exclusion_skips_members_but_keeps_reference():
    # Target 2 has a close slow member (1) and, farther, a close slow non-member (9).
    da = 1000.0                                   # kpc per radian, so 1 kpc = 1e-3 rad
    deg = np.rad2deg(1e-3)
    catalogue = pd.DataFrame({
        "Id": [1, 2, 9], "objid": ["1", "2", "9"], "lim_host": [10, 10, 11],
        "ra": [10.0, 10.0 + 5 * deg, 10.0 + 25 * deg], "dec": [0.0, 0.0, 0.0],
        "zcmb": [0.03, 0.03, 0.0301], "zsrc": [1, 1, 1], "log_mass": [10.5, 10.4, 10.3]})
    targets = pd.DataFrame({"objid": ["2"], "Id": [2], "da_kpc": [da]})
    base = companion_roster(targets, catalogue).iloc[0]
    assert base.p30 and base.slow_objid == "1"
    cut = companion_roster(targets, catalogue, exclude={"2": frozenset({"1"})}).iloc[0]
    assert cut.p30 and cut.slow_objid == "9"
    alone = companion_roster(targets, catalogue, exclude={"2": frozenset({"1", "9"})}).iloc[0]
    assert not alone.p30 and alone.reference == base.reference
