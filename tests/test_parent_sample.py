"""Regressions for membership, missing measurements and the registered census."""

import pandas as pd

from cg3 import paths
from cg3.parent_sample import census_tables, historical_membership, radio_associations, select_members


def test_magnitude_cut_precedes_distance_ranking_and_historical_matching():
    pc = pd.DataFrame(dict(Group=[6]*6 + [3688], objid=list("abcdefx"), rank_dist=[1, 2, 3, 4, 5, 6, 1],
                           rank_M=[1, 6, 5, 3, 4, 2, 1], dist2BGG=[0, 1, 2, 3, 4, 5, 0],
                           M_r=[-22, -18, -19, -20.5, -20, -21, -22], M_BGG=[-22]*7))
    members, counts = select_members(pc)
    assert members.objid.tolist() == list("acde") and counts.to_dict() == {6: 5}
    archive = pd.DataFrame(dict(quartet_uid=["CG4_1"]*4, objid=list("fdca"), sample="CG4"))
    partial = historical_membership(members, archive).loc[6]
    assert partial["sample"] == "unmatched" and pd.isna(partial.exact_uid) and partial.overlap_n == 3
    archive.loc[0, "objid"] = "e"
    assert historical_membership(members, archive).loc[6, "exact_uid"] == "CG4_1"


def test_radio_associations_keep_shared_anchor_and_ignore_uncached_positions():
    members = pd.DataFrame(dict(Group=[1]*4, objid=list("abcd"), coord_key=["x", "y", None, None],
                                zobs=[.03]*4))
    src = pd.DataFrame(dict(_1=["x", "x", "y", "x", "y", None], _r=[90, 90, 23, 12, 91, 10],
                            AGC=["1", "1", "1", "2", "3", "4"], Vhel=[9000, 9000, 9000, 9500, 9000, 9000],
                            logMHI=[9.]*6))
    pairs = radio_associations(members, src, "AGC", "Vhel", "logMHI")
    assert pairs[["objid", "AGC"]].values.tolist() == [["a", "1"], ["b", "1"]]


def test_frozen_census_reconciles_members_denominators_and_isolation():
    cores = pd.read_csv(paths.PARENT_CORES, dtype={k: str for k in ("bgg_objid", "sat1_objid", "sat2_objid", "sat3_objid")})
    cores = cores.set_index("Group", verify_integrity=True)
    sat = pd.read_csv(paths.PARENT_SATELLITES, dtype={"objid": str})
    assert sat.objid.is_unique and len(cores) == 764
    for rank in [1, 2, 3]:
        roster = sat[sat.core_rank.eq(rank + 1)].set_index("Group").objid
        pd.testing.assert_series_equal(roster.sort_index(), cores[f"sat{rank}_objid"], check_names=False)
    assert not sat.objid.isin(cores.bgg_objid).any()
    assert cores.in_window.sum() == 245
    partial = cores[cores.in_window & cores["sample"].eq("unmatched")]
    assert partial.overlap_uids.to_dict() == {2050: "CG4_Split_391", 3073: "CG4_373"}
    assert partial.overlap_n.eq(3).all() and partial.n_coord_target.eq(3).all()
    assert partial[["n_alfalfa", "n_fashi"]].isna().all().all()
    attrition, cells = census_tables(cores, sat)
    pd.testing.assert_frame_equal(attrition, pd.read_csv(paths.PARENT_ATTRITION), check_dtype=False)
    pd.testing.assert_frame_equal(cells, pd.read_csv(paths.PARENT_ISOLATION), check_dtype=False)
    assert list(cells.cores) == [77, 22, 216, 174]
    assert list(cells.with_es) == [77, 22, 215, 171]
