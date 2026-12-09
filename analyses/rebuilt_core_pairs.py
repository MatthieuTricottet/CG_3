"""R-2026-20: Internal close pairs after rebuilding parent cores with recovered redshifts.

Compares the 62 historical non-split CG4 quartets against the 764 SDSS parent cores
rebuilt with fibre-collision-recovered redshifts (R-2026-11), keeping overlapping
identities in both populations (R-2026-19 convention) and applying a uniform
|Delta r_0| <= 2.5 mag, heliocentric-velocity internal-pair definition across frozen
Lim members and incoming non-Lim members:

  1. Parity control on frozen memberships (94-219 kpc) vs R-2026-19;
  2. Primary sensitivity: rebuilt parent cores in the fixed 94-219 kpc window;
  3. Secondary sensitivity: rebuilt parent cores in the recomputed 5th-95th percentile window.
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import ValueStore, write_text_atomic
from cg3.optical_completed import dedup_absent_against_lim
from cg3.p30_origin import MEMBER_COLUMNS
from cg3.rebuilt_core_pairs import (
    adjusted_inclusive_difference,
    common_percentile_window,
    measure_quartets_mag,
    paired_rebuild_shift,
)
from cg3.zcompletion import (
    annotate_cones,
    attach_redshifts,
    clean_parent,
    cone_radius_arcmin,
    core_geometry,
    median_pair_separation_kpc,
    nearest,
    read_lim,
    sky,
)

sys.path.insert(0, str(paths.BRAINSTORM_DIR / "gemini_tests"))
from verif_donnees_gemini import da_kpc

FIXED_LO = 94.0
FIXED_HI = 219.0
SEED = 20261209
N_BOOT = 3999


def load_all_data() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Load frozen cores, rebuilt cores, historical CG4 quartets, and unified member table."""
    cores = pd.read_csv(paths.PARENT_CORES, dtype=dict.fromkeys(MEMBER_COLUMNS, str))
    cores["rad"] = cone_radius_arcmin(cores["theta_G_arcsec"])
    sats = pd.read_csv(paths.PARENT_SATELLITES, dtype={"objid": str})
    lim = read_lim(paths.LIM_GALAXIES)

    phot = attach_redshifts(
        clean_parent(
            pd.read_csv(paths.ZC_SDSS, dtype={"objid": str}),
            pd.read_csv(paths.ZC_LEGACY),
        ),
        lim,
        pd.read_csv(paths.ZC_DESI, dtype={"targetid": str}),
        pd.read_csv(paths.ZC_LAMOST),
        pd.read_csv(paths.ZC_NED, dtype={"objid": str}),
    )
    cores_geo = core_geometry(cores, sats, phot, lim)
    cones = annotate_cones(phot, cores_geo)

    # Deduplicate absent galaxies against Lim (< 6 arcsec and |dz| < 0.003) per R-2026-20.
    absent_dedup_ids = set(dedup_absent_against_lim(phot[phot["missing"]], lim)["objid"].astype(str))
    incoming = cones[
        cones["missing"]
        & cones["bright"]
        & cones["concordant"]
        & (cones["region"] == "core")
        & cones["objid"].astype(str).isin(absent_dedup_ids)
    ].copy()

    # Build rebuilt rosters for all 764 physical hosts.
    rebuilt_rows = []
    frozen_rows = []
    incoming_used: dict[str, dict] = {}
    n_brighter_incoming = 0

    for core in cores_geo.itertuples(index=False):
        gid = int(core.Group)
        f_members = tuple(str(getattr(core, col)) for col in MEMBER_COLUMNS)
        frozen_rows.append(
            dict(
                uid=f"parent_{gid}",
                Group=gid,
                is_cg=False,
                rij=float(core.rij),
                members=f_members,
                changed=False,
                entered=False,
            )
        )
        g_in = incoming[incoming["gid"] == gid]
        if (not core.ok) or g_in.empty:
            rebuilt_rows.append(
                dict(
                    uid=f"rebuilt_{gid}",
                    Group=gid,
                    is_cg=False,
                    rij=float(core.rij),
                    members=f_members,
                    changed=False,
                    entered=False,
                    n_brighter=0,
                )
            )
            continue

        s = sats[sats["Group"] == gid]
        cand = pd.concat(
            [
                pd.DataFrame(
                    dict(
                        ra=s["RA"].to_numpy(dtype=float),
                        dec=s["Dec"].to_numpy(dtype=float),
                        src="old",
                        objid=s["objid"].astype(str).to_numpy(),
                        r0=np.nan,
                        z_new=np.nan,
                        dm=np.nan,
                    )
                ),
                pd.DataFrame(
                    dict(
                        ra=g_in["ra"].to_numpy(dtype=float),
                        dec=g_in["dec"].to_numpy(dtype=float),
                        src=g_in["z_new_src"].astype(str).to_numpy(),
                        objid=g_in["objid"].astype(str).to_numpy(),
                        r0=g_in["r0"].to_numpy(dtype=float),
                        z_new=g_in["z_new"].to_numpy(dtype=float),
                        dm=g_in["dm"].to_numpy(dtype=float),
                    )
                ),
            ],
            ignore_index=True,
        )
        cand["d"] = sky(cand["ra"], cand["dec"]).separation(sky(core.bra, core.bdec)[0]).arcsec
        top = cand.nsmallest(3, "d")
        changed = bool((top["src"] != "old").any())
        if changed:
            rij_new = median_pair_separation_kpc(
                np.r_[core.bra, top["ra"].to_numpy(dtype=float)],
                np.r_[core.bdec, top["dec"].to_numpy(dtype=float)],
                float(core.zq),
            )
            r_members = (str(core.bgg_objid), *top["objid"].astype(str).tolist())
            n_brighter_core = 0
            for inc_row in top[top["src"] != "old"].itertuples(index=False):
                if np.isfinite(inc_row.dm) and inc_row.dm < 0:
                    n_brighter_incoming += 1
                    n_brighter_core += 1
                incoming_used[str(inc_row.objid)] = dict(
                    objid=str(inc_row.objid),
                    ra=float(inc_row.ra),
                    dec=float(inc_row.dec),
                    z_hel=float(inc_row.z_new),
                    da_kpc=float(da_kpc(inc_row.z_new)),
                    r0=float(inc_row.r0),
                    has_spec=True,
                    r0_fallback=False,
                )
        else:
            rij_new = float(core.rij)
            r_members = f_members
            n_brighter_core = 0

        rebuilt_rows.append(
            dict(
                uid=f"rebuilt_{gid}",
                Group=gid,
                is_cg=False,
                rij=float(rij_new),
                members=r_members,
                changed=changed,
                entered=(not bool(core.in_window)) and (FIXED_LO <= rij_new <= FIXED_HI),
                n_brighter=n_brighter_core,
            )
        )

    # Historical non-split CG4 quartets (all 62).
    historical = pd.read_csv(
        paths.WP0_GALAXIES_MASTER,
        dtype={"objid": str},
        usecols=["sample", "quartet_uid", "host_pc", "rij", "rank_M", "objid"],
    )
    historical = historical.loc[historical["sample"].eq("CG4")].sort_values(["quartet_uid", "rank_M"])
    cg_rows = []
    for uid, grp in historical.groupby("quartet_uid"):
        if grp["rank_M"].tolist() != [1, 2, 3, 4] or grp["host_pc"].nunique() != 1 or grp["rij"].nunique() != 1:
            raise ValueError(f"{uid}: ambiguous historical CG4 membership")
        cg_rows.append(
            dict(
                uid=str(uid),
                Group=int(grp["host_pc"].iloc[0]),
                is_cg=True,
                rij=float(grp["rij"].iloc[0]),
                members=tuple(grp["objid"].astype(str)),
                changed=False,
                entered=False,
            )
        )

    cg_df = pd.DataFrame(cg_rows)
    frozen_df = pd.DataFrame(frozen_rows)
    rebuilt_df = pd.DataFrame(rebuilt_rows)

    # Build unified member table covering every Lim member and every incoming member.
    needed_all = set().union(*cg_df["members"], *frozen_df["members"], *rebuilt_df["members"])
    needed_lim = needed_all - set(incoming_used)

    pc = pd.read_csv(
        paths.PARENT_GALAXIES,
        dtype={"objid": str},
        usecols=["Id", "Group", "objid", "RA", "Dec", "z", "zobs", "rmag"],
    )
    lim_slim = lim[["Id", "lim_host", "objid", "ra", "dec", "zcmb", "zsrc"]].rename(columns={"lim_host": "Group"})
    lim_members = pc.loc[pc["objid"].isin(needed_lim)].merge(lim_slim, on=["Id", "Group", "objid"], validate="1:1")
    if set(lim_members["objid"]) != needed_lim:
        missing_ids = needed_lim - set(lim_members["objid"])
        raise ValueError(f"Unresolved Lim quartet members: {len(missing_ids)}")

    # Attach uniform SDSS DR17 r0 to Lim members (< 3 arcsec), falling back to PC_Gals rmag only if absent.
    phot_distinct = phot.drop_duplicates("objid").reset_index(drop=True)
    pidx, pok = nearest(lim_members["ra"], lim_members["dec"], phot_distinct["ra"], phot_distinct["dec"], 3.0)
    dr17_r0 = np.where(pok, phot_distinct["r0"].to_numpy(dtype=float)[pidx], np.nan)
    fallback_mask = ~np.isfinite(dr17_r0)
    r0_final = np.where(fallback_mask, lim_members["rmag"].to_numpy(dtype=float), dr17_r0)

    lim_gal = pd.DataFrame(
        dict(
            objid=lim_members["objid"].astype(str).to_numpy(),
            ra=lim_members["ra"].to_numpy(dtype=float),
            dec=lim_members["dec"].to_numpy(dtype=float),
            z_hel=lim_members["zobs"].to_numpy(dtype=float),
            da_kpc=da_kpc(lim_members["z"].to_numpy(dtype=float)),
            r0=r0_final,
            has_spec=lim_members["zsrc"].isin([0, 1, 2, 5, 6]).to_numpy(dtype=bool)
            & np.isfinite(lim_members["zobs"].to_numpy(dtype=float)),
            r0_fallback=fallback_mask,
        )
    )
    inc_gal = pd.DataFrame(list(incoming_used.values())) if incoming_used else pd.DataFrame(columns=lim_gal.columns)
    galaxies = pd.concat([lim_gal, inc_gal], ignore_index=True).drop_duplicates("objid").set_index("objid", drop=False)
    print(f"Incoming members brighter than frozen BGG: {n_brighter_incoming}")
    return cg_df, frozen_df, rebuilt_df, galaxies


def report_arm(values: ValueStore, prefix: str, rows: pd.DataFrame) -> tuple[float, float, float, int]:
    """Record counts, raw rates, and adjusted inclusive CG4 - all-cores contrast."""
    cg = rows[rows["is_cg"]]
    pa = rows[~rows["is_cg"]]
    common = set(cg["members"]) & set(pa["members"])
    for tag, arm in (("cg", cg), ("all", pa)):
        pos = int(arm["positives"].sum())
        pairs = len(set().union(*arm["pairs"])) if len(arm) else 0
        values.add_count(f"{prefix}_{tag}_n", len(arm))
        values.add_count(f"{prefix}_{tag}_sats", 3 * len(arm))
        values.add_count(f"{prefix}_{tag}_pos", pos)
        values.add_count(f"{prefix}_{tag}_pairs", pairs)
        values.add_percent(f"{prefix}_{tag}_rate", float(arm["fraction"].mean()), 1)
    values.add_count(f"{prefix}_shared_n", len(common))
    values.add_count(f"{prefix}_hosts", int(rows["Group"].nunique()))
    values.add_count(f"{prefix}_fallback_mag", int(rows["fallback_mag"].sum()))
    values.add_count(f"{prefix}_missing_mag", int(rows["missing_mag"].sum()))

    est, lo, hi, sing = adjusted_inclusive_difference(rows, seed=SEED, n_draws=N_BOOT)
    values.add_estimate(f"{prefix}_diff", est, lo, hi, 1, scale=100.0)
    values.add_count(f"{prefix}_singular", sing)
    print(
        f"  {prefix:14s}: CG4={int(cg.positives.sum())}/{3*len(cg)} ({cg.fraction.mean():.1%}, {len(cg)} q) "
        f"vs all={int(pa.positives.sum())}/{3*len(pa)} ({pa.fraction.mean():.1%}, {len(pa)} q, shared={len(common)}) "
        f"-> adjusted {100*est:+.2f} [{100*lo:+.2f}, {100*hi:+.2f}] pts (singular={sing}, fallback_r0={int(rows.fallback_mag.sum())})"
    )
    return est, lo, hi, sing


def main() -> None:
    values = ValueStore("gemini_rebuilt_core_pairs", source=__file__)
    cg_df, frozen_df, rebuilt_df, galaxies = load_all_data()

    n_changed_all = int(rebuilt_df["changed"].sum())
    values.add_count("rcp_changed_all", n_changed_all)
    # Descriptive (added after the first run): incoming members brighter than the frozen BGG,
    # which stays the core centre and the non-target member as registered.
    values.add_count("rcp_brighter_members_n", int(rebuilt_df["n_brighter"].sum()))
    values.add_count("rcp_brighter_cores_n", int(rebuilt_df["n_brighter"].gt(0).sum()))
    print(f"Total rebuilt parent cores with changed membership (deduped against Lim): {n_changed_all}/{len(rebuilt_df)}")

    # ------------------------------------------------------------------ 1. Parity on frozen rosters (94-219 kpc)
    print("\n=== 1. Parity control on frozen rosters (94-219 kpc, |Delta r0| <= 2.5, heliocentric) ===")
    frozen_win = pd.concat(
        [
            cg_df[cg_df["rij"].between(FIXED_LO, FIXED_HI)],
            frozen_df[frozen_df["rij"].between(FIXED_LO, FIXED_HI)],
        ],
        ignore_index=True,
    )
    frozen_rows = measure_quartets_mag(frozen_win, galaxies)
    report_arm(values, "rcp_frozen", frozen_rows)

    # ------------------------------------------------------------------ 2. Primary: rebuilt cores, fixed 94-219 kpc
    print("\n=== 2. Primary sensitivity: rebuilt parent cores in fixed 94-219 kpc window ===")
    rebuilt_win_pa = rebuilt_df[rebuilt_df["rij"].between(FIXED_LO, FIXED_HI)].copy()
    rebuilt_win = pd.concat(
        [cg_df[cg_df["rij"].between(FIXED_LO, FIXED_HI)], rebuilt_win_pa],
        ignore_index=True,
    )
    rebuilt_rows = measure_quartets_mag(rebuilt_win, galaxies)
    report_arm(values, "rcp_fixed", rebuilt_rows)

    # Paired change rebuilt - frozen (R-2026-22, documented after an exploratory calculation).
    shift, shift_lo, shift_hi, shift_sing = paired_rebuild_shift(frozen_rows, rebuilt_rows, seed=SEED, n_draws=N_BOOT)
    values.add_estimate("rcp_shift", shift, shift_lo, shift_hi, 1, scale=100.0)
    values.add_count("rcp_shift_singular", shift_sing)
    print(f"  paired shift rebuilt - frozen: {100*shift:+.2f} [{100*shift_lo:+.2f}, {100*shift_hi:+.2f}] pts "
          f"(same host draws, singular={shift_sing})")

    # Breakdown of rebuilt parent cores in fixed window: unchanged, changed-staying, newly-entering, exited.
    frozen_win_gids = set(frozen_df.loc[frozen_df["rij"].between(FIXED_LO, FIXED_HI), "Group"])
    rebuilt_win_gids = set(rebuilt_win_pa["Group"])
    exited_gids = frozen_win_gids - rebuilt_win_gids
    entered_gids = rebuilt_win_gids - frozen_win_gids
    pa_rows = rebuilt_rows[~rebuilt_rows["is_cg"]]
    stay_unchanged = pa_rows[(~pa_rows["changed"]) & (~pa_rows["entered"])]
    stay_changed = pa_rows[pa_rows["changed"] & (~pa_rows["entered"])]
    newly_entered = pa_rows[pa_rows["entered"]]

    values.add_count("rcp_fixed_exited_n", len(exited_gids))
    rebuilt_rij = rebuilt_df.set_index("Group")["rij"]
    values.add_count("rcp_fixed_exited_below_n", int((rebuilt_rij.loc[sorted(exited_gids)] < FIXED_LO).sum()))
    values.add_count("rcp_fixed_exited_above_n", int((rebuilt_rij.loc[sorted(exited_gids)] > FIXED_HI).sum()))
    n_brighter_fixed = int(rebuilt_win_pa["n_brighter"].gt(0).sum())
    values.add_count("rcp_brighter_fixed_n", n_brighter_fixed)
    print(f"    rebuilt window cores with an incoming member brighter than the frozen BGG: {n_brighter_fixed}")
    values.add_count("rcp_fixed_entered_n", len(entered_gids))
    values.add_count("rcp_fixed_stay_changed_n", len(stay_changed))
    values.add_count("rcp_fixed_stay_unchanged_n", len(stay_unchanged))
    for tag, sub in (
        ("unchanged", stay_unchanged),
        ("stay_changed", stay_changed),
        ("entered", newly_entered),
    ):
        pos = int(sub["positives"].sum())
        rate = float(sub["fraction"].mean()) if len(sub) else np.nan
        values.add_count(f"rcp_fixed_{tag}_pos", pos)
        values.add_percent(f"rcp_fixed_{tag}_rate", rate, 1)
        print(f"    breakdown {tag:12s}: {len(sub):3d} cores, {pos:2d}/{3*len(sub):3d} sats ({rate:.1%})")
    print(f"    exited 94-219 kpc: {len(exited_gids)} cores | entered 94-219 kpc: {len(entered_gids)} cores")

    # ------------------------------------------------------------------ 3. Secondary: recomputed 5th-95th percentiles
    print("\n=== 3. Secondary sensitivity: recomputed 5th-95th percentile window ===")
    pct_lo, pct_hi = common_percentile_window(cg_df["rij"].to_numpy(), rebuilt_df["rij"].to_numpy())
    values.add("rcp_pct_lo", pct_lo, 1)
    values.add("rcp_pct_hi", pct_hi, 1)
    print(f"  Recomputed 5th-95th overlap window: [{pct_lo:.1f}, {pct_hi:.1f}] kpc")
    # Same rule with the historical controls and with the frozen parent (R-2026-22): separates the
    # change of reference population from the effect of the recovered redshifts.
    hist = pd.read_csv(paths.WP0_GALAXIES_MASTER, usecols=["sample", "quartet_uid", "rij"])
    hist_ctrl = hist.loc[hist["sample"].eq("Control4C")].drop_duplicates("quartet_uid")["rij"].to_numpy()
    hist_lo, hist_hi = common_percentile_window(cg_df["rij"].to_numpy(), hist_ctrl)
    frozen_lo, frozen_hi = common_percentile_window(cg_df["rij"].to_numpy(), frozen_df["rij"].to_numpy())
    values.add("rcp_pct_lo_hist", hist_lo, 1)
    values.add("rcp_pct_lo_frozen", frozen_lo, 1)
    print(f"  Same rule with historical Control4C: [{hist_lo:.1f}, {hist_hi:.1f}] kpc; "
          f"with the frozen parent: [{frozen_lo:.1f}, {frozen_hi:.1f}] kpc")
    pct_win = pd.concat(
        [
            cg_df[cg_df["rij"].between(pct_lo, pct_hi)],
            rebuilt_df[rebuilt_df["rij"].between(pct_lo, pct_hi)],
        ],
        ignore_index=True,
    )
    pct_rows = measure_quartets_mag(pct_win, galaxies)
    report_arm(values, "rcp_pct", pct_rows)

    export = rebuilt_rows.assign(
        members=rebuilt_rows["members"].map(lambda ids: "|".join(sorted(ids))),
        pairs=rebuilt_rows["pairs"].map(lambda ps: "|".join("+".join(p) for p in sorted(ps))),
    )
    out_csv = paths.OUTPUT_DIR / "optical" / "rebuilt_core_pairs.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    write_text_atomic(out_csv, export.to_csv(index=False))
    values.write()


if __name__ == "__main__":
    main()
