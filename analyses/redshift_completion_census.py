"""R-2026-11: galaxies missing from the Lim catalogue around the frozen parent cores, and their redshifts.

Descriptive census (counts only: no bootstrap, no contrast of galaxy properties
between arms). Around each of the 764 parent cores of R-2026-04, within
min(3 theta_G, 60 arcmin), the photometric parent is the set of SDSS DR17
galaxies with r < 17.77 and a clean Legacy Surveys DR9 counterpart. A galaxy is
"absent" when no Lim et al. (2017) entry lies within 3 arcsec; absent galaxies
take the first redshift found in SDSS DR17, DESI DR1, LAMOST DR5, then NED.

A. how many galaxies Lim lacks, as a function of the nearest-neighbour distance,
   and how many redshifts the later surveys recover;
B. cores whose roster changes: a recovered galaxy, within 1000 km/s of the core
   and at most 3 mag fainter than the BGG, lies closer to the BGG than the
   outermost current satellite; new R_ij and migration between R_ij bins;
C. approximate Hickson isolation (theta_N / theta_G >= 3, no surface
   brightness criterion) of the changed cores that end below 94 kpc;
D. possible shreds among the incoming members (closer to an existing member
   than twice its SDSS Petrosian r50);
E. satellites of the 94-219 kpc window (R-2026-05 classes P30 and reference)
   with a companion absent from Lim, within |delta r| <= 2.5 mag.

Inputs: frozen parent tables, the Lim catalogue, the R-2026-05 roster in
output/optical, and the cones of data/external/redshift_completion.
"""

import numpy as np
import pandas as pd
from astropy import units as u

from cg3 import paths
from cg3.latex_values import ValueStore, write_text_atomic
from cg3.zcompletion import (MATCH_ARCSEC, annotate_cones, attach_redshifts, clean_parent,
                             cone_radius_arcmin, core_geometry, kpc_per_arcsec, median_pair_separation_kpc,
                             minimal_enclosing_circle, nearest, read_lim, rij_bin, sky, tangent_plane,
                             velocity_offset_kms)

GAMA_FIELDS = {"G09": (129.0, 141.0, -2.0, 3.0), "G12": (174.0, 186.0, -3.0, 2.0), "G15": (211.5, 223.5, -2.0, 3.0)}
NN_BINS = ((0, 30, "lt30"), (30, 55, "30_55"), (55, 90, "55_90"), (90, np.inf, "gt90"))
LOW_Z = 0.06            # "low redshift" for the recovered galaxies (Lim stops at z ~ 0.2, the cores at 0.0452)
COMPANION_DMAG = 2.5    # companion magnitude window around a satellite
ISOLATION = 3.0


def load():
    cores = pd.read_csv(paths.PARENT_CORES, dtype={k: str for k in ("bgg_objid", "sat1_objid", "sat2_objid",
                                                                     "sat3_objid")})
    cores["rad"] = cone_radius_arcmin(cores.theta_G_arcsec)
    sats = pd.read_csv(paths.PARENT_SATELLITES, dtype={"objid": str})
    lim = read_lim(paths.LIM_GALAXIES)
    phot = attach_redshifts(clean_parent(pd.read_csv(paths.ZC_SDSS, dtype={"objid": str}),
                                         pd.read_csv(paths.ZC_LEGACY)),
                            lim, pd.read_csv(paths.ZC_DESI, dtype={"targetid": str}),
                            pd.read_csv(paths.ZC_LAMOST), pd.read_csv(paths.ZC_NED, dtype={"objid": str}))
    roster = pd.read_csv(paths.OPTICAL_ROSTER, dtype={"objid": str})
    return cores, sats, lim, phot, roster


# ---------------------------------------------------------------------------------------------- A
def holes(phot, cones, cores, lim, values):
    print("A. Galaxies absent from Lim and redshifts recovered")
    print(f"   clean photometric parent (SDSS r<17.77 with a clean LS DR9 counterpart): "
          f"{phot.objid.nunique()} distinct galaxies around {phot.gid.nunique()} cores")
    located = int(cores.ok.sum())
    print(f"   cores whose BGG is found in its cone: {located}/{len(cores)}")
    distinct = cones.drop_duplicates("objid")
    print(f"   galaxies in those cones: {len(distinct)}; absent from Lim: {int(distinct.missing.sum())} "
          f"({distinct.missing.mean():.1%}); at r<17.5: {distinct[distinct.r0 < 17.5].missing.mean():.1%}")
    values.add_count("zc_parent_n", len(distinct))
    values.add_count("zc_cores_located", located)
    values.add_percent("zc_absent", distinct.missing.mean(), 1)

    inner = cones[cones.region != "out"].drop_duplicates("objid")
    print("   absent fraction against the distance to the nearest photometric neighbour:")
    for lo, hi, tag in NN_BINS:
        s = inner[(inner.nn_phot >= lo) & (inner.nn_phot < hi)]
        print(f"     [{lo:>2}, {hi}) arcsec: {len(s):6d} galaxies, absent {s.missing.mean():.1%}")
        values.add_percent(f"zc_absent_nn_{tag}", s.missing.mean(), 1)

    absent = inner[inner.missing]
    print(f"   absent galaxies: {len(absent)}; with a redshift from any source {absent.z_new.notna().mean():.1%}")
    for src in ("sdss", "desi", "lamost", "ned"):
        print(f"     first source {src:6s}: {(absent.z_new_src == src).sum():5d}")
    sdss_z = absent.loc[absent.z_new_src == "sdss", "z_new"]
    print(f"   SDSS DR17 recoveries lie behind the cores: median z = {sdss_z.median():.3f}")
    values.add_percent("zc_absent_with_z", absent.z_new.notna().mean())
    values.add_percent("zc_absent_without_z", absent.z_new.isna().mean())

    low = absent[absent.z_new < LOW_Z]
    counts = low.z_new_src.value_counts()
    print(f"   recovered at z < {LOW_Z}: {len(low)} " + str({k: int(v) for k, v in counts.items()}))
    values.add_count("zc_lowz_n", len(low))
    for src in ("desi", "ned", "lamost", "sdss"):
        values.add_count(f"zc_lowz_{src}", int(counts.get(src, 0)))

    # duplicates of Lim galaxies: recovered galaxy within 6 arcsec and 0.003 in z of a Lim entry
    idx, close = nearest(low.ra, low.dec, lim.ra, lim.dec, 6.0)
    dup = close & (np.abs(low.z_new.to_numpy() - lim.zcmb.to_numpy()[idx]) < 0.003)
    print(f"   possible duplicates of a Lim galaxy (< 6 arcsec, |dz| < 0.003): {int(dup.sum())}")
    values.add_count("zc_lowz_duplicates", int(dup.sum()))

    covered = cones.groupby("gid").z_desi.apply(lambda s: s.notna().any())
    print(f"   cones with at least one good DESI DR1 redshift: {int(covered.sum())}/{len(covered)}")
    values.add_count("zc_desi_cores", int(covered.sum()))
    seen = inner[inner.in_lim]
    print(f"   Lim galaxies re-observed by DESI DR1: {seen.z_desi.notna().mean():.1%}")
    values.add_percent("zc_desi_reobserved", seen.z_desi.notna().mean(), 1)
    known = cones[cones.missing].drop_duplicates("objid").copy()
    known = known[known[["z_sdss", "z_desi", "z_lamost", "z_ned"]].min(axis=1) < 0.05]
    known["desi_cone"] = known.gid.map(covered)
    for flag, g in known.groupby("desi_cone"):
        label = "inside DESI DR1" if flag else "outside DESI DR1"
        print(f"   low-z holes {label}: {len(g)}, filled by DESI {g.z_desi.notna().mean():.0%}, "
              f"NED only {int((g.z_ned.notna() & g.z_desi.isna()).sum())}")
    inside = known[known.desi_cone]
    values.add_percent("zc_desi_fill", inside.z_desi.notna().mean())

    in_gama = np.zeros(len(cores), dtype=bool)
    for ra0, ra1, de0, de1 in GAMA_FIELDS.values():
        in_gama |= (cores.RA_c.between(ra0, ra1) & cores.Dec_c.between(de0, de1)).to_numpy()
    n_cg4 = int((in_gama & cores["sample"].eq("CG4").to_numpy()).sum())
    print(f"   cores inside GAMA G09/G12/G15: {int(in_gama.sum())} (CG4: {n_cg4})")
    values.add_count("zc_gama_cores", int(in_gama.sum()))
    values.add_count("zc_gama_cg4", n_cg4)


# ---------------------------------------------------------------------------------------------- B
def incoming_candidates(cones):
    return cones[cones.missing & cones.bright & cones.concordant & (cones.region == "core")]


def new_rosters(cones, cores, sats):
    """For each core with an incoming candidate: the three galaxies nearest to the BGG among old and new."""
    rows, members = [], {}
    new = incoming_candidates(cones)
    for gid, g in new.groupby("gid"):
        core = cores.loc[cores.Group == gid].iloc[0]
        s = sats[sats.Group == gid]
        cand = pd.concat([pd.DataFrame(dict(ra=s.RA.to_numpy(), dec=s.Dec.to_numpy(), src="old",
                                            objid=s.objid.to_numpy())),
                          pd.DataFrame(dict(ra=g.ra.to_numpy(), dec=g.dec.to_numpy(), src=g.z_new_src.to_numpy(),
                                            objid=g.objid.to_numpy()))], ignore_index=True)
        cand["d"] = sky(cand.ra, cand.dec).separation(sky(core.bra, core.bdec)[0]).arcsec
        top = cand.nsmallest(3, "d")
        members[gid] = top
        rows.append(dict(Group=gid, sample=core["sample"], in_window=core.in_window, rij_frozen=core.rij,
                         rij_old=median_pair_separation_kpc(np.r_[core.bra, s.RA], np.r_[core.bdec, s.Dec], core.zq),
                         rij_new=median_pair_separation_kpc(np.r_[core.bra, top.ra], np.r_[core.bdec, top.dec],
                                                            core.zq),
                         n_in=int((top.src != "old").sum()),
                         sources="+".join(sorted(set(top.src) - {"old"}))))
    return pd.DataFrame(rows), members


def roster_changes(cones, cores, sats, values):
    print("\nB. Cores whose roster changes with the recovered redshifts")
    rs, members = new_rosters(cones, cores, sats)
    rs = rs[rs.n_in > 0].reset_index(drop=True)
    print(f"   check, recomputed against frozen R_ij: median |difference| = "
          f"{np.median(np.abs(rs.rij_frozen - rs.rij_old)):.2f} kpc")
    located = cores[cores.ok]
    print(f"   changed cores: {len(rs)}/{len(located)} ({len(rs) / len(located):.1%}); by sample "
          + str(rs["sample"].value_counts().to_dict()))
    change = np.median(rs.rij_new / rs.rij_old - 1)
    print(f"   median relative change of R_ij: {change:+.1%}")
    print(f"   incoming members: {int(rs.n_in.sum())}; sources " + str(rs.sources.value_counts().to_dict()))
    rs["bin_old"], rs["bin_new"] = rij_bin(rs.rij_old), rij_bin(rs.rij_new)
    print("   migration between R_ij bins (rows: frozen roster; columns: completed roster):")
    print("   " + pd.crosstab(rs.bin_old, rs.bin_new, margins=True).to_string().replace("\n", "\n   "))
    before = int((located.rij < 94).sum())
    after = before - int(((rs.rij_old < 94) & (rs.rij_new >= 94)).sum()) + int(((rs.rij_old >= 94)
                                                                                 & (rs.rij_new < 94)).sum())
    window_to_tight = int(((rs.bin_old == "94-219") & (rs.bin_new == "<94")).sum())
    print(f"   cores below 94 kpc: {before} -> {after}; window cores that move below 94 kpc: {window_to_tight}")
    print(f"   window cores whose roster changes: {int(rs.in_window.sum())} (CG4: "
          f"{int((rs.in_window & rs['sample'].eq('CG4')).sum())})")
    values.add_count("zc_roster_changed", len(rs))
    values.add_percent("zc_roster_changed_pct", len(rs) / len(located), 1)
    values.add_count("zc_roster_changed_cg4", int(rs["sample"].eq("CG4").sum()))
    values.add_percent("zc_rij_change", -change)
    values.add_count("zc_incoming_n", int(rs.n_in.sum()))
    values.add_count("zc_lt94_before", before)
    values.add_count("zc_lt94_after", after)
    values.add_count("zc_window_to_lt94", window_to_tight)
    values.add_count("zc_window_changed", int(rs.in_window.sum()))
    values.add_count("zc_cg4_lt94", int(((located.rij < 94) & located["sample"].eq("CG4")).sum()))
    return rs, members


# ---------------------------------------------------------------------------------------------- C
def isolation_of_tight_cores(rs, members, cones, cores, values):
    print("\nC. Approximate isolation of the changed cores that end below 94 kpc")
    rows = []
    for r in rs[rs.rij_new < 94].itertuples():
        core = cores.loc[cores.Group == r.Group].iloc[0]
        top = members[r.Group]
        cone = cones[cones.gid == r.Group].copy()
        pts = np.vstack([[0.0, 0.0], tangent_plane(top.ra, top.dec, core.bra, core.bdec)])
        centre, theta_g = minimal_enclosing_circle(pts)
        quartet = sky(np.r_[core.bra, top.ra], np.r_[core.bdec, top.dec])
        _, sep, _ = sky(cone.ra, cone.dec).match_to_catalog_sky(quartet)
        others = cone[(sep.arcsec >= MATCH_ARCSEC) & (cone.r0 <= core.br0 + 3.0)].copy()
        xy = tangent_plane(others.ra, others.dec, core.bra, core.bdec)
        others["dc"] = np.hypot(xy[:, 0] - centre[0], xy[:, 1] - centre[1])
        z_n = np.where(others.in_lim, others.lim_z, others.z_new)  # Lim: CMB frame; new: heliocentric
        z_ref = np.where(others.in_lim, core.zq, core.zref)
        dv = np.abs(velocity_offset_kms(z_n, z_ref))
        conc = np.isfinite(dv) & (dv <= 1000.0)
        noz = ~np.isfinite(z_n)
        th_conc = others.dc[conc].min() if conc.any() else np.inf
        th_any = others.dc[conc | noz].min() if (conc | noz).any() else np.inf
        rows.append(dict(Group=r.Group, sample=r.sample, rij_old=round(r.rij_old), rij_new=round(r.rij_new),
                         theta_G=round(theta_g, 1), cone=round(core.rad * 60), ratio_conc=round(th_conc / theta_g, 2),
                         ratio_with_noz=round(th_any / theta_g, 2), sources=r.sources))
    t = pd.DataFrame(rows).sort_values("ratio_conc", ascending=False)
    print("   " + t.to_string(index=False).replace("\n", "\n   "))
    passing = int((t.ratio_conc >= ISOLATION).sum())
    strict = int((t.ratio_with_noz >= ISOLATION).sum())
    print(f"   isolated (concordant neighbours only): {passing}/{len(t)}; counting neighbours without "
          f"redshift as well: {strict}")
    values.add_count("zc_lt94_changed", len(t))
    values.add_count("zc_lt94_isolated", passing)
    values.add_count("zc_lt94_isolated_strict", strict)


# ---------------------------------------------------------------------------------------------- D
def shreds(members, cores, sats, phot, values):
    print("\nD. Possible shreds among the incoming members")
    distinct = phot.drop_duplicates("objid")
    rows = []
    for gid, top in members.items():
        core = cores.loc[cores.Group == gid].iloc[0]
        s = sats[sats.Group == gid]
        old = pd.DataFrame(dict(ra=np.r_[core.bra, s.RA], dec=np.r_[core.bdec, s.Dec]))
        i, ok = nearest(old.ra, old.dec, distinct.ra, distinct.dec, MATCH_ARCSEC)
        old["r50"] = np.where(ok, distinct.r50.to_numpy()[i], np.nan)
        for gal in top[top.src != "old"].itertuples():
            d = sky(old.ra, old.dec).separation(sky(gal.ra, gal.dec)[0]).arcsec
            k = int(np.argmin(d))
            rows.append(dict(Group=gid, objid=gal.objid, d=d[k], ratio=d[k] / old.r50.iloc[k]))
    t = pd.DataFrame(rows)
    suspect = int((t.ratio < 2).sum())
    print(f"   incoming members: {len(t)}; closer than 2 r50 to an existing member: {suspect}; "
          f"distance quantiles (5, 25, 50 %): {np.percentile(t.d, [5, 25, 50]).round(1)} arcsec")
    values.add_count("zc_shreds", suspect)


# ---------------------------------------------------------------------------------------------- E
def hidden_companions(phot, cores, sats, roster, values):
    print("\nE. Window satellites with a companion absent from Lim (R-2026-05 classes, attrition only)")
    absent = phot[phot.missing].drop_duplicates("objid").reset_index(drop=True)
    distinct = phot.drop_duplicates("objid")
    s = sats.merge(cores[["Group", "RA_c", "Dec_c", "theta_G_arcsec", "rad"]], on="Group", how="left")
    i, ok = nearest(s.RA, s.Dec, distinct.ra, distinct.dec, MATCH_ARCSEC)
    s["r0"] = np.where(ok, distinct.r0.to_numpy()[i], np.nan)
    pos = sky(s.RA, s.Dec)
    s["d_c"] = pos.separation(sky(s.RA_c, s.Dec_c)).arcsec
    scale = kpc_per_arcsec(s.zobs)
    for rp, dv_max in ((30, 300.0), (100, 1000.0)):
        radius = rp / scale
        s[f"cov{rp}"] = (s.d_c + radius) <= np.minimum(3 * s.theta_G_arcsec, s.rad * 60)
        n_all, n_conc, n_noz = np.zeros(len(s), int), np.zeros(len(s), int), np.zeros(len(s), int)
        si, ai, sep, _ = sky(absent.ra, absent.dec).search_around_sky(pos, radius.max() * u.arcsec)
        r0_sat, r0_abs = s.r0.to_numpy(), absent.r0.to_numpy()
        z_abs, z_sat = absent.z_new.to_numpy(), s.zobs.to_numpy()
        for k, a, d in zip(si, ai, sep.arcsec):
            if d > radius[k] or d < 1.0 or not np.isfinite(r0_sat[k]) or abs(r0_abs[a] - r0_sat[k]) > COMPANION_DMAG:
                continue
            n_all[k] += 1
            if np.isfinite(z_abs[a]):
                n_conc[k] += abs(velocity_offset_kms(z_abs[a], z_sat[k])) <= dv_max
            else:
                n_noz[k] += 1
        s[f"hid{rp}"], s[f"hid{rp}_conc"], s[f"hid{rp}_noz"] = n_all, n_conc, n_noz
    m = roster.merge(s[["objid", "in_window", "hid30", "hid30_conc", "hid30_noz", "hid100", "hid100_conc",
                        "hid100_noz", "cov100"]], on="objid", how="left", validate="1:1")
    m = m[m.in_window.eq(True)]
    p30 = m[m.p30]
    ref = m[m.reference]
    gain = m[~m.p30 & (m.hid30_conc > 0)]
    unknown = m[~m.p30 & (m.hid30_noz > 0)]
    print(f"   window satellites in the R-2026-05 roster: {len(m)}; observed P30: {len(p30)}")
    print(f"   non-P30 satellites that a recovered companion (< 30 kpc, <= 300 km/s) would make P30: {len(gain)} "
          + str(gain["sample"].value_counts().to_dict()))
    print(f"   non-P30 satellites with a companion < 30 kpc still without redshift: {len(unknown)} "
          + str(unknown["sample"].value_counts().to_dict()))
    print(f"   reference satellites: {len(ref)}; with a companion absent from Lim < 100 kpc: "
          f"{int((ref.hid100 > 0).sum())} (recovered and within 1000 km/s {int((ref.hid100_conc > 0).sum())}, "
          f"without redshift {int((ref.hid100_noz > 0).sum())}); < 30 kpc: {int((ref.hid30 > 0).sum())}")
    values.add_count("zc_window_sats", len(m))
    values.add_count("zc_p30_obs", len(p30))
    values.add_count("zc_p30_gain", len(gain))
    values.add_count("zc_p30_gain_cg4", int(gain["sample"].eq("CG4").sum()))
    values.add_count("zc_p30_unknown", len(unknown))
    values.add_count("zc_ref_n", len(ref))
    values.add_count("zc_ref_hidden", int((ref.hid100 > 0).sum()))
    values.add_percent("zc_ref_hidden_pct", (ref.hid100 > 0).mean(), 1)
    values.add_count("zc_ref_hidden_conc", int((ref.hid100_conc > 0).sum()))
    values.add_count("zc_ref_hidden_noz", int((ref.hid100_noz > 0).sum()))
    values.add_count("zc_ref_hidden30", int((ref.hid30 > 0).sum()))


def main():
    values = ValueStore("claude_redshift_completion_census", source=__file__)
    cores, sats, lim, phot, roster = load()
    cores = core_geometry(cores, sats, phot, lim)
    cones = annotate_cones(phot, cores)
    holes(phot, cones, cores, lim, values)
    rs, members = roster_changes(cones, cores, sats, values)
    isolation_of_tight_cores(rs, members, cones, cores, values)
    shreds(members, cores, sats, phot, values)
    hidden_companions(phot, cores, sats, roster, values)
    paths.ZC_CORE_CHANGES.parent.mkdir(parents=True, exist_ok=True)
    write_text_atomic(paths.ZC_CORE_CHANGES, rs.drop(columns=["bin_old", "bin_new"]).to_csv(index=False))
    values.write()


if __name__ == "__main__":
    main()
