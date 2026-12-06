"""Completed-redshift optical companion classes and full-parent visual control (R-2026-12)."""

from __future__ import annotations

from collections.abc import Collection, Mapping

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from cg3.optical import sky_vectors
from cg3.visual_control import CALIPERS, match_appearance
from cg3.zcompletion import cone_radius_arcmin, kpc_per_arcsec, nearest, sky, velocity_offset_kms

C_KMS = 299792.458
LIM_SPEC_ZSRC = {0, 1, 2, 5, 6}
COMPANION_DMAG = 2.5


def dedup_absent_against_lim(absent: pd.DataFrame, lim: pd.DataFrame) -> pd.DataFrame:
    """Drop absent galaxies that are likely duplicates (< 6 arcsec and |dz| < 0.003) of a Lim galaxy."""
    if absent.empty:
        return absent.copy()
    out = absent.drop_duplicates("objid").reset_index(drop=True)
    idx, close = nearest(out.ra, out.dec, lim.ra, lim.dec, 6.0)
    z_new = out.z_new.to_numpy(dtype=float)
    z_lim = lim.zcmb.to_numpy(dtype=float)[idx]
    is_dup = close & np.isfinite(z_new) & np.isfinite(z_lim) & (np.abs(z_new - z_lim) < 0.003)
    return out.loc[~is_dup].reset_index(drop=True)


def completed_companion_roster(
    targets: pd.DataFrame,
    lim: pd.DataFrame,
    phot_distinct: pd.DataFrame,
    absent_dedup: pd.DataFrame,
    cores: pd.DataFrame,
    exclude: Mapping[str, Collection[str]] | None = None,
) -> pd.DataFrame:
    """Classify each target satellite using Lim+17 supplemented by R-2026-11 recovered neighbours.

    Parameters
    ----------
    targets
        Parent satellites with ``Group``, ``objid``, ``Id``, ``RA``, ``Dec``, ``z`` (CMB),
        ``zobs`` (heliocentric), ``da_kpc``, ``log_mass``.
    lim
        Canonical Lim+17 galaxy table (from :func:`cg3.optical.canonical_galaxies`).
    phot_distinct
        Deduplicated clean SDSS DR17 + LS DR9 photometric parent (with ``ra``, ``dec``, ``r0``, ``r50``).
    absent_dedup
        Clean photometric galaxies absent from Lim and deduplicated against Lim
        (with ``objid``, ``ra``, ``dec``, ``r0``, ``r50``, ``z_new``, ``z_new_src``).
    cores
        Frozen parent cores with ``Group``, ``RA_c``, ``Dec_c``, ``theta_G_arcsec``.
    exclude
        Optional map from a target objid to Lim objids that cannot be its companion
        below 30 kpc (R-2026-14 removes the other core members). The coverage and
        isolated-reference flags are unchanged.
    """
    t = targets.reset_index(drop=True).copy()
    c_meta = cores[["Group", "RA_c", "Dec_c", "theta_G_arcsec"]].copy()
    c_meta["rad_arcsec"] = np.minimum(
        3.0 * c_meta["theta_G_arcsec"].to_numpy(dtype=float),
        cone_radius_arcmin(c_meta["theta_G_arcsec"].to_numpy(dtype=float)) * 60.0,
    )
    t = t.merge(c_meta, on="Group", how="left", validate="m:1")

    # Attach uniform SDSS DR17 r0 and r50 to targets and to Lim galaxies
    ti, tok = nearest(t.RA, t.Dec, phot_distinct.ra, phot_distinct.dec, 3.0)
    t["target_r0"] = np.where(tok, phot_distinct.r0.to_numpy(dtype=float)[ti], np.nan)
    t["target_r50"] = np.where(tok, phot_distinct.r50.to_numpy(dtype=float)[ti], np.nan)

    li, lok = nearest(lim.ra, lim.dec, phot_distinct.ra, phot_distinct.dec, 3.0)
    lim_r0 = np.where(lok, phot_distinct.r0.to_numpy(dtype=float)[li], np.nan)

    # Cone coverage for 100 kpc around each satellite
    d_c = sky(t.RA, t.Dec).separation(sky(t.RA_c, t.Dec_c)).arcsec
    scale_kpc = kpc_per_arcsec(t.zobs.to_numpy(dtype=float))
    cov100 = (d_c + 100.0 / scale_kpc) <= t.rad_arcsec.to_numpy(dtype=float)

    # Spatial trees
    lim_xyz = sky_vectors(lim.ra.to_numpy(dtype=float), lim.dec.to_numpy(dtype=float))
    lim_tree = cKDTree(lim_xyz)
    lim_lookup = pd.Series(lim.index.to_numpy(), index=lim.objid.to_numpy())

    abs_xyz = sky_vectors(absent_dedup.ra.to_numpy(dtype=float), absent_dedup.dec.to_numpy(dtype=float))
    abs_tree = cKDTree(abs_xyz) if len(absent_dedup) > 0 else None

    abs_objid = absent_dedup.objid.to_numpy(dtype=str)
    abs_r0 = absent_dedup.r0.to_numpy(dtype=float)
    abs_z = absent_dedup.z_new.to_numpy(dtype=float)
    abs_src = absent_dedup.z_new_src.astype(str).to_numpy()

    lim_objid = lim.objid.to_numpy(dtype=str)
    lim_host = lim.lim_host.to_numpy()
    lim_zcmb = lim.zcmb.to_numpy(dtype=float)
    lim_zsrc = lim.zsrc.to_numpy()
    lim_logm = lim.log_mass.to_numpy(dtype=float)
    lim_id = lim.Id.to_numpy()

    rows = []
    for k, target in enumerate(t.itertuples(index=False)):
        i_lim = int(lim_lookup.at[target.objid])
        if lim_id[i_lim] != target.Id:
            raise ValueError(f"Target {target.objid} did not resolve to its PC Lim spectrum")

        # 1. Lim neighbours within 100 kpc and |Delta log M*| <= 1
        max_chord = 2.0 * np.sin(50.0 / target.da_kpc)
        cand_lim = np.asarray(lim_tree.query_ball_point(lim_xyz[i_lim], max_chord), dtype=int)
        cand_lim = cand_lim[cand_lim != i_lim]
        lim_mass_ok = cand_lim[np.abs(lim_logm[cand_lim] - lim_logm[i_lim]) <= 1.0]

        excluded = frozenset() if exclude is None else frozenset(exclude.get(target.objid, ()))
        lim_has_100 = False
        slow_cands: list[tuple[float, str, float, float, str, str, float]] = []
        fast_cands: list[tuple[float, str, float, float, str, str, float]] = []
        proj_cands: list[tuple[float, str, float, float, str, str, float]] = []

        if len(lim_mass_ok) > 0:
            chord = np.linalg.norm(lim_xyz[lim_mass_ok] - lim_xyz[i_lim], axis=1)
            ang = 2.0 * np.arcsin(np.clip(chord / 2.0, 0.0, 1.0))
            rp = ang * target.da_kpc
            theta = np.rad2deg(ang) * 3600.0
            within_100 = rp < 100.0
            if np.any(within_100):
                lim_has_100 = True
                z_t = lim_zcmb[i_lim]
                for idx_c, r_val, th_val in zip(lim_mass_ok[within_100], rp[within_100], theta[within_100]):
                    if r_val >= 30.0 or int(lim_zsrc[idx_c]) not in LIM_SPEC_ZSRC:
                        continue
                    if str(lim_objid[idx_c]) in excluded:
                        continue
                    dv = abs(C_KMS * (lim_zcmb[idx_c] - z_t) / (1.0 + z_t))
                    rec = (
                        float(r_val),
                        str(lim_objid[idx_c]),
                        float(th_val),
                        float(lim_r0[idx_c]),
                        f"LIM:{int(lim_host[idx_c])}",
                        "lim",
                        float(dv),
                    )
                    if dv <= 300.0:
                        slow_cands.append(rec)
                    elif dv <= 1000.0:
                        fast_cands.append(rec)
                    else:
                        proj_cands.append(rec)

        # 2. Absent clean photometric neighbours within 100 kpc and |Delta r0| <= 2.5
        phot_has_100 = False
        noz30_objids = []
        if abs_tree is not None and np.isfinite(target.target_r0):
            cand_abs = np.asarray(abs_tree.query_ball_point(lim_xyz[i_lim], max_chord), dtype=int)
            if len(cand_abs) > 0:
                chord = np.linalg.norm(abs_xyz[cand_abs] - lim_xyz[i_lim], axis=1)
                ang = 2.0 * np.arcsin(np.clip(chord / 2.0, 0.0, 1.0))
                rp = ang * target.da_kpc
                theta = np.rad2deg(ang) * 3600.0
                dmag = np.abs(abs_r0[cand_abs] - target.target_r0)
                ok_abs = (theta >= 1.0) & (rp < 100.0) & (dmag <= COMPANION_DMAG)
                if np.any(ok_abs):
                    phot_has_100 = True
                    for idx_a, r_val, th_val in zip(cand_abs[ok_abs], rp[ok_abs], theta[ok_abs]):
                        if r_val >= 30.0:
                            continue
                        z_a = abs_z[idx_a]
                        if not np.isfinite(z_a):
                            noz30_objids.append(str(abs_objid[idx_a]))
                            continue
                        dv = abs(float(velocity_offset_kms(z_a, target.zobs)))
                        rec = (
                            float(r_val),
                            str(abs_objid[idx_a]),
                            float(th_val),
                            float(abs_r0[idx_a]),
                            f"BG:{abs_objid[idx_a]}",
                            str(abs_src[idx_a]),
                            float(dv),
                        )
                        if dv <= 300.0:
                            slow_cands.append(rec)
                        elif dv <= 1000.0:
                            fast_cands.append(rec)
                        else:
                            proj_cands.append(rec)

        slow_cands.sort(key=lambda x: (x[0], x[1]))
        fast_cands.sort(key=lambda x: (x[0], x[1]))
        proj_cands.sort(key=lambda x: (x[0], x[1]))

        p30 = len(slow_cands) > 0
        fast = (not p30) and (len(fast_cands) > 0)
        proj = (not p30) and (not fast) and (len(proj_cands) > 0)
        ref_clean = bool(cov100[k]) and (not lim_has_100) and (not phot_has_100)
        noz30_only = (not p30) and bool(noz30_objids)

        row = {
            "objid": target.objid,
            "target_r0": target.target_r0,
            "target_r50": target.target_r50,
            "cov100": bool(cov100[k]),
            "p30_comp": p30,
            "slow_objids": tuple(c[1] for c in slow_cands),
            "noz30_objids": tuple(sorted(noz30_objids)),
            "fast_comp": fast,
            "proj_comp": proj,
            "ref_clean": ref_clean,
            "noz30_only": noz30_only,
            "p30_from_new": p30 and all(c[5] != "lim" for c in slow_cands),
            "fast_from_new": fast and all(c[5] != "lim" for c in fast_cands),
            "proj_from_new": proj and all(c[5] != "lim" for c in proj_cands),
        }
        for label, cands in (("slow", slow_cands), ("fast", fast_cands), ("projected", proj_cands)):
            if cands:
                rp_v, nid, th_v, nr0, hkey, nsrc, dv_v = cands[0]
                row[f"{label}_objid"] = nid
                row[f"{label}_theta"] = th_v
                row[f"{label}_r0"] = nr0
                row[f"{label}_host_key"] = hkey
                row[f"{label}_src"] = nsrc
                row[f"{label}_dv"] = dv_v
            else:
                row[f"{label}_objid"] = None
                row[f"{label}_theta"] = np.nan
                row[f"{label}_r0"] = np.nan
                row[f"{label}_host_key"] = None
                row[f"{label}_src"] = None
                row[f"{label}_dv"] = np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def component_interval_keys(
    pairs: pd.DataFrame, seed: int = 20261205, n_draws: int = 3999
) -> tuple[int, float, float, float]:
    """Equal weight per matched pair; jointly resample components linked by host or neighbour keys."""
    if pairs.empty:
        return 0, np.nan, np.nan, np.nan
    differences = (pairs["physical_disturbance"] - pairs["projected_disturbance"]).to_numpy(dtype=float)
    keys = np.column_stack([
        "LIM:" + pairs["physical_Group"].astype(str).to_numpy(),
        pairs["physical_neighbour_host_key"].astype(str).to_numpy(),
        "LIM:" + pairs["projected_Group"].astype(str).to_numpy(),
        pairs["projected_neighbour_host_key"].astype(str).to_numpy(),
    ])
    codes = pd.factorize(keys.ravel())[0]
    incidence = coo_matrix(
        (np.ones(len(codes)), (np.repeat(np.arange(len(pairs)), 4), codes))
    ).tocsr()
    n_comp, labels = connected_components(incidence @ incidence.T, directed=False)
    if n_comp < 2:
        return int(n_comp), float(differences.mean()), np.nan, np.nan
    sizes = np.bincount(labels)
    sums = np.bincount(labels, weights=differences)
    draws = np.random.default_rng(seed).integers(n_comp, size=(n_draws, n_comp))
    boot = sums[draws].sum(axis=1) / sizes[draws].sum(axis=1)
    lo, hi = np.quantile(boot, [0.025, 0.975])
    return int(n_comp), float(differences.mean()), float(lo), float(hi)


def build_appearance_cohort(frame: pd.DataFrame, flag: str, label: str) -> pd.DataFrame:
    """Prepare one cohort (slow, fast, or projected) for R-2026-06 exact caliper matching."""
    d = frame.loc[frame[flag]].copy()
    d["delta_mag"] = d[f"{label}_r0"] - d["target_r0"]
    d["log_theta"] = np.log10(d[f"{label}_theta"].where(d[f"{label}_theta"].gt(0)))
    d["log_resolution"] = np.log10(
        d["target_r50"].where(d["target_r50"].gt(0)) / d["psf_r_arcsec"].where(d["psf_r_arcsec"].gt(0))
    )
    d["neighbour_host_key"] = d[f"{label}_host_key"]
    d["neighbour_objid"] = d[f"{label}_objid"]
    d["neighbour_src"] = d[f"{label}_src"]
    cols = [
        "Group",
        "objid",
        "neighbour_host_key",
        "neighbour_objid",
        "neighbour_src",
        "region",
        *CALIPERS.index,
        "disturbance",
    ]
    if f"{label}_dv" in d.columns:
        d["neighbour_dv"] = d[f"{label}_dv"]
        cols.append("neighbour_dv")
    return d[cols].replace([np.inf, -np.inf], np.nan).dropna().sort_values("objid").reset_index(drop=True)
