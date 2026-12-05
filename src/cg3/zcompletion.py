"""Redshift completion around the frozen parent cores (registry entry R-2026-11).

Helpers for the descriptive census of the SDSS galaxies that the Lim et al.
(2017) catalogue lacks around the 764 parent cores, and of the redshifts that
later surveys provide for them (SDSS DR17, DESI DR1, LAMOST DR5, NED). Only
positions, r magnitudes, SDSS half-light radii and redshifts enter: no other
galaxy property is read.
"""

from __future__ import annotations

from itertools import combinations

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.cosmology import FlatLambdaCDM

C_KMS = 299_792.458
COSMO = FlatLambdaCDM(H0=67.8, Om0=0.308)  # h and Omega_m of the plan d'action
MATCH_ARCSEC = 3.0                          # SDSS position to a Lim, DESI, LAMOST or NED entry
LS_MATCH_ARCSEC = 2.0                       # SDSS position to a clean Legacy Surveys DR9 source
CONE_CAP_ARCMIN = 60.0                      # cap on the 3 theta_G search radius
BRIGHT_MAG = 3.0                            # eligible: at most 3 mag fainter than the BGG
CONCORDANT_KMS = 1000.0                     # velocity concordance with a core
SOURCES = ("sdss", "desi", "lamost", "ned")  # order of preference for a new redshift
RIJ_EDGES = (0.0, 94.0, 219.0, 450.0, np.inf)
RIJ_LABELS = ("<94", "94-219", "219-450", ">450")
LIM_COLUMNS = ["Id", "objid", "lim_host", "ra", "dec", "l", "b", "zcmb", "zedd", "zcomp", "zsrc", "dnn",
               "logL", "log_mass", "color"]


def read_lim(path) -> pd.DataFrame:
    """Full Lim et al. (2017) SDSS(L) galaxy catalogue, identifiers kept as strings."""
    return pd.read_csv(path, sep=r"\s+", comment="#", names=LIM_COLUMNS, dtype={"objid": str})


def cone_radius_arcmin(theta_g_arcsec) -> np.ndarray:
    """Search radius around a core: three times its circle radius, capped."""
    return np.minimum(3.0 * np.asarray(theta_g_arcsec, dtype=float) / 60.0, CONE_CAP_ARCMIN)


def sky(ra, dec) -> SkyCoord:
    return SkyCoord(np.atleast_1d(np.asarray(ra, dtype=float)) * u.deg,
                    np.atleast_1d(np.asarray(dec, dtype=float)) * u.deg)


def nearest(ra, dec, cat_ra, cat_dec, radius_arcsec: float) -> tuple[np.ndarray, np.ndarray]:
    """Index of the nearest catalogue entry of each position and whether it lies within the radius."""
    n = len(np.atleast_1d(ra))
    if len(cat_ra) == 0 or n == 0:
        return np.zeros(n, dtype=int), np.zeros(n, dtype=bool)
    idx, sep, _ = sky(ra, dec).match_to_catalog_sky(sky(cat_ra, cat_dec))
    return np.asarray(idx), sep.arcsec < radius_arcsec


def _take(values: pd.Series, idx: np.ndarray, ok: np.ndarray) -> np.ndarray:
    """values[idx] where ok, NaN elsewhere; safe for an empty catalogue."""
    if len(values) == 0:
        return np.full(len(idx), np.nan)
    return np.where(ok, values.to_numpy(dtype=float)[idx], np.nan)


def kpc_per_arcsec(z) -> np.ndarray:
    return COSMO.kpc_proper_per_arcmin(np.asarray(z, dtype=float)).value / 60.0


def velocity_offset_kms(z, zref) -> np.ndarray:
    """Rest-frame velocity offset of redshift z from a reference redshift."""
    z, zref = np.asarray(z, dtype=float), np.asarray(zref, dtype=float)
    return C_KMS * (z - zref) / (1.0 + zref)


def rij_bin(rij) -> pd.Categorical:
    return pd.cut(np.asarray(rij, dtype=float), list(RIJ_EDGES), labels=list(RIJ_LABELS))


def clean_ls(ls: pd.DataFrame) -> pd.DataFrame:
    """Legacy Surveys DR9 sources whose r photometry is not dominated by masking or blending."""
    good = ((ls.fracmasked_r < 0.4) & (ls.fracin_r > 0.3) & (ls.fracflux_r.fillna(0) < 5)
            & (ls.nobs_r >= 1))
    return ls[good].drop_duplicates("ls_id")


def clean_parent(sdss: pd.DataFrame, ls: pd.DataFrame) -> pd.DataFrame:
    """One row per cone and SDSS galaxy with a clean Legacy Surveys counterpart within 2 arcsec.

    Raw SDSS photometry near bright galaxies contains shreds; requiring an
    independent clean detection removes them.
    """
    phot = sdss.sort_values("zsdss").drop_duplicates(["gid", "objid"]).reset_index(drop=True)
    good = clean_ls(ls)
    _, ok = nearest(phot.ra, phot.dec, good.ra, good.dec, LS_MATCH_ARCSEC)
    return phot[ok & (phot.r0 > 8)].reset_index(drop=True)


def attach_redshifts(phot: pd.DataFrame, lim: pd.DataFrame, desi: pd.DataFrame, lamost: pd.DataFrame,
                     ned: pd.DataFrame | None = None) -> pd.DataFrame:
    """Flag galaxies present in Lim and give the absent ones the first redshift found in SOURCES order."""
    out = phot.copy()
    i, ok = nearest(out.ra, out.dec, lim.ra, lim.dec, MATCH_ARCSEC)
    out["in_lim"] = ok
    out["lim_z"] = _take(lim.zcmb, i, ok)
    out["lim_zsrc"] = _take(lim.zsrc, i, ok)

    good = desi[(desi.zwarn == 0) & (desi.deltachi2 > 40)].drop_duplicates("targetid")
    j, ok = nearest(out.ra, out.dec, good.ra, good.dec, MATCH_ARCSEC)
    out["z_desi"] = _take(good.z, j, ok)
    every = desi.drop_duplicates("targetid")
    _, out["desi_any"] = nearest(out.ra, out.dec, every.ra, every.dec, MATCH_ARCSEC)

    lam = lamost[(lamost.Class.astype(str).str.strip() == "GALAXY") & (lamost.z > 0.003)]
    lam = lam.drop_duplicates(["RAJ2000", "DEJ2000"])
    k, ok = nearest(out.ra, out.dec, lam.RAJ2000, lam.DEJ2000, MATCH_ARCSEC)
    out["z_lamost"] = _take(lam.z, k, ok)

    good_sdss = (out.cls_sdss.astype(str).str.strip() == "GALAXY") & (out.zwarn_sdss == 0)
    out["z_sdss"] = np.where(good_sdss, out.zsdss, np.nan)
    out["z_ned"] = np.nan
    if ned is not None and len(ned):
        out["z_ned"] = out.objid.map(ned.drop_duplicates("objid").set_index("objid").z_ned).astype(float)

    out["missing"] = ~out.in_lim
    out["z_new"] = np.nan
    out["z_new_src"] = ""
    for src in SOURCES:
        take = out.missing & out.z_new.isna() & out[f"z_{src}"].notna()
        out.loc[take, "z_new"] = out.loc[take, f"z_{src}"]
        out.loc[take, "z_new_src"] = src
    return out


def locate_bgg(bgg_objid: str, cone: pd.DataFrame, lim: pd.DataFrame) -> pd.Series | None:
    """Row of the BGG in its cone: by objid, else the cone galaxy within 3 arcsec of its Lim position."""
    hit = cone[cone.objid == bgg_objid]
    if len(hit):
        return hit.iloc[0]
    entry = lim[lim.objid == bgg_objid]
    if entry.empty or cone.empty:
        return None
    sep = sky(cone.ra, cone.dec).separation(sky(entry.ra.iloc[0], entry.dec.iloc[0])[0]).arcsec
    return cone.iloc[int(np.argmin(sep))] if sep.min() < MATCH_ARCSEC else None


def tangent_plane(ra, dec, ra0: float, dec0: float) -> np.ndarray:
    """Flat-sky offsets in arcsec around (ra0, dec0)."""
    x = (np.asarray(ra, dtype=float) - ra0) * np.cos(np.radians(dec0)) * 3600.0
    y = (np.asarray(dec, dtype=float) - dec0) * 3600.0
    return np.c_[x, y]


def minimal_enclosing_circle(points) -> tuple[np.ndarray, float]:
    """Smallest circle containing a handful of 2D points (brute force over pairs and triples)."""
    p = np.asarray(points, dtype=float)
    candidates = []
    for i, j in combinations(range(len(p)), 2):
        centre = (p[i] + p[j]) / 2.0
        candidates.append((centre, float(np.linalg.norm(p[i] - centre))))
    for i, j, k in combinations(range(len(p)), 3):
        a, b, c = p[i], p[j], p[k]
        d = 2.0 * (a[0] * (b[1] - c[1]) + b[0] * (c[1] - a[1]) + c[0] * (a[1] - b[1]))
        if abs(d) < 1e-9:
            continue
        ux = ((a @ a) * (b[1] - c[1]) + (b @ b) * (c[1] - a[1]) + (c @ c) * (a[1] - b[1])) / d
        uy = ((a @ a) * (c[0] - b[0]) + (b @ b) * (a[0] - c[0]) + (c @ c) * (b[0] - a[0])) / d
        centre = np.array([ux, uy])
        candidates.append((centre, float(np.linalg.norm(a - centre))))
    best = None
    for centre, radius in candidates:
        if np.all(np.linalg.norm(p - centre, axis=1) <= radius + 1e-6) and (best is None or radius < best[1]):
            best = (centre, radius)
    if best is None:
        raise ValueError("Need at least two distinct points")
    return best


def median_pair_separation_kpc(ra, dec, z: float) -> float:
    """Median of the projected pair separations, at the angular scale of redshift z (WP0 convention)."""
    coords = sky(ra, dec)
    scale = float(kpc_per_arcsec(z))
    return float(np.median([coords[i].separation(coords[j]).arcsec * scale
                            for i, j in combinations(range(len(coords)), 2)]))


def core_geometry(cores: pd.DataFrame, sats: pd.DataFrame, phot: pd.DataFrame,
                  lim: pd.DataFrame) -> pd.DataFrame:
    """Frozen cores with their BGG position, magnitude, outer-satellite distance and reference redshift.

    ``ok`` is False when the BGG cannot be found in its cone. ``zref`` is the mean
    heliocentric redshift of the three satellites and of the BGG SDSS spectrum.
    """
    rows = []
    for core in cores.itertuples():
        cone = phot[phot.gid == core.Group]
        members = sats[sats.Group == core.Group]
        bgg = locate_bgg(core.bgg_objid, cone, lim)
        if bgg is None:
            rows.append(dict(Group=core.Group, ok=False))
            continue
        d3 = sky(members.RA, members.Dec).separation(sky(bgg.ra, bgg.dec)[0]).arcsec.max()
        zb = bgg.zsdss if np.isfinite(bgg.zsdss) else np.nan
        zref = np.nanmean(np.r_[members.zobs.to_numpy(dtype=float), zb])
        rows.append(dict(Group=core.Group, ok=True, bgg_dr17=bgg.objid, bra=bgg.ra, bdec=bgg.dec,
                         br0=bgg.r0, d3=d3, zref=zref))
    geo = pd.DataFrame(rows)
    out = cores.merge(geo, on="Group", how="left", validate="1:1")
    out["ok"] = out.ok.fillna(False).astype(bool)
    return out


def annotate_cones(phot: pd.DataFrame, cores: pd.DataFrame) -> pd.DataFrame:
    """Place every cone galaxy of a core whose BGG was found relative to that core.

    region: ``core`` if closer to the BGG than the outermost current satellite,
    else ``circle`` (within theta_G of the frozen centre), ``ring`` (within
    3 theta_G) or ``out``. ``bright``: at most 3 mag fainter than the BGG.
    ``concordant``: new redshift within 1000 km/s of the core. ``nn_phot``: distance
    to the nearest other galaxy of the same cone, in arcsec.
    """
    keep = ["Group", "RA_c", "Dec_c", "theta_G_arcsec", "rij", "zq", "sample", "in_window",
            "bra", "bdec", "br0", "d3", "zref"]
    ph = phot.merge(cores.loc[cores.ok, keep], left_on="gid", right_on="Group", how="inner")
    pos = sky(ph.ra, ph.dec)
    ph["d_bgg"] = pos.separation(sky(ph.bra, ph.bdec)).arcsec
    ph["d_c"] = pos.separation(sky(ph.RA_c, ph.Dec_c)).arcsec
    ph["dm"] = ph.r0 - ph.br0
    ph["bright"] = ph.dm <= BRIGHT_MAG
    ph["region"] = np.select([ph.d_bgg < ph.d3, ph.d_c <= ph.theta_G_arcsec, ph.d_c <= 3 * ph.theta_G_arcsec],
                             ["core", "circle", "ring"], "out")
    ph["dv"] = velocity_offset_kms(ph.z_new, ph.zref)
    ph["concordant"] = ph.dv.abs() <= CONCORDANT_KMS
    ph["nn_phot"] = np.inf
    for _, cone in ph.groupby("gid"):
        if len(cone) < 2:
            continue
        coords = sky(cone.ra, cone.dec)
        _, sep, _ = coords.match_to_catalog_sky(coords, nthneighbor=2)
        ph.loc[cone.index, "nn_phot"] = sep.arcsec
    return ph


def ned_targets(cones: pd.DataFrame) -> pd.DataFrame:
    """Distinct cone galaxies absent from Lim that SDSS DR17, DESI DR1 and LAMOST DR5 leave without redshift."""
    todo = cones[cones.missing & cones.z_new.isna() & (cones.region != "out")]
    return todo.drop_duplicates("objid")[["objid", "ra", "dec"]].reset_index(drop=True)
