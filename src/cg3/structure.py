"""Structural shape and isolation primitives for SDSS parent satellites (R-2026-09).

Pure functions for deriving Legacy Surveys DR9 Tractor ellipticities,
effective Sérsic indices, proper half-light radii in Planck 2015 cosmology,
and host-bootstrapped linear models.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from cg3.hi import luminosity_distance_mpc


def angular_diameter_distance_kpc(z: np.ndarray | float) -> np.ndarray:
    """Flat Planck 2015 angular-diameter distance in proper kpc."""
    z_arr = np.asarray(z, dtype=float)
    dl_mpc = luminosity_distance_mpc(z_arr)
    return 1000.0 * dl_mpc / ((1.0 + z_arr) ** 2)


def effective_radius_kpc(shape_r_arcsec: np.ndarray | float, z: np.ndarray | float) -> np.ndarray:
    """Convert angular half-light radius (arcsec) to proper kpc."""
    da_kpc = angular_diameter_distance_kpc(z)
    return np.asarray(shape_r_arcsec, dtype=float) * (np.pi / (180.0 * 3600.0)) * da_kpc


def tractor_axis_ratio(e: np.ndarray | float) -> np.ndarray:
    """Axis ratio b/a from the Tractor ellipticity modulus e = (a - b) / (a + b)."""
    e_arr = np.asarray(e, dtype=float)
    return (1.0 - e_arr) / (1.0 + e_arr)


def sdss_axis_ratio(
    dev_ab: np.ndarray | float,
    exp_ab: np.ndarray | float,
    frac_dev: np.ndarray | float,
) -> np.ndarray:
    """SDSS axis ratio: de Vaucouleurs and exponential b/a weighted by fracDeV.

    Returns NaN where an input is missing, an axis ratio lies outside (0, 1],
    or fracDeV lies outside [0, 1].
    """
    dev = np.asarray(dev_ab, dtype=float)
    exp = np.asarray(exp_ab, dtype=float)
    frac = np.asarray(frac_dev, dtype=float)
    valid = (
        np.isfinite(dev) & np.isfinite(exp) & np.isfinite(frac)
        & (dev > 0) & (dev <= 1) & (exp > 0) & (exp <= 1)
        & (frac >= 0) & (frac <= 1)
    )
    q = frac * dev + (1.0 - frac) * exp
    return np.where(valid, q, np.nan)


def extract_tractor_shapes(tractor: pd.DataFrame) -> pd.DataFrame:
    """Compute free-shape flag, deblended ellipticity, and effective Sérsic index.

    A free shape requires type in {DEV, EXP, SER}, shape_r > 0, and finite
    ellipticity components with e = sqrt(e1^2 + e2^2) < 1. The effective
    Sérsic index assigns 4.0 to DEV, 1.0 to EXP, and the fitted sersic value
    to SER (when finite and positive).
    """
    out = pd.DataFrame({"objid": tractor["objid"].astype(str)})
    mtype = tractor["type"].astype(str).str.strip().str.upper()
    shape_r = pd.to_numeric(tractor["shape_r"], errors="coerce")
    e1 = pd.to_numeric(tractor["shape_e1"], errors="coerce")
    e2 = pd.to_numeric(tractor["shape_e2"], errors="coerce")
    sersic_raw = pd.to_numeric(tractor["sersic"], errors="coerce")
    fracflux_r = pd.to_numeric(tractor["fracflux_r"], errors="coerce")

    e_val = np.hypot(e1, e2)
    is_free_type = mtype.isin(["DEV", "EXP", "SER"])
    free_shape = (
        is_free_type
        & shape_r.gt(0)
        & np.isfinite(shape_r)
        & np.isfinite(e_val)
        & e_val.lt(1.0)
    )

    sersic_eff = np.where(
        mtype.eq("DEV"), 4.0,
        np.where(mtype.eq("EXP"), 1.0, np.where(mtype.eq("SER") & sersic_raw.gt(0), sersic_raw, np.nan)),
    )
    sersic_eff = np.where(free_shape, sersic_eff, np.nan)

    out["tractor_type"] = mtype
    out["shape_r"] = shape_r
    out["e_tractor"] = np.where(free_shape, e_val, np.nan)
    out["sersic_eff"] = sersic_eff
    out["fracflux_r"] = fracflux_r
    out["free_shape"] = free_shape.to_numpy(dtype=bool)
    return out


def host_bootstrap_ols(
    frame: pd.DataFrame,
    y_col: str,
    predictors: list[str],
    hosts: pd.Index,
    weights: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Fit OLS and resample physical hosts with common multinomial weights.

    Returns (point_beta, boot_betas[n_boot, n_params], n_singular).
    Parameter index 0 is the intercept; index j+1 corresponds to predictors[j].
    """
    x_mat = np.column_stack([np.ones(len(frame)), frame[predictors].to_numpy(dtype=float)])
    y = frame[y_col].to_numpy(dtype=float)
    host_idx = hosts.get_indexer(frame["Group"])
    if np.any(host_idx < 0):
        raise ValueError("Frame contains a host absent from bootstrap host index")

    n_params = x_mat.shape[1]
    if np.linalg.matrix_rank(x_mat) < n_params:
        return np.full(n_params, np.nan), np.full((len(weights), n_params), np.nan), len(weights)

    beta0, *_ = np.linalg.lstsq(x_mat, y, rcond=None)
    boots = np.full((len(weights), n_params), np.nan)
    singular = 0
    for b, w_host in enumerate(weights):
        w_row = w_host[host_idx]
        active = w_row > 0
        xw = x_mat[active] * np.sqrt(w_row[active])[:, None]
        yw = y[active] * np.sqrt(w_row[active])
        if np.linalg.matrix_rank(xw) < n_params:
            singular += 1
            continue
        beta_b, *_ = np.linalg.lstsq(xw, yw, rcond=None)
        if np.all(np.isfinite(beta_b)):
            boots[b] = beta_b
        else:
            singular += 1
    return beta0, boots, singular


def slope_contrast(
    frame: pd.DataFrame,
    y_col: str,
    x_col: str,
    x0: float,
    controls: list[str],
    hosts: pd.Index,
    weights: np.ndarray,
) -> dict[str, tuple[float, float, float] | float | int]:
    """Two-arm slope contrast: y = b0 + b1 CG + b2 (x - x0) + b3 CG (x - x0) + controls.

    *frame* needs an ``is_cg`` column (1 for the CG4 arm, 0 for the control
    arm) and a ``Group`` column for the host bootstrap. Returns
    (estimate, low, high) 95 % percentile intervals for the slope difference
    b3 (``diff``), the control slope b2, the CG slope b2 + b3 and the level
    difference b1 at x0, the bootstrap SD of b3, the number of singular draws
    and the two arm sizes.
    """
    f = frame.copy()
    f["xc"] = f[x_col] - x0
    f["cg_x"] = f["is_cg"] * f["xc"]
    beta, boots, singular = host_bootstrap_ols(f, y_col, ["is_cg", "xc", "cg_x", *controls], hosts, weights)

    def interval(est: float, draws: np.ndarray) -> tuple[float, float, float]:
        lo, hi = np.nanquantile(draws, [0.025, 0.975])
        return float(est), float(lo), float(hi)

    return {
        "diff": interval(beta[3], boots[:, 3]),
        "slope_ctrl": interval(beta[2], boots[:, 2]),
        "slope_cg": interval(beta[2] + beta[3], boots[:, 2] + boots[:, 3]),
        "level": interval(beta[1], boots[:, 1]),
        "diff_sd": float(np.nanstd(boots[:, 3], ddof=1)),
        "singular": int(singular),
        "n_cg": int(f["is_cg"].sum()),
        "n_ctrl": int((1 - f["is_cg"]).sum()),
    }


def unit_mean_radec(ra_deg: np.ndarray, dec_deg: np.ndarray) -> tuple[float, float]:
    """Unweighted isobarycentre (RA, Dec in degrees) of points on the sphere."""
    ra = np.deg2rad(np.asarray(ra_deg, dtype=float))
    dec = np.deg2rad(np.asarray(dec_deg, dtype=float))
    v = np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]).sum(axis=0)
    v /= np.linalg.norm(v)
    return float(np.rad2deg(np.arctan2(v[1], v[0])) % 360.0), float(np.rad2deg(np.arcsin(v[2])))
