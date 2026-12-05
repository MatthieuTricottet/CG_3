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
