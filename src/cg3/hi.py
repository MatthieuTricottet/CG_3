"""Registered HI analysis primitives for SDSS parent cores (R-2026-08).

Pure functions for loading ALFALFA alpha.100 and FASHI DR1 separately,
measuring local footprint density and rms sensitivity, galaxy-anchored matching
in heliocentric velocity, geometry-preserving offset confusion tests,
left-censored Tobit regression, and reverse Kaplan-Meier estimation.
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.special import log_ndtr

C_KMS = 299792.458
H0_PLANCK15 = 67.8
OM_PLANCK15 = 0.308

# 16-point Gauss-Legendre nodes/weights on [0, 1] for exact Planck-15 distances.
_GL_X, _GL_W = np.polynomial.legendre.leggauss(16)
_GL_U = 0.5 * (_GL_X + 1.0)
_GL_WU = 0.5 * _GL_W


def luminosity_distance_mpc(z: np.ndarray | float) -> np.ndarray:
    """Flat Planck 2015 luminosity distance in Mpc."""
    z_arr = np.asarray(z, dtype=float)
    z_grid = z_arr[..., None] * _GL_U
    ez = np.sqrt(OM_PLANCK15 * (1.0 + z_grid) ** 3 + (1.0 - OM_PLANCK15))
    dc = (C_KMS / H0_PLANCK15) * z_arr * np.sum(_GL_WU / ez, axis=-1)
    return (1.0 + z_arr) * dc


def hi_mass_from_flux(s_int_jy_kms: np.ndarray | float, z: np.ndarray | float) -> np.ndarray:
    """Atomic hydrogen mass in solar masses from integrated flux (Jy km/s) and redshift."""
    dl = luminosity_distance_mpc(z)
    return 2.356e5 * (dl ** 2) * np.asarray(s_int_jy_kms, dtype=float) / (1.0 + np.asarray(z, dtype=float))


def flux_limit_jy_kms(rms_mjy: np.ndarray | float, survey: str, w50_kms: float = 200.0) -> np.ndarray:
    """Survey-specific integrated flux detection threshold in Jy km/s for profile width w50_kms."""
    rms = np.asarray(rms_mjy, dtype=float)
    if survey == "alfalfa":
        # Haynes et al. (2018) Eq. 1: S/N = 5, 10 km/s channels, w_smo = W50 / 20 for W50 < 400 km/s.
        return 5.0e-3 * rms * np.sqrt(20.0 * w50_kms)
    if survey in ("fashi", "fashi_dr2"):
        # Zhang et al. (2024, 2026): SoFiA 4.5-sigma threshold; SNR = S_bf / (rms * sqrt(12.8 * W50))
        # at 6.4 km/s smoothed resolution (w_smo = W50 / (2 * 6.4)).
        return 4.5e-3 * rms * np.sqrt(12.8 * w50_kms)
    raise ValueError(f"Unknown HI survey {survey!r}; expected 'alfalfa', 'fashi', or 'fashi_dr2'.")


def expected_log_mhi_member(log_mstar: np.ndarray | float, sf_prob: np.ndarray | float) -> np.ndarray:
    """Expected log10(M_HI / M_sun) per galaxy from xGASS scaling (Catinella et al. 2018).

    sf_prob is 1 for star-forming (log sSFR >= -11), 0 for quenched, or an
    imputed star-forming fraction in [0, 1] when sSFR is missing.
    """
    lm = np.asarray(log_mstar, dtype=float)
    p_sf = np.clip(np.asarray(sf_prob, dtype=float), 0.0, 1.0)
    log_fgas_sf = -0.45 * (lm - 10.0) - 0.48
    log_fgas_q = -0.45 * (lm - 10.0) - 1.48
    m_exp = p_sf * (10.0 ** (lm + log_fgas_sf)) + (1.0 - p_sf) * (10.0 ** (lm + log_fgas_q))
    return np.log10(m_exp)


def ra_dec_to_xyz(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    """Convert spherical coordinates in degrees to unit 3D Cartesian vectors."""
    ra = np.deg2rad(np.asarray(ra_deg, dtype=float))
    dec = np.deg2rad(np.asarray(dec_deg, dtype=float))
    cos_d = np.cos(dec)
    return np.column_stack([cos_d * np.cos(ra), cos_d * np.sin(ra), np.sin(dec)])


def chord_from_deg(deg: float) -> float:
    """Euclidean chord length on the unit sphere for angular separation *deg*."""
    return float(2.0 * np.sin(np.deg2rad(deg) / 2.0))


def load_alfalfa(path: Path) -> pd.DataFrame:
    """Load the full ALFALFA alpha.100 CSV into standardized columns."""
    raw = pd.read_csv(path, skipinitialspace=True)
    raw.columns = [c.strip() for c in raw.columns]
    df = pd.DataFrame({
        "radio_id": raw["AGCNr"].astype(str).str.strip(),
        "ra": pd.to_numeric(raw["RAdeg_HI"], errors="coerce"),
        "dec": pd.to_numeric(raw["DECdeg_HI"], errors="coerce"),
        "v_hel": pd.to_numeric(raw["Vhelio"], errors="coerce"),
        "w50": pd.to_numeric(raw["W50"], errors="coerce"),
        "s_int": pd.to_numeric(raw["HIflux"], errors="coerce"),
        "rms": pd.to_numeric(raw["RMS"], errors="coerce"),
        "snr": pd.to_numeric(raw["SNR"], errors="coerce"),
    })
    valid = (
        df["ra"].notna() & df["dec"].notna() & df["v_hel"].notna()
        & df["s_int"].gt(0) & df["rms"].gt(0)
    )
    return df.loc[valid].reset_index(drop=True)


def load_fashi_dr1(path: Path) -> pd.DataFrame:
    """Load the full FASHI DR1 Table 2 CSV (skipping the units row) into standardized columns."""
    raw = pd.read_csv(path, skiprows=[1], skipinitialspace=True)
    raw.columns = [c.strip() for c in raw.columns]
    s_bf_mjy = pd.to_numeric(raw["S_bf"], errors="coerce")
    df = pd.DataFrame({
        "radio_id": raw["ID_FASHI"].astype(str).str.strip(),
        "ra": pd.to_numeric(raw["ra"], errors="coerce"),
        "dec": pd.to_numeric(raw["dec"], errors="coerce"),
        "v_hel": pd.to_numeric(raw["cz"], errors="coerce"),
        "w50": pd.to_numeric(raw["W_50"], errors="coerce"),
        "s_int": s_bf_mjy / 1000.0,  # mJy km/s -> Jy km/s
        "rms": pd.to_numeric(raw["rms"], errors="coerce"),
        "snr": pd.to_numeric(raw["SNR"], errors="coerce"),
    })
    valid = (
        df["ra"].notna() & df["dec"].notna() & df["v_hel"].notna()
        & df["s_int"].gt(0) & df["rms"].gt(0)
    )
    return df.loc[valid].reset_index(drop=True)


def load_fashi_dr2(path: Path) -> pd.DataFrame:
    """Load the full FASHI DR2 Table 2 CSV (Zhang et al. 2026, 156,411 sources) into standardized columns."""
    raw = pd.read_csv(
        path,
        usecols=["fashi_id", "ra", "dec", "v_opt", "W_50", "S_bf", "rms", "snr"],
    )
    s_bf_mjy = pd.to_numeric(raw["S_bf"], errors="coerce")
    df = pd.DataFrame({
        "radio_id": raw["fashi_id"].astype(str).str.strip(),
        "ra": pd.to_numeric(raw["ra"], errors="coerce"),
        "dec": pd.to_numeric(raw["dec"], errors="coerce"),
        "v_hel": pd.to_numeric(raw["v_opt"], errors="coerce"),
        "w50": pd.to_numeric(raw["W_50"], errors="coerce"),
        "s_int": s_bf_mjy / 1000.0,  # mJy km/s -> Jy km/s
        "rms": pd.to_numeric(raw["rms"], errors="coerce"),
        "snr": pd.to_numeric(raw["snr"], errors="coerce"),
    })
    valid = (
        df["ra"].notna() & df["dec"].notna() & df["v_hel"].notna()
        & df["s_int"].gt(0) & df["rms"].gt(0)
    )
    return df.loc[valid].reset_index(drop=True)


def sky_bounds_mask(ra_deg: np.ndarray, dec_deg: np.ndarray, survey: str) -> np.ndarray:
    """Nominal geometric sky footprint for ALFALFA alpha.100 or FASHI DR1/DR2."""
    ra = np.asarray(ra_deg, dtype=float) % 360.0
    dec = np.asarray(dec_deg, dtype=float)
    if survey == "alfalfa":
        spring = (ra >= 112.5) & (ra <= 247.5)
        fall = (ra <= 45.0) | (ra >= 330.0)
        return (dec >= 0.0) & (dec <= 36.0) & (spring | fall)
    if survey in ("fashi", "fashi_dr2"):
        return (dec >= -14.0) & (dec <= 66.0)
    raise ValueError(f"Unknown HI survey {survey!r}.")


def footprint_and_local_rms(
    cores: pd.DataFrame,
    catalog: pd.DataFrame,
    survey: str,
    *,
    inner_deg: float = 0.2,
    outer_deg: float = 2.0,
    min_annulus: int = 5,
    k_rms: int = 10,
) -> pd.DataFrame:
    """Compute operational footprint membership and local rms from nearest annulus sources."""
    cat_xyz = ra_dec_to_xyz(catalog["ra"].to_numpy(), catalog["dec"].to_numpy())
    tree = cKDTree(cat_xyz)
    core_xyz = ra_dec_to_xyz(cores["RA_c"].to_numpy(), cores["Dec_c"].to_numpy())
    r_in = chord_from_deg(inner_deg)
    r_out = chord_from_deg(outer_deg)
    rms_arr = catalog["rms"].to_numpy()
    survey_med_rms = float(np.median(rms_arr))

    in_geom = sky_bounds_mask(cores["RA_c"].to_numpy(), cores["Dec_c"].to_numpy(), survey)
    n_ann = np.zeros(len(cores), dtype=int)
    local_rms = np.full(len(cores), np.nan, dtype=float)

    neighbors_list = tree.query_ball_point(core_xyz, r=r_out)
    for i, idxs in enumerate(neighbors_list):
        if not idxs:
            continue
        pts = cat_xyz[idxs]
        d = np.linalg.norm(pts - core_xyz[i], axis=1)
        keep = d >= r_in
        if not np.any(keep):
            continue
        ann_idxs = np.asarray(idxs)[keep]
        ann_d = d[keep]
        n_ann[i] = len(ann_idxs)
        order = np.argsort(ann_d)[:k_rms]
        local_rms[i] = float(np.median(rms_arr[ann_idxs[order]]))

    in_fp = in_geom & (n_ann >= min_annulus)
    local_rms = np.where(in_fp & np.isnan(local_rms), survey_med_rms, local_rms)
    return pd.DataFrame({
        "Group": cores["Group"].to_numpy(),
        "in_footprint": in_fp,
        "n_annulus": n_ann,
        "local_rms_mjy": local_rms,
    })


def union_area_4discs_arcmin2(ras_deg: np.ndarray, decs_deg: np.ndarray, radius_arcsec: float = 90.0) -> float:
    """Deterministic area (arcmin^2) of the union of member search discs on the tangent plane."""
    ra0 = float(np.mean(ras_deg))
    dec0 = float(np.mean(decs_deg))
    cos_d = np.cos(np.deg2rad(dec0))
    xs = ((np.asarray(ras_deg) - ra0 + 180.0) % 360.0 - 180.0) * cos_d * 60.0
    ys = (np.asarray(decs_deg) - dec0) * 60.0
    r = radius_arcsec / 60.0
    xmin, xmax = float(xs.min() - r), float(xs.max() + r)
    ymin, ymax = float(ys.min() - r), float(ys.max() + r)
    nx = max(60, int(np.ceil((xmax - xmin) / 0.08)))
    ny = max(60, int(np.ceil((ymax - ymin) / 0.08)))
    gx = np.linspace(xmin, xmax, nx)
    gy = np.linspace(ymin, ymax, ny)
    dx = (xmax - xmin) / (nx - 1)
    dy = (ymax - ymin) / (ny - 1)
    xx, yy = np.meshgrid(gx, gy)
    covered = np.zeros_like(xx, dtype=bool)
    r2 = r * r
    for x, y in zip(xs, ys):
        covered |= ((xx - x) ** 2 + (yy - y) ** 2) <= r2
    return float(covered.sum() * dx * dy)


def match_cores_anchored(
    members: pd.DataFrame,
    catalog: pd.DataFrame,
    *,
    radius_arcsec: float = 90.0,
    dv_kms: float = 300.0,
) -> pd.DataFrame:
    """Galaxy-anchored HI match on heliocentric cz_obs, deduplicated by radio_id per core.

    members must contain columns: Group, objid, RA, Dec, zobs, zq.
    """
    cat_xyz = ra_dec_to_xyz(catalog["ra"].to_numpy(), catalog["dec"].to_numpy())
    tree = cKDTree(cat_xyz)
    mem_xyz = ra_dec_to_xyz(members["RA"].to_numpy(), members["Dec"].to_numpy())
    chord = chord_from_deg(radius_arcsec / 3600.0)

    cat_ids = catalog["radio_id"].to_numpy()
    cat_v = catalog["v_hel"].to_numpy()
    cat_s = catalog["s_int"].to_numpy()

    mem_groups = members["Group"].to_numpy()
    mem_v = C_KMS * members["zobs"].to_numpy()
    mem_zq = members["zq"].to_numpy()

    matches_by_group: dict[int, dict[str, tuple[float, int]]] = {}
    group_zq: dict[int, float] = {}
    for g, zq in zip(mem_groups, mem_zq):
        group_zq[int(g)] = float(zq)
        matches_by_group.setdefault(int(g), {})

    cand_lists = tree.query_ball_point(mem_xyz, r=chord)
    for idx_m, idxs_c in enumerate(cand_lists):
        if not idxs_c:
            continue
        vm = mem_v[idx_m]
        if not np.isfinite(vm):
            continue
        g = int(mem_groups[idx_m])
        gdict = matches_by_group[g]
        for ic in idxs_c:
            if abs(cat_v[ic] - vm) <= dv_kms:
                rid = str(cat_ids[ic])
                if rid in gdict:
                    flux, cnt = gdict[rid]
                    gdict[rid] = (flux, cnt + 1)
                else:
                    gdict[rid] = (float(cat_s[ic]), 1)

    rows = []
    for g in sorted(matches_by_group):
        gdict = matches_by_group[g]
        n_src = len(gdict)
        n_ambig = sum(1 for _, cnt in gdict.values() if cnt >= 2)
        s_tot = sum(flux for flux, _ in gdict.values())
        zq = group_zq[g]
        log_mhi = float(np.log10(hi_mass_from_flux(s_tot, zq))) if s_tot > 0 else np.nan
        rows.append({
            "Group": g,
            "detected": n_src > 0,
            "n_hi_sources": n_src,
            "n_ambiguous_sources": n_ambig,
            "has_ambiguous": n_ambig > 0,
            "s_int_tot_jy_kms": s_tot,
            "log_mhi_obs": log_mhi,
        })
    return pd.DataFrame(rows)


def offset_confusion_rate(
    members: pd.DataFrame,
    footprint_groups: np.ndarray,
    catalog: pd.DataFrame,
    *,
    offset_deg: float = 0.5,
    n_angles: int = 8,
    radius_arcsec: float = 90.0,
    dv_kms: float = 300.0,
) -> pd.DataFrame:
    """Measure chance beam-confusion rate using rigid offset positions preserving quartet geometry."""
    sub = members[members["Group"].isin(footprint_groups)].copy()
    angles = np.linspace(0.0, 2.0 * np.pi, n_angles, endpoint=False)
    cos_dec = np.cos(np.deg2rad(sub["Dec"].to_numpy())).clip(min=0.2)
    per_group_hits = pd.Series(0.0, index=np.sort(np.unique(footprint_groups)), dtype=float)
    per_group_flux = pd.Series(0.0, index=per_group_hits.index, dtype=float)

    for phi in angles:
        shifted = sub.copy()
        shifted["Dec"] = np.clip(sub["Dec"].to_numpy() + offset_deg * np.sin(phi), -89.9, 89.9)
        shifted["RA"] = (sub["RA"].to_numpy() + offset_deg * np.cos(phi) / cos_dec) % 360.0
        res = match_cores_anchored(shifted, catalog, radius_arcsec=radius_arcsec, dv_kms=dv_kms).set_index("Group")
        per_group_hits = per_group_hits.add(res["detected"].astype(float), fill_value=0.0)
        per_group_flux = per_group_flux.add(res["s_int_tot_jy_kms"], fill_value=0.0)

    return pd.DataFrame({
        "Group": per_group_hits.index.to_numpy(),
        "conf_rate": (per_group_hits / n_angles).to_numpy(),
        "conf_mean_flux": (per_group_flux / n_angles).to_numpy(),
    })


def fit_tobit_left(
    y: np.ndarray,
    detected: np.ndarray,
    x_mat: np.ndarray,
    *,
    sample_weight: np.ndarray | None = None,
    init: np.ndarray | None = None,
) -> tuple[np.ndarray, float, bool]:
    """Maximum-likelihood left-censored normal (Tobit) regression with analytical gradient.

    y[i] is the observed value when detected[i] is True, and the upper limit
    (left-censoring threshold) when detected[i] is False.
    """
    y = np.asarray(y, dtype=float)
    det = np.asarray(detected, dtype=bool)
    x = np.asarray(x_mat, dtype=float)
    w = np.ones(len(y), dtype=float) if sample_weight is None else np.asarray(sample_weight, dtype=float)
    active = w > 0
    y, det, x, w = y[active], det[active], x[active], w[active]

    if det.sum() < x.shape[1] + 1:
        return np.full(x.shape[1], np.nan), np.nan, False

    if init is None:
        # Warm start from weighted OLS on detected + limit values.
        sw = np.sqrt(w)
        beta0, *_ = np.linalg.lstsq(x * sw[:, None], y * sw, rcond=None)
        resid0 = y - x @ beta0
        sig0 = max(float(np.sqrt(np.average(resid0 ** 2, weights=w))), 0.15)
        theta0 = np.append(beta0, np.log(sig0))
    else:
        theta0 = np.asarray(init, dtype=float)

    x_d, y_d, w_d = x[det], y[det], w[det]
    x_c, y_c, w_c = x[~det], y[~det], w[~det]
    log_2pi_half = 0.5 * np.log(2.0 * np.pi)

    def nll_and_grad(theta: np.ndarray) -> tuple[float, np.ndarray]:
        beta = theta[:-1]
        log_sig = float(np.clip(theta[-1], -6.0, 4.0))
        sig = np.exp(log_sig)
        inv_sig = 1.0 / sig

        # Detected observations
        zd = (y_d - x_d @ beta) * inv_sig
        nll_d = np.sum(w_d * (log_sig + log_2pi_half + 0.5 * zd * zd))
        grad_beta = -(x_d.T @ (w_d * zd)) * inv_sig
        grad_log_sig = np.sum(w_d * (1.0 - zd * zd))

        # Left-censored observations: log Phi((y_c - mu)/sigma)
        if len(y_c) > 0:
            zc = (y_c - x_c @ beta) * inv_sig
            log_phi_cdf = log_ndtr(zc)
            nll_c = -np.sum(w_c * log_phi_cdf)
            # Inverse Mills ratio: phi(z) / Phi(z) computed stably in log space.
            log_pdf = -log_2pi_half - 0.5 * zc * zc
            ratio = np.exp(np.clip(log_pdf - log_phi_cdf, -60.0, 60.0))
            grad_beta = grad_beta + (x_c.T @ (w_c * ratio)) * inv_sig
            grad_log_sig = grad_log_sig + np.sum(w_c * ratio * zc)
        else:
            nll_c = 0.0

        return float(nll_d + nll_c), np.append(grad_beta, grad_log_sig)

    res = minimize(nll_and_grad, theta0, jac=True, method="L-BFGS-B")
    beta_hat = res.x[:-1]
    sig_hat = float(np.exp(np.clip(res.x[-1], -6.0, 4.0)))
    ok = bool(res.success and np.all(np.isfinite(beta_hat)) and np.isfinite(sig_hat) and sig_hat > 1e-4)
    return beta_hat, sig_hat, ok


def reverse_kaplan_meier_median(values: np.ndarray, detected: np.ndarray) -> tuple[float, float, pd.DataFrame]:
    """Exact reverse Kaplan-Meier CDF for left-censored data (median and mean-above-min).

    Returns (median_or_nan, survival_at_zero, curve_df[value, cdf]).
    """
    vals = np.asarray(values, dtype=float)
    det = np.asarray(detected, dtype=bool)
    mask = np.isfinite(vals)
    vals, det = vals[mask], det[mask]
    if len(vals) == 0:
        return np.nan, np.nan, pd.DataFrame(columns=["value", "cdf"])

    # Flip sign: left-censored Y <= c becomes right-censored U >= -c.
    u = -vals
    order = np.argsort(u)
    u_s, d_s = u[order], det[order]
    uniq_events = np.unique(u_s[d_s])

    surv = 1.0
    points = []
    for t in uniq_events:
        # surv BEFORE subtracting events at t equals P(U >= t) = P(Y <= -t) = CDF(-t).
        cdf_val = float(surv)
        at_risk = np.sum(u_s >= t)
        events = np.sum((u_s == t) & d_s)
        if at_risk > 0:
            surv *= 1.0 - events / at_risk
        points.append((-float(t), cdf_val))

    curve = pd.DataFrame(points, columns=["value", "cdf"]).sort_values("value").reset_index(drop=True)
    # Median is only identifiable if strictly less than half the mass remains in the censored tail
    # below the lowest detection (surv = P(Y < y_min) < 0.5).
    above = curve[curve["cdf"] >= 0.5]
    median = float(above["value"].iloc[0]) if (not above.empty and surv < 0.5) else np.nan
    at_zero_df = curve[curve["value"] <= 0.0]
    cdf_at_zero = float(at_zero_df["cdf"].iloc[-1]) if not at_zero_df.empty else float(surv)
    return median, cdf_at_zero, curve


def fit_ols_weighted(y: np.ndarray, x_mat: np.ndarray, sample_weight: np.ndarray | None = None) -> tuple[np.ndarray, bool]:
    """Weighted least squares with rank check."""
    y = np.asarray(y, dtype=float)
    x = np.asarray(x_mat, dtype=float)
    w = np.ones(len(y), dtype=float) if sample_weight is None else np.asarray(sample_weight, dtype=float)
    active = w > 0
    xw = x[active] * np.sqrt(w[active])[:, None]
    yw = y[active] * np.sqrt(w[active])
    if np.linalg.matrix_rank(xw) < x.shape[1]:
        return np.full(x.shape[1], np.nan), False
    beta, *_ = np.linalg.lstsq(xw, yw, rcond=None)
    return beta, bool(np.all(np.isfinite(beta)))


def host_bootstrap_hi(
    frame: pd.DataFrame,
    predictors: list[str],
    hosts: pd.Index,
    weights: np.ndarray,
    *,
    mode: str = "tobit",
    y_col: str = "delta_log_mhi",
    det_col: str = "detected",
) -> tuple[np.ndarray, np.ndarray, int]:
    """Run joint physical-host bootstrap for Tobit or OLS HI models.

    Returns (point_beta, boot_betas[n_boot, n_params], n_failed).
    """
    x_mat = np.column_stack([np.ones(len(frame)), frame[predictors].to_numpy(dtype=float)])
    y = frame[y_col].to_numpy(dtype=float)
    det = frame[det_col].to_numpy(dtype=bool)
    host_idx = hosts.get_indexer(frame["Group"])
    if np.any(host_idx < 0):
        raise ValueError("Frame contains a host absent from bootstrap host index")

    if mode == "tobit":
        beta0, sig0, ok0 = fit_tobit_left(y, det, x_mat)
        if not ok0:
            return np.full(x_mat.shape[1], np.nan), np.full((len(weights), x_mat.shape[1]), np.nan), len(weights)
        init = np.append(beta0, np.log(sig0))
        boots = np.full((len(weights), x_mat.shape[1]), np.nan)
        failed = 0
        for b, w_host in enumerate(weights):
            w_row = w_host[host_idx]
            beta_b, _, ok_b = fit_tobit_left(y, det, x_mat, sample_weight=w_row, init=init)
            if ok_b:
                boots[b] = beta_b
            else:
                failed += 1
        return beta0, boots, failed

    if mode == "ols":
        beta0, ok0 = fit_ols_weighted(y, x_mat)
        if not ok0:
            return np.full(x_mat.shape[1], np.nan), np.full((len(weights), x_mat.shape[1]), np.nan), len(weights)
        boots = np.full((len(weights), x_mat.shape[1]), np.nan)
        failed = 0
        for b, w_host in enumerate(weights):
            w_row = w_host[host_idx]
            beta_b, ok_b = fit_ols_weighted(y, x_mat, sample_weight=w_row)
            if ok_b:
                boots[b] = beta_b
            else:
                failed += 1
        return beta0, boots, failed

    raise ValueError(f"Unknown mode {mode!r}; expected 'tobit' or 'ols'.")
