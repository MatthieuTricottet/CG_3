"""Identity-safe spectroscopic companions and joint host resampling (R-2026-05)."""

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


def canonical_galaxies(catalogue, pc):
    """Select the PC spectrum if present, otherwise the first Lim row for a survey ID."""
    lim = catalogue.copy()
    valid = lim.objid.str.fullmatch(r"[1-9][0-9]*").fillna(False)
    lim.loc[~valid, "objid"] = "LimRow:" + lim.loc[~valid, "Id"].astype(str)
    lim["pc_row"] = lim.Id.isin(pc.Id)
    lim = lim.sort_values(["pc_row", "Id"], ascending=[False, True]).drop_duplicates("objid")
    return lim.drop(columns="pc_row").reset_index(drop=True)


def sky_vectors(ra, dec):
    lon, lat = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack((np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)))


def companion_roster(targets, catalogue, exclude=None):
    """Nearest distinct major neighbours within 100 kpc, using target angular distances.

    ``exclude`` maps a target objid to objids that cannot be its companion below 30 kpc
    (R-2026-14 removes the other core members). The isolated reference is unchanged.
    """
    xyz = sky_vectors(catalogue.ra, catalogue.dec)
    sky = cKDTree(xyz)
    lookup = pd.Series(catalogue.index, index=catalogue.objid)
    rows = []
    for target in targets.itertuples():
        i = lookup.at[target.objid]
        if catalogue.at[i, "Id"] != target.Id:
            raise ValueError(f"Target {target.objid} did not resolve to its PC spectrum")
        candidates = np.asarray(sky.query_ball_point(xyz[i], 2*np.sin(50/target.da_kpc)), dtype=int)
        others = catalogue.iloc[candidates[candidates != i]].copy()
        others = others.loc[others.log_mass.sub(catalogue.at[i, "log_mass"]).abs().le(1)]
        chord = np.linalg.norm(xyz[others.index] - xyz[i], axis=1)
        angle = 2*np.arcsin(np.clip(chord/2, 0, 1))
        others["rp"] = angle * target.da_kpc
        others["theta"] = np.rad2deg(angle) * 3600
        others = others.loc[others.rp.lt(100)].sort_values(["rp", "Id"])
        z = catalogue.at[i, "zcmb"]
        dv = 299792.458 * (others.zcmb - z).abs() / (1 + z)
        near = others.rp.lt(30) & others.zsrc.isin([0, 1, 2, 5, 6])
        if exclude is not None:
            near &= ~others.objid.isin(list(exclude.get(target.objid, ())))
        slow = others.loc[near & dv.le(300)]
        fast = others.loc[near & dv.gt(300) & dv.le(1000)]
        projected = others.loc[near & dv.gt(1000)]
        row = dict(objid=target.objid, reference=others.empty, p30=not slow.empty,
                   fast=slow.empty and not fast.empty,
                   projected=slow.empty and fast.empty and not projected.empty)
        for label, selection in (("slow", slow), ("fast", fast), ("projected", projected)):
            row[f"{label}_objid"] = None if selection.empty else selection.objid.iloc[0]
            row[f"{label}_host"] = None if selection.empty else selection.lim_host.iloc[0]
            row[f"{label}_theta"] = np.nan if selection.empty else selection.theta.iloc[0]
        rows.append(row)
    return pd.DataFrame(rows)


def bootstrap_effect(frame, outcome, columns, host_index, draws):
    """First non-intercept coefficient, reusing the supplied host multiplicities."""
    x = np.column_stack((np.ones(len(frame)), frame[columns].to_numpy(dtype=float)))
    y = frame[outcome].to_numpy(dtype=float)
    coeff, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
    if rank != x.shape[1]:
        raise ValueError(f"Unidentified {outcome} contrast on {columns[0]}")
    k = x.shape[1]
    normal = np.zeros((len(host_index), k, k))
    rhs = np.zeros((len(host_index), k))
    for host, idx in frame.groupby("Group").indices.items():
        h = host_index.get_loc(host)
        normal[h] = x[idx].T @ x[idx]
        rhs[h] = x[idx].T @ y[idx]
    lhs = (draws @ normal.reshape(len(host_index), -1)).reshape(-1, k, k)
    valid = np.linalg.matrix_rank(lhs) == k
    b = np.full(len(draws), np.nan)
    b[valid] = np.linalg.solve(lhs[valid], (draws[valid] @ rhs)[:, :, None])[:, 1, 0]
    return coeff[1], b


def host_contrast_weights(frame, columns, host_index, draws):
    """OLS response weights for the first predictor in each physical-host resample.

    Multiplying a row of weights by any response vector gives that draw's
    adjusted coefficient. Singular draws have NaN weights.
    """
    design = np.column_stack((np.ones(len(frame)), frame[columns].to_numpy(dtype=float)))
    host = host_index.get_indexer(frame["Group"])
    if (host < 0).any():
        raise ValueError("A satellite host is missing from the resampling index")
    contrast = np.zeros(design.shape[1])
    contrast[1] = 1
    weights = np.full((len(draws), len(frame)), np.nan)
    for i, draw in enumerate(draws):
        root_weight = np.sqrt(draw[host])
        weighted_design = root_weight[:, None] * design
        # Solve X_w.T w = e for its minimum-norm solution using SVD.
        dual, _, rank, _ = np.linalg.lstsq(weighted_design.T, contrast, rcond=None)
        if rank == design.shape[1]:
            weights[i] = root_weight * dual
    return weights


def classification_bounds(weights, confirmed, unknown):
    """Extrema of each weighted contrast when flagged binary responses can flip to one."""
    confirmed = np.asarray(confirmed, dtype=bool)
    unknown = np.asarray(unknown, dtype=bool)
    if (confirmed & unknown).any():
        raise ValueError("A confirmed satellite cannot have an uncertain P30 classification")
    baseline = weights @ confirmed
    possible = weights[:, unknown]
    return (baseline + np.minimum(possible, 0).sum(axis=1),
            baseline + np.maximum(possible, 0).sum(axis=1))
