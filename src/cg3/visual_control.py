"""Registered matching on projected appearance and host-linked uncertainty."""

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

CALIPERS = pd.Series(dict(log_theta=.15, delta_mag=.5, log_resolution=.20, psf_r_arcsec=.20))


def match_appearance(physical, projected):
    """Maximum-cardinality matching within all calipers, then minimum squared distance."""
    a = physical[CALIPERS.index].to_numpy(dtype=float)
    b = projected[CALIPERS.index].to_numpy(dtype=float)
    offsets = (a[:, None, :] - b[None, :, :]) / CALIPERS.to_numpy()
    allowed = (np.abs(offsets) <= 1).all(axis=2)
    allowed &= physical.region.to_numpy()[:, None] == projected.region.to_numpy()[None, :]
    # An inadmissible edge costs more than the maximum total cost of admissible edges.
    penalty = (min(len(a), len(b)) + 1) * (len(CALIPERS) + 1)
    cost = np.where(allowed, (offsets**2).sum(axis=2), penalty)
    i, j = linear_sum_assignment(cost)
    keep = allowed[i, j]
    return pd.concat([physical.iloc[i[keep]].reset_index(drop=True).add_prefix("physical_"),
                      projected.iloc[j[keep]].reset_index(drop=True).add_prefix("projected_")], axis=1)


def component_interval(pairs, seed=20261204, n_draws=3999):
    """Equal weight per matched difference; jointly resample pairs linked by any host."""
    if pairs.empty:
        return 0, np.nan, np.nan, np.nan
    differences = (pairs.physical_disturbance - pairs.projected_disturbance).to_numpy()
    hosts = pairs[["physical_Group", "physical_neighbour_host", "projected_Group", "projected_neighbour_host"]]
    codes = pd.factorize(hosts.to_numpy().ravel())[0]
    incidence = coo_matrix((np.ones(len(codes)), (np.repeat(np.arange(len(pairs)), 4), codes))).tocsr()
    n, labels = connected_components(incidence @ incidence.T, directed=False)
    if n < 2:
        return n, differences.mean(), np.nan, np.nan
    sizes, sums = np.bincount(labels), np.bincount(labels, weights=differences)
    draws = np.random.default_rng(seed).integers(n, size=(n_draws, n))
    lo, hi = np.quantile(sums[draws].sum(axis=1)/sizes[draws].sum(axis=1), [.025, .975])
    return n, differences.mean(), lo, hi
