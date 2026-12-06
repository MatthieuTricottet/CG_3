"""Guards against optical self-pairs, velocity double counting and inconsistent host draws."""

from itertools import product

import numpy as np
import pandas as pd

from cg3.optical import (bootstrap_effect, canonical_galaxies, classification_bounds,
                         companion_roster, host_contrast_weights)


def test_repeated_survey_id_never_supplies_a_zero_separation_companion():
    lim = pd.DataFrame(dict(Id=[5, 6, 8, 11], objid=["11", "11", "22", "33"], lim_host=[1, 1, 1, 2],
                            ra=[0., 0., .01, .012], dec=0., zcmb=[.0302, .03, .032, .04],
                            zsrc=0, log_mass=10.))
    target = pd.DataFrame(dict(Id=[6], objid=["11"], da_kpc=[100000.]))
    sample = canonical_galaxies(lim, target)
    measured = companion_roster(target, sample).iloc[0]
    assert not measured.p30 and measured.fast and measured.fast_objid == "22"
    assert not measured.projected and measured.projected_objid == "33"
    lim.loc[lim.Id.eq(8), "zcmb"] = .0301
    measured = companion_roster(target, canonical_galaxies(lim, target)).iloc[0]
    assert measured.p30 and not measured.fast and measured.slow_objid == "22"
    assert np.isclose(measured.slow_theta, 36.)
    measured = companion_roster(target, canonical_galaxies(lim.iloc[:2], target)).iloc[0]
    assert measured.reference and not measured.p30


def test_bootstrap_retains_common_host_draws_and_marks_rank_failures():
    frame = pd.DataFrame(dict(Group=[2, 2, 3, 5], arm=[0, 0, 1, 1], score=[.1, .3, .7, .9]))
    hosts = pd.Index([5, 3, 2, 9])
    weights = np.array([[1, 1, 1, 1], [1, 0, 2, 1], [2, 1, 0, 1]])
    point, draws = bootstrap_effect(frame, "score", ["arm"], hosts, weights)
    np.testing.assert_allclose([point, draws[0], draws[1]], [.6, .6, .7])
    assert np.isnan(draws[2])


def test_classification_bounds_match_refits_of_every_assignment_by_host():
    frame = pd.DataFrame(dict(Group=[2, 2, 3, 5, 6, 6], arm=[0, 0, 0, 1, 1, 1],
                              mass=[10, 11, 12, 12, 14, 14.5]))
    hosts = pd.Index([3, 5, 6, 2])
    draws = np.array([[1, 1, 1, 1], [1, 1, 0, 2], [0, 0, 0, 4]])
    cols = ["arm", "mass"]
    weights = host_contrast_weights(frame, cols, hosts, draws)
    confirmed = np.array([0, 0, 0, 0, 0, 1], dtype=bool)
    unknown = np.array([1, 0, 1, 1, 0, 0], dtype=bool)
    low, high = classification_bounds(weights, confirmed, unknown)
    refits = []
    for assignments in product((False, True), repeat=unknown.sum()):
        y = confirmed.copy()
        y[unknown] = assignments
        _, coef = bootstrap_effect(frame.assign(flag=y), "flag", cols, hosts, draws)
        refits.append(coef)
    np.testing.assert_allclose(low, np.min(refits, axis=0), atol=1e-12)
    np.testing.assert_allclose(high, np.max(refits, axis=0), atol=1e-12)
    # These adjusted fits can give opposite weight signs within the same arm.
    assert weights[0, 0] > 0 and weights[0, 2] < 0
