"""Matching prioritises support and preserves dependence through shared Lim hosts."""

import numpy as np
import pandas as pd

from cg3.visual_control import component_interval, match_appearance


def test_maximum_cardinality_then_distance_and_region():
    a = pd.DataFrame(dict(objid=["a", "b"], region="north", log_theta=[.1, .0], delta_mag=0.,
                          log_resolution=0., psf_r_arcsec=1.))
    b = pd.DataFrame(dict(objid=["x", "y", "z"], region=["north", "north", "south"],
                          log_theta=[.09, .2, 0.], delta_mag=0., log_resolution=0., psf_r_arcsec=1.))
    pairs = match_appearance(a, b)
    assert list(zip(pairs.physical_objid, pairs.projected_objid)) == [("a", "y"), ("b", "x")]
    assert match_appearance(a, b.iloc[:0]).empty


def test_component_bootstrap_links_neighbour_hosts_and_weights_matches_equally():
    matches = pd.DataFrame(dict(physical_Group=[1, 2, 3], projected_Group=[4, 5, 6],
                                physical_neighbour_host=[1, 2, 3], projected_neighbour_host=[7, 7, 8],
                                physical_disturbance=[.6, .3, .4], projected_disturbance=[.1, .2, .4]))
    n, point, lo, hi = component_interval(matches)
    assert n == 2
    np.testing.assert_allclose([point, lo, hi], [.2, 0., .3])
    assert np.isnan(component_interval(matches.iloc[:2])[2:]).all()
