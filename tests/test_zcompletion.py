"""Guards for the redshift-completion census (R-2026-11)."""

import numpy as np
import pandas as pd
import pytest

from cg3.zcompletion import (attach_redshifts, clean_parent, cone_radius_arcmin, locate_bgg,
                             median_pair_separation_kpc, minimal_enclosing_circle, kpc_per_arcsec,
                             rij_bin, tangent_plane, velocity_offset_kms)

ARCSEC = 1 / 3600


def _phot(n, **extra):
    base = dict(gid=1, objid=[str(10 + i) for i in range(n)], ra=10 + np.arange(n) * 60 * ARCSEC, dec=0.0,
                r0=16.0, r50=2.0, zsdss=np.nan, zwarn_sdss=np.nan, cls_sdss="")
    base.update(extra)
    return pd.DataFrame(base)


def test_cone_radius_is_three_theta_g_with_a_cap():
    np.testing.assert_allclose(cone_radius_arcmin([60.0, 3600.0]), [3.0, 60.0])


def test_clean_parent_requires_a_clean_legacy_counterpart_and_drops_repeats():
    sdss = pd.concat([_phot(3), _phot(1)], ignore_index=True)  # galaxy "10" listed twice in cone 1
    ls = pd.DataFrame(dict(ls_id=[1, 2, 3], ra=sdss.ra.iloc[:3] + 0.5 * ARCSEC, dec=0.0,
                           fracmasked_r=[0.0, 0.9, 0.0], fracin_r=1.0, fracflux_r=0.0, nobs_r=[3, 3, 0]))
    out = clean_parent(sdss, ls)
    assert list(out.objid) == ["10"]


def test_redshift_sources_follow_the_order_of_preference_and_skip_lim_members():
    phot = _phot(4, zsdss=[np.nan, 0.03, np.nan, np.nan], zwarn_sdss=[np.nan, 0, np.nan, np.nan],
                 cls_sdss=["", "GALAXY", "", ""])
    lim = pd.DataFrame(dict(objid=["10"], ra=phot.ra.iloc[[0]], dec=0.0, zcmb=0.02, zsrc=0))
    desi = pd.DataFrame(dict(targetid=["a", "b", "c"], ra=phot.ra.iloc[[0, 1, 2]].values, dec=0.0,
                             z=[0.021, 0.031, 0.025], zwarn=[0, 0, 0], deltachi2=[100, 100, 100]))
    lamost = pd.DataFrame(dict(RAJ2000=phot.ra.iloc[[2, 3]].values, DEJ2000=0.0, Class="GALAXY ",
                               z=[0.026, 0.040]))
    ned = pd.DataFrame(dict(objid=["13"], z_ned=[0.041]))
    out = attach_redshifts(phot, lim, desi, lamost, ned).set_index("objid")
    assert out.loc["10", "in_lim"] and np.isnan(out.loc["10", "z_new"])
    assert out.loc["11", "z_new_src"] == "sdss" and out.loc["11", "z_new"] == pytest.approx(0.03)
    assert out.loc["12", "z_new_src"] == "desi" and out.loc["12", "z_new"] == pytest.approx(0.025)
    assert out.loc["13", "z_new_src"] == "lamost" and out.loc["13", "z_ned"] == pytest.approx(0.041)


def test_failed_desi_redshifts_flag_the_footprint_only():
    phot = _phot(1)
    desi = pd.DataFrame(dict(targetid=["a"], ra=phot.ra, dec=0.0, z=0.02, zwarn=4, deltachi2=1.0))
    empty_lim = pd.DataFrame(dict(objid=[], ra=[], dec=[], zcmb=[], zsrc=[]))
    empty_lamost = pd.DataFrame(dict(RAJ2000=[], DEJ2000=[], Class=[], z=[]))
    out = attach_redshifts(phot, empty_lim, desi, empty_lamost).iloc[0]
    assert out.desi_any and np.isnan(out.z_desi) and out.missing


def test_bgg_found_by_identifier_or_by_its_lim_position():
    cone = _phot(2)
    lim = pd.DataFrame(dict(objid=["99"], ra=[cone.ra.iloc[1] + ARCSEC], dec=[0.0]))
    assert locate_bgg("10", cone, lim).objid == "10"
    assert locate_bgg("99", cone, lim).objid == "11"
    assert locate_bgg("77", cone, lim) is None


def test_minimal_enclosing_circle_of_a_square_and_of_an_obtuse_triangle():
    centre, radius = minimal_enclosing_circle([[0, 0], [2, 0], [2, 2], [0, 2]])
    np.testing.assert_allclose(centre, [1, 1])
    assert radius == pytest.approx(np.sqrt(2))
    centre, radius = minimal_enclosing_circle([[0, 0], [10, 0], [5, 1]])
    np.testing.assert_allclose(centre, [5, 0])
    assert radius == pytest.approx(5)


def test_median_pair_separation_of_a_square_quartet():
    z, side = 0.03, 60.0
    ra = np.array([0, side, side, 0]) * ARCSEC
    dec = np.array([0, 0, side, side]) * ARCSEC
    # four sides and two diagonals: the median is the side
    assert median_pair_separation_kpc(ra, dec, z) == pytest.approx(side * kpc_per_arcsec(z), rel=1e-4)


def test_tangent_plane_and_velocity_offset():
    np.testing.assert_allclose(tangent_plane([1.0], [60.0], 0.0, 60.0), [[1800.0, 0.0]])
    assert velocity_offset_kms(0.031, 0.03) == pytest.approx(299_792.458 * 0.001 / 1.03)


def test_rij_bins_match_the_window_edges():
    assert list(rij_bin([50, 94, 150, 219, 300, 500])) == ["<94", "<94", "94-219", "94-219", "219-450", ">450"]
