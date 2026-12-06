"""Every DESI cone must enforce Paper IV's redshift mask at the archive."""

import sqlite3

from analyses.fetch_p30_followup import query


def test_desi_query_returns_only_permitted_redshifts_in_each_cone():
    points = [(1, "candidate", "11", 100.0, 0.0), (1, "satellite", "12", 101.0, 0.0)]
    with sqlite3.connect(":memory:") as db:
        db.execute("ATTACH ':memory:' AS desi_dr1")
        db.execute("CREATE TABLE desi_dr1.zpix (targetid, mean_fiber_ra, mean_fiber_dec, z, zerr, "
                   "zwarn, deltachi2, coadd_fiberstatus, zcat_primary, spectype)")
        db.create_function("q3c_radial_query", 5, lambda x, y, ra, dec, r: "t" if x == ra and y == dec else "f")
        for ra in (100.0, 101.0, 150.0):
            for z in (0, 0.0452, 0.05, 0.0969, 0.10):
                db.execute("INSERT INTO desi_dr1.zpix VALUES (1, ?, 0, ?, 0, 0, 50, 0, 't', 'GALAXY')", (ra, z))
        found = [(r[1], r[3]) for r in db.execute(query("desi_dr1", points))]
        assert sorted(found) == [(100.0, 0.0452), (100.0, 0.10), (101.0, 0.0452), (101.0, 0.10)]
