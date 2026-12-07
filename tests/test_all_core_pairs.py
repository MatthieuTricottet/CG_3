import sys

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.all_core_pairs import measure_quartets, quartet_pairs

sys.path.insert(0, str(paths.ANALYSES_DIR))
import millennium_core_pairs as mock


def test_internal_pairs_respect_target_role_spectra_and_true_distance():
    galaxies = pd.DataFrame(dict(objid=list("abcd"), ra=[0., .005, .006, 1.], dec=0.,
                                 zcmb=.03, da_kpc=100000., log_mass=10., usable=True,
                                 z_cosmo=.03, x_cMpc=[100., 100.05, 101., 102.], y_cMpc=0., z_cMpc=0.))
    flags, pairs = quartet_pairs(galaxies)
    assert flags.tolist() == [True, True, False]
    assert pairs == {("a", "b"), ("a", "c"), ("b", "c")}
    flags, pairs = quartet_pairs(galaxies, max_true_kpc=60)
    assert flags.tolist() == [True, False, False]
    assert pairs == {("a", "b")}
    galaxies.loc[1, "usable"] = False
    galaxies.loc[2, "log_mass"] = 11.01
    assert not quartet_pairs(galaxies)[0].any()


def test_mock_shared_partial_and_split_quartets(tmp_path, monkeypatch, capsys):
    rows = []
    for host in range(6):
        for i, angle in enumerate([0., .010, .078, .116, .121]):
            rows.append(dict(objid=f"{host}-{i}", Group=str(host), ra=host + angle*(1 + .012*host), dec=0.,
                             z_obs=.03, z_cosmo=.03, sdss_r_obs=15., abs_r=-21.8+i*.28,
                             stellarMass=1e10, x=100+host+i*.005, y=0., z=0.))
    catalogue = tmp_path / "galaxies.csv"
    pd.DataFrame(rows).to_csv(catalogue, index=False)
    galaxies = mock.load_galaxies(catalogue, .678)
    assert np.isclose(galaxies.loc["0-0", "M_r"], -21.8 + 5*np.log10(.678))
    assert np.isclose(galaxies.loc["0-0", "x_cMpc"], 100/.678)
    cg = pd.DataFrame(dict(uid=["same"]*4 + ["partial"]*4 + ["split"]*4,
                           objid=["0-0","0-1","0-2","0-3", "1-0","1-1","1-2","1-4",
                                  "2-0","2-1","2-2","3-3"]))
    rosters = mock.window_quartets(galaxies, cg)
    assert set(rosters.loc[rosters.is_cg, "uid"]) == {"same", "partial"}
    assert len(rosters.loc[~rosters.is_cg]) == 6
    measured = measure_quartets(rosters, galaxies, max_true_kpc=60).set_index("uid")
    assert measured.loc["same", "members"] == measured.loc["parent_0", "members"]
    assert measured.loc["partial", "members"] != measured.loc["parent_1", "members"]
    assert measured.loc["same", "positives"] == 1
    member_file = tmp_path / "members.csv"
    cg.to_csv(member_file, index=False)
    monkeypatch.setattr(sys, "argv", ["millennium_core_pairs.py", "--galaxies", str(catalogue),
                                      "--cg-members", str(member_file), "--h", ".678"])
    mock.main()
    report = capsys.readouterr().out
    assert "P30 and true separation <60 kpc" in report
    assert report.count("adjusted CG4 - all cores:") == 2
