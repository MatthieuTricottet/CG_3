"""Fetch Legacy Surveys DR8 brick-level r-band seeing for all 2,292 parent satellites (R-2026-12).

Only brick-level survey summary tables (survey-bricks.fits.gz and
survey-bricks-dr8-{north,south}.fits.gz) are downloaded; no galaxy properties
from any DESI shell are queried or inspected.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import tempfile
from urllib.request import urlopen

from astropy.coordinates import SkyCoord
from astropy.io import fits
import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import write_text_atomic

DR8 = "https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr8"
BRICKS = {
    "dr8-bricks.fits.gz": f"{DR8}/survey-bricks.fits.gz",
    **{f"dr8-{r}.fits.gz": f"{DR8}/{r}/survey-bricks-dr8-{r}.fits.gz" for r in ("north", "south")},
}


def brick_seeing_all(positions: pd.DataFrame, cache: Path) -> tuple[pd.DataFrame, dict[str, str]]:
    """Map (objid, RA, Dec) to Legacy Surveys DR8 region, brickname, and median r-band PSF FWHM."""
    hashes: dict[str, str] = {}
    for filename, url in BRICKS.items():
        path = cache / filename
        if not path.exists():
            with urlopen(url, timeout=180) as stream, path.open("wb") as out:
                while chunk := stream.read(1024 * 1024):
                    out.write(chunk)
        with path.open("rb") as stream:
            hashes[filename] = hashlib.file_digest(stream, "sha256").hexdigest()

    pos = positions[["objid", "RA", "Dec"]].drop_duplicates("objid").copy()
    north_galactic = SkyCoord(pos.RA.to_numpy(), pos.Dec.to_numpy(), unit="deg").galactic.b.deg > 0
    pos["region"] = np.where((pos.Dec.to_numpy() >= 32.375) & north_galactic, "north", "south")

    names: list[str] = []
    with fits.open(cache / "dr8-bricks.fits.gz") as hdus:
        geom = hdus[1].data
        ra1 = np.asarray(geom["RA1"], dtype=float)
        ra2 = np.asarray(geom["RA2"], dtype=float)
        de1 = np.asarray(geom["DEC1"], dtype=float)
        de2 = np.asarray(geom["DEC2"], dtype=float)
        bnames = np.asarray(geom["BRICKNAME"], dtype=str)
        width = (ra2 - ra1) % 360.0
        for row in pos.itertuples(index=False):
            inside = ((row.RA - ra1) % 360.0 < width) & (row.Dec >= de1) & (row.Dec < de2)
            matches = bnames[inside]
            if len(matches) != 1:
                raise ValueError(f"Expected 1 DR8 brick for {row.objid}, found {len(matches)}")
            names.append(matches[0].strip())
    pos["brick"] = names

    frames = []
    for region, fields in pos.groupby("region"):
        with fits.open(cache / f"dr8-{region}.fits.gz") as hdus:
            table = hdus[1].data
            brick_idx = np.char.strip(np.asarray(table["brickname"], dtype=str))
            psf = pd.Series(np.asarray(table["psfsize_r"], dtype=float), index=brick_idx)
            frames.append(fields.assign(psf_r_arcsec=fields.brick.map(psf)))
    out = pd.concat(frames, ignore_index=True).sort_values("objid").reset_index(drop=True)
    return out, hashes


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bricks-dir", type=Path, help="Optional cache directory for DR8 brick FITS files")
    args = parser.parse_args()

    sats = pd.read_csv(paths.PARENT_SATELLITES, dtype={"objid": str}, usecols=["objid", "RA", "Dec"])
    with tempfile.TemporaryDirectory() as tmp:
        seeing, hashes = brick_seeing_all(sats, args.bricks_dir or Path(tmp))

    paths.VISUAL_INPUTS.mkdir(parents=True, exist_ok=True)
    write_text_atomic(paths.VISUAL_PSF_PARENT, seeing.to_csv(index=False, float_format="%.8g"))
    meta = {
        "n_satellites": int(len(seeing)),
        "n_valid_psf": int(seeing.psf_r_arcsec.notna().sum()),
        "brick_urls": BRICKS,
        "brick_sha256": hashes,
    }
    write_text_atomic(paths.VISUAL_INPUTS / "sources_parent.json", json.dumps(meta, sort_keys=True, indent=2) + "\n")
    print(f"Froze DR8 brick PSFs for {len(seeing)} parent satellites "
          f"({seeing.psf_r_arcsec.notna().sum()} with finite psf_r_arcsec).")


if __name__ == "__main__":
    main()
