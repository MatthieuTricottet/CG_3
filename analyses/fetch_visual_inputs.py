"""Rebuild the small public SDSS photometry and DR8 brick-seeing extracts for R-2026-06."""

import argparse
import hashlib
import io
import json
from pathlib import Path
import tempfile
from urllib.parse import urlencode
from urllib.request import urlopen

from astropy.coordinates import SkyCoord
from astropy.io import fits
import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import write_text_atomic
from optical_pairs import load_sample

DR8 = "https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr8"
SKYSERVER = "https://skyserver.sdss.org/dr16/SkyServerWS/SearchTools/SqlSearch"
BRICKS = {"dr8-bricks.fits.gz": f"{DR8}/survey-bricks.fits.gz",
          **{f"dr8-{r}.fits.gz": f"{DR8}/{r}/survey-bricks-dr8-{r}.fits.gz" for r in ("north", "south")}}


def targets(sample):
    blocks = []
    for flag, label in (("p30", "slow"), ("fast", "fast"), ("projected", "projected")):
        selected = sample.loc[sample[flag], ["objid", "RA", "Dec", f"{label}_objid"]]
        blocks.append(selected.rename(columns={f"{label}_objid": "neighbour"}))
    return pd.concat(blocks).sort_values("objid")


def photometry(selected):
    ids = sorted(set(selected.objid) | set(selected.neighbour))
    if not all(i.isdigit() for i in ids):
        raise ValueError("An optical target lacks a numeric SDSS object identifier")
    query = ("SELECT CAST(objID AS VARCHAR(24)) AS objid, petroMag_r, petroR50_r "
             "FROM PhotoObjAll WHERE objID IN (" + ",".join(ids) + ") ORDER BY objID")
    with urlopen(SKYSERVER + "?" + urlencode({"cmd": query, "format": "csv"}), timeout=80) as stream:
        raw = stream.read().decode("utf-8-sig")
    frame = pd.read_csv(io.StringIO(raw), comment="#", dtype={"objid": str})
    if not set(frame.objid).issubset(ids) or not frame.objid.is_unique or frame.empty:
        raise ValueError("Unexpected SDSS photometry response")
    return frame, query


def brick_seeing(selected, cache):
    hashes = {}
    for filename, url in BRICKS.items():
        path = cache / filename
        if not path.exists():
            with urlopen(url, timeout=120) as stream, path.open("wb") as out:
                while chunk := stream.read(1024*1024):
                    out.write(chunk)
        with path.open("rb") as stream:
            hashes[filename] = hashlib.file_digest(stream, "sha256").hexdigest()
    positions = selected[["objid", "RA", "Dec"]].copy()
    north_galactic = SkyCoord(positions.RA, positions.Dec, unit="deg").galactic.b.deg > 0
    positions["region"] = np.where(positions.Dec.ge(32.375) & north_galactic, "north", "south")
    names = []
    with fits.open(cache / "dr8-bricks.fits.gz") as hdus:
        geom = hdus[1].data
        ra1, ra2, de1, de2 = (geom[k] for k in ("RA1", "RA2", "DEC1", "DEC2"))
        for r in positions.itertuples():
            inside = ((r.RA - ra1) % 360 < (ra2 - ra1) % 360) & (r.Dec >= de1) & (r.Dec < de2)
            matches = geom["BRICKNAME"][inside]
            if len(matches) != 1:
                raise ValueError(f"No unique DR8 brick for {r.objid}")
            names.append(matches[0].strip())
    positions["brick"] = names
    frames = []
    for region, fields in positions.groupby("region"):
        with fits.open(cache / f"dr8-{region}.fits.gz") as hdus:
            table = hdus[1].data
            psf = pd.Series(np.array(table["psfsize_r"], dtype=float), index=table["brickname"].astype(str))
            frames.append(fields.assign(psf_r_arcsec=fields.brick.map(psf)))
    return pd.concat(frames).sort_values("objid"), hashes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bricks-dir", type=Path, help="directory with the three full DR8 summary files")
    args = parser.parse_args()
    selected = targets(load_sample())
    phot, query = photometry(selected)
    with tempfile.TemporaryDirectory() as tmp:
        seeing, hashes = brick_seeing(selected, args.bricks_dir or Path(tmp))
    write_text_atomic(paths.VISUAL_PHOTOMETRY, phot.to_csv(index=False))
    write_text_atomic(paths.VISUAL_PSF, seeing.to_csv(index=False, float_format="%.8g"))
    meta = {"sdss": SKYSERVER, "query": query, "brick_urls": BRICKS, "brick_sha256": hashes}
    write_text_atomic(paths.VISUAL_INPUTS / "sources.json", json.dumps(meta, sort_keys=True, indent=2) + "\n")
    print(f"{len(phot)} SDSS photometry rows and {seeing.psf_r_arcsec.notna().sum()} brick PSFs")


if __name__ == "__main__":
    main()
