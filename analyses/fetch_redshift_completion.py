"""Fetch the inputs of the R-2026-11 redshift-completion census.

Around each of the 764 frozen parent cores, within min(3 theta_G, 60 arcmin) of
its centre:

* SDSS DR17 (SkyServer SQL): PhotoPrimary galaxies with dereddened Petrosian
  r < 17.77, their Petrosian r50, and any SpecObj redshift linked by bestObjID;
* Legacy Surveys DR9 (NOIRLab Data Lab TAP, ls_dr9.tractor): positions and
  r-band quality flags of primary extended sources with dered_mag_r < 18.2.
  No Tractor shape or flux is kept (rule 5: the cones contain background
  galaxies of the blinded DESI shell);
* DESI DR1 (Data Lab, desi_dr1.zpix): positions and redshifts of primary GALAXY
  spectra with 0.003 < z < 0.05, with zwarn and deltachi2;
* LAMOST DR5 (VizieR V/164/dr5, CfA mirror): GALAXY spectra;
* NED (TAP, objdir): the nearest entry with a redshift within 3 arcsec of each
  clean cone galaxy that is absent from Lim and has no SDSS, DESI or LAMOST
  redshift. Redshifts with a photometric flag or an uncertainty >= 0.002 are
  kept in the file but not used (z_ned is empty).

Each file is fetched only when absent. sources.json records the services, the
query templates and the SHA-256 of every file. Only public positions are sent.
Run from CG_3: python -m cg3 --include-data --only claude_fetch_redshift_completion
"""

import concurrent.futures as cf
import hashlib
import io
import json
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import date

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import write_text_atomic
from cg3.zcompletion import (annotate_cones, attach_redshifts, clean_parent, cone_radius_arcmin, core_geometry,
                             ned_targets, read_lim)

SKYSERVER = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch"
DATALAB = "https://datalab.noirlab.edu/tap/sync"
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
NED_TAP = "https://ned.ipac.caltech.edu/tap/sync"
NED_RADIUS_ARCSEC = 3.0

SDSS_SQL = """SELECT c.gid, p.objid, p.ra, p.dec, p.petroMag_r - p.extinction_r AS r0,
    p.petroR50_r AS r50, s.z AS zsdss, s.zWarning AS zwarn_sdss, s.class AS cls_sdss, s.survey AS survey_sdss
    FROM (VALUES {values}) AS c(gid, ra, dec, rad)
    CROSS APPLY dbo.fGetNearbyObjEq(c.ra, c.dec, c.rad) n
    JOIN PhotoPrimary p ON p.objid = n.objid
    LEFT JOIN SpecObj s ON s.bestObjID = p.objid
    WHERE p.type = 3 AND p.petroMag_r - p.extinction_r < 17.77"""
LEGACY_ADQL = """SELECT {gid} AS gid, ls_id, ra, dec, fracflux_r, fracmasked_r, fracin_r, nobs_r
    FROM ls_dr9.tractor WHERE brick_primary = 1 AND dered_mag_r < 18.2 AND type <> 'PSF' AND type <> 'DUP'
    AND 't' = q3c_radial_query(ra, dec, {ra:.7f}, {dec:.7f}, {rad:.6f})"""
DESI_ADQL = """SELECT {gid} AS gid, targetid, mean_fiber_ra AS ra, mean_fiber_dec AS dec, z,
    zwarn, deltachi2, coadd_fiberstatus, survey, program
    FROM desi_dr1.zpix WHERE zcat_primary = 't' AND spectype = 'GALAXY' AND z > 0.003 AND z < 0.05
    AND 't' = q3c_radial_query(mean_fiber_ra, mean_fiber_dec, {ra:.7f}, {dec:.7f}, {rad:.6f})"""
LAMOST_PARAMS = {"-source": "V/164/dr5", "-out": "RAJ2000,DEJ2000,Class,z,e_z,snrr,ObsID", "Class": "GALAXY",
                 "-out.max": "unlimited", "-sort": "_r"}
NED_ADQL = "SELECT prefname, ra, dec, z, zflag, zunc, z_bibcode, prefphytype FROM NEDTAP.objdir WHERE {cond}"


def retry(call, tries=6, wait=10):
    for k in range(tries):
        try:
            return call()
        except (urllib.error.URLError, TimeoutError, RuntimeError) as err:  # network or service error
            if k == tries - 1:
                raise
            print(f"  retry after {type(err).__name__}: {str(err)[:120]}", flush=True)
            time.sleep(wait * (k + 1))
    raise AssertionError("unreachable")


def skyserver(sql):
    url = SKYSERVER + "?" + urllib.parse.urlencode({"cmd": " ".join(sql.split()), "format": "csv"})
    with urllib.request.urlopen(url, timeout=300) as r:
        lines = r.read().decode().splitlines()
    if lines and lines[0].startswith("#Table"):
        lines = lines[1:]
    if lines and "error" in lines[0].lower():
        raise RuntimeError(lines[0][:300])
    return pd.read_csv(io.StringIO("\n".join(lines)), dtype={"objid": str}) if lines else pd.DataFrame()


def tap(service, adql):
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": 2_000_000,
                                   "QUERY": " ".join(adql.split())}).encode()
    with urllib.request.urlopen(urllib.request.Request(service, data=data), timeout=600) as r:
        text = r.read().decode()
    if "QUERY_STATUS" in text[:2000] and "ERROR" in text[:2000]:
        raise RuntimeError(text[:400])
    return pd.read_csv(io.StringIO(text), dtype={"targetid": str})


def vizier_cone(ra, dec, rad_arcmin):
    params = dict(LAMOST_PARAMS, **{"-c": f"{ra:.6f} {dec:+.6f}", "-c.rm": f"{rad_arcmin:.3f}"})
    with urllib.request.urlopen(VIZIER + "?" + urllib.parse.urlencode(params), timeout=120) as r:
        lines = [ln for ln in r.read().decode().splitlines() if ln and not ln.startswith("#")]
    if len(lines) <= 2:
        return pd.DataFrame()
    header = lines[0].split("\t")
    body = [ln for ln in lines[2:] if not ln.startswith("-")]
    return pd.read_csv(io.StringIO("\n".join(["\t".join(header)] + body)), sep="\t")


def fetch_sdss(cores, batch=15):
    def one(chunk):
        values = ", ".join(f"({int(g)}, {ra:.7f}, {de:.7f}, {r:.4f})"
                           for g, ra, de, r in zip(chunk.Group, chunk.RA_c, chunk.Dec_c, chunk.rad))
        return retry(lambda: skyserver(SDSS_SQL.format(values=values)))
    chunks = [cores.iloc[i:i + batch] for i in range(0, len(cores), batch)]
    with cf.ThreadPoolExecutor(4) as pool:
        return pd.concat(list(pool.map(one, chunks)), ignore_index=True)


def fetch_per_core(cores, template, service=DATALAB, workers=8):
    def one(core):
        return retry(lambda: tap(service, template.format(gid=int(core.Group), ra=core.RA_c, dec=core.Dec_c,
                                                         rad=core.rad / 60.0)))
    with cf.ThreadPoolExecutor(workers) as pool:
        return pd.concat(list(pool.map(one, list(cores.itertuples()))), ignore_index=True)


def fetch_lamost(cores):
    def one(core):
        table = retry(lambda: vizier_cone(core.RA_c, core.Dec_c, core.rad))
        if len(table):
            table.insert(0, "gid", int(core.Group))
        return table
    with cf.ThreadPoolExecutor(4) as pool:
        return pd.concat(list(pool.map(one, list(cores.itertuples()))), ignore_index=True)


def fetch_ned(targets, chunk=25):
    radius = NED_RADIUS_ARCSEC / 3600.0

    def one(block):
        cond = " OR ".join(f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {a:.6f}, {d:.6f}, {radius:.6f}))=1"
                           for a, d in zip(block.ra, block.dec))
        found = retry(lambda: tap(NED_TAP, NED_ADQL.format(cond=cond)), tries=8)
        found = found[found.z.notna()]
        rows = []
        for gal in block.itertuples():
            sep = np.hypot((found.ra - gal.ra) * np.cos(np.radians(gal.dec)), found.dec - gal.dec) * 3600.0
            near = found[sep < NED_RADIUS_ARCSEC]
            if near.empty:
                continue
            best = near.loc[sep[sep < NED_RADIUS_ARCSEC].idxmin()]
            rows.append(dict(objid=gal.objid, z_ned_raw=best.z, zflag=best.zflag, zunc=best.zunc,
                             bib=best.z_bibcode, name=best.prefname))
        return pd.DataFrame(rows)

    blocks = [targets.iloc[i:i + chunk] for i in range(0, len(targets), chunk)]
    with cf.ThreadPoolExecutor(2) as pool:
        ned = pd.concat(list(pool.map(one, blocks)), ignore_index=True)
    spectroscopic = ned.zunc.fillna(1).lt(0.002) & ~ned.zflag.astype(str).str.upper().str.startswith("P")
    ned["spec_like"] = spectroscopic
    ned["z_ned"] = np.where(spectroscopic, ned.z_ned_raw, np.nan)
    return ned


def main():
    cores = pd.read_csv(paths.PARENT_CORES, dtype={"bgg_objid": str})
    cores["rad"] = cone_radius_arcmin(cores.theta_G_arcsec)
    paths.REDSHIFT_COMPLETION.mkdir(parents=True, exist_ok=True)
    steps = [(paths.ZC_SDSS, "SkyServer DR17", SDSS_SQL, lambda: fetch_sdss(cores)),
             (paths.ZC_LEGACY, "Data Lab ls_dr9.tractor", LEGACY_ADQL, lambda: fetch_per_core(cores, LEGACY_ADQL)),
             (paths.ZC_DESI, "Data Lab desi_dr1.zpix", DESI_ADQL, lambda: fetch_per_core(cores, DESI_ADQL)),
             (paths.ZC_LAMOST, "VizieR V/164/dr5", json.dumps(LAMOST_PARAMS), lambda: fetch_lamost(cores))]
    for path, service, query, fetch in steps:
        if path.exists():
            print(f"{path.name}: kept ({sum(1 for _ in path.open()) - 1} rows)")
            continue
        table = fetch()
        write_text_atomic(path, table.to_csv(index=False))
        print(f"{path.name}: {len(table)} rows from {service}")

    if not paths.ZC_NED.exists():
        lim = read_lim(paths.LIM_GALAXIES)
        sats = pd.read_csv(paths.PARENT_SATELLITES, dtype={"objid": str})
        phot = attach_redshifts(clean_parent(pd.read_csv(paths.ZC_SDSS, dtype={"objid": str}),
                                             pd.read_csv(paths.ZC_LEGACY)),
                                lim, pd.read_csv(paths.ZC_DESI, dtype={"targetid": str}),
                                pd.read_csv(paths.ZC_LAMOST))
        targets = ned_targets(annotate_cones(phot, core_geometry(cores, sats, phot, lim)))
        print(f"NED: querying {len(targets)} galaxies absent from Lim without another redshift")
        write_text_atomic(paths.ZC_NED, fetch_ned(targets).to_csv(index=False))
    print(f"{paths.ZC_NED.name}: {sum(1 for _ in paths.ZC_NED.open()) - 1} rows")

    sources = {"date": date.today().isoformat(), "cones": "min(3 theta_G, 60 arcmin) around the frozen core centre",
               "files": {}}
    queries = {paths.ZC_SDSS: (SKYSERVER, SDSS_SQL), paths.ZC_LEGACY: (DATALAB, LEGACY_ADQL),
               paths.ZC_DESI: (DATALAB, DESI_ADQL), paths.ZC_LAMOST: (VIZIER, json.dumps(LAMOST_PARAMS)),
               paths.ZC_NED: (NED_TAP, NED_ADQL + f"  [CIRCLE radius {NED_RADIUS_ARCSEC} arcsec, 25 per query]")}
    for path, (service, query) in queries.items():
        sources["files"][path.name] = {"service": service, "query": " ".join(query.split()),
                                       "rows": sum(1 for _ in path.open()) - 1,
                                       "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    write_text_atomic(paths.REDSHIFT_COMPLETION / "sources.json", json.dumps(sources, indent=2) + "\n")


if __name__ == "__main__":
    main()
