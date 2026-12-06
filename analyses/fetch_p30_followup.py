"""Fetch the six positional checks registered in R-2026-16."""

import argparse
import csv
import io
import json
import math
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone

import pandas as pd

from cg3 import paths
from cg3.latex_values import write_text_atomic
from cg3.zcompletion import C_KMS, sky, velocity_offset_kms

SERVICES = {
    "sdss_dr17": "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch",
    "sdss_dr19": "https://skyserver.sdss.org/dr19/SkyServerWS/SearchTools/SqlSearch",
    "sdss_dr19_boss": "https://skyserver.sdss.org/dr19/SkyServerWS/SearchTools/SqlSearch",
    "desi_dr1": "https://datalab.noirlab.edu/query/query",
}


def pointings():
    candidates = pd.read_csv(paths.P30_FOLLOWUP, dtype={"candidate_objid": str, "satellite_objid": str})
    satellites = pd.read_csv(paths.PARENT_SATELLITES, dtype={"objid": str}).set_index("objid")
    points = []
    for row in candidates.loc[candidates.Group.isin([1248, 1685, 3859])].itertuples():
        sat = satellites.loc[row.satellite_objid]
        points.extend([
            (row.Group, "candidate", row.candidate_objid, row.candidate_ra_deg, row.candidate_dec_deg),
            (row.Group, "satellite", row.satellite_objid, sat.RA, sat.Dec),
        ])
    if len(points) != 6 or len({p[2] for p in points}) != 6:
        raise ValueError("The frozen three candidates and their satellites must have six distinct IDs")
    return points


def query(service, points):
    if service == "desi_dr1":
        select = ("SELECT targetid AS spectrum_id, mean_fiber_ra AS ra, mean_fiber_dec AS dec, z, zerr, "
                "zwarn, deltachi2, coadd_fiberstatus FROM desi_dr1.zpix WHERE zcat_primary = 't' "
                "AND spectype = 'GALAXY' AND z > 0 AND (z <= 0.0452 OR z > 0.0969) AND ")
        return " UNION ALL ".join(select + f"'t' = q3c_radial_query(mean_fiber_ra, mean_fiber_dec, "
                                  f"{ra:.8f}, {dec:.8f}, 0.00083333333333)" for _, _, _, ra, dec in points)
    cones = []
    for _, _, _, ra, dec in points:
        width = 3.01 / 3600 / math.cos(math.radians(dec))
        height = 3.01 / 3600
        cones.append(f"(ra BETWEEN {ra-width:.8f} AND {ra+width:.8f} AND "
                     f"dec BETWEEN {dec-height:.8f} AND {dec+height:.8f} AND "
                     f"dbo.fDistanceArcMinEq(ra, dec, {ra:.8f}, {dec:.8f}) < 0.05)")
    archive = "SpecObjAll"
    if service == "sdss_dr19_boss":
        archive = ("(SELECT specobjid, CASE WHEN fiber_ra BETWEEN 0 AND 360 THEN fiber_ra ELSE racat END AS ra, "
                   "CASE WHEN fiber_dec BETWEEN -90 AND 90 THEN fiber_dec ELSE deccat END AS dec, "
                   "z, z_err AS zErr, zwarning, class FROM spAll) AS boss")
    return ("SELECT specObjID AS spectrum_id, ra, dec, z, zErr, zWarning, class "
            f"FROM {archive} WHERE " + " OR ".join(cones))


def fetch(service):
    points = pointings()
    sql = query(service, points)
    if service == "desi_dr1":
        params = {"sql": sql, "ofmt": "csv", "async": "False", "drop": "False", "out": ""}
    else:
        params = {"format": "csv", "cmd": sql}
    encoded = urllib.parse.urlencode(params)
    request = urllib.request.Request(SERVICES[service] + "?" + encoded)
    if service == "desi_dr1":
        # Standard public-access credential from NOIRLab's astro-datalab client.
        request.add_header("X-DL-AuthToken", "anonymous.0.0.anon_access")
    try:
        with urllib.request.urlopen(request, timeout=90) as response:
            raw = response.read().decode("utf-8-sig")
    except urllib.error.HTTPError as error:
        raise RuntimeError(f"{service}: HTTP {error.code}, {error.read().decode(errors='replace')[:1000]}") from error
    lines = [line for line in raw.splitlines() if not line.startswith("#Table")]
    reader = csv.DictReader(io.StringIO("\n".join(lines)))
    header = {v.lower() for v in (reader.fieldnames or [])}
    if not {"spectrum_id", "ra", "dec", "z"} <= header:
        raise ValueError(f"{service} returned an unexpected response: {raw[:500]}")
    rows = list(reader)
    if len(rows) >= 500 or any(None in r for r in rows):
        raise ValueError(f"Incomplete or malformed result from {service}")
    payload = {"service": SERVICES[service], "retrieved_utc": datetime.now(timezone.utc).isoformat(),
               "pointings": points, "query": sql, "response_csv": raw}
    write_text_atomic(paths.P30_ARCHIVE / f"{service}.json", json.dumps(payload, indent=2) + "\n")
    print(f"{service}: {len(rows)} rows returned across the candidate and control pointings")


def pointing_report():
    """Rebuild the observing list from frozen responses, retaining the control checks."""
    points = pointings()
    candidates = pd.read_csv(paths.P30_FOLLOWUP, dtype={"candidate_objid": str}).set_index("candidate_objid")
    spectra = {}
    for service in SERVICES:
        payload = json.loads((paths.P30_ARCHIVE / f"{service}.json").read_text())
        if payload["pointings"] != [list(p) for p in points]:
            raise ValueError(f"{service}: archived pointings differ from the frozen target list")
        table = pd.read_csv(io.StringIO(payload["response_csv"]), comment="#", dtype={"spectrum_id": str})
        table.columns = table.columns.str.lower()
        if service == "desi_dr1":
            if table.z.between(0.0452, 0.0969, inclusive="right").any():
                raise ValueError("Unexpected DESI redshift in the reserved shell")
            good = table.zwarn.eq(0) & table.deltachi2.gt(40) & table.coadd_fiberstatus.eq(0)
        else:
            good = table.zwarning.eq(0) & table["class"].eq("GALAXY")
        spectra[service] = table.loc[good].drop_duplicates("spectrum_id")

    controls = {group: sky(ra, dec) for group, role, _, ra, dec in points if role == "satellite"}
    rows = []
    for group, role, objid, ra, dec in points:
        if role != "candidate":
            continue
        candidate, satellite = sky(ra, dec), controls[group]
        source = candidates.loc[objid]
        dz = 300 * (1 + source.satellite_zhel) / C_KMS
        record = dict(lim_host=group, candidate_objid=objid, ra_deg=ra, dec_deg=dec,
                      r0_mag=source.candidate_r0, satellite_zhel=source.satellite_zhel,
                      separation_arcsec=satellite.separation(candidate).arcsec.item(),
                      pa_from_satellite_deg=satellite.position_angle(candidate).deg.item(),
                      slow_zhel_min=source.satellite_zhel - dz, slow_zhel_max=source.satellite_zhel + dz,
                      p30_shift_pp=source.all_shift_pp)
        for service, table in spectra.items():
            fibre = sky(table.ra, table.dec)
            on_target = candidate.separation(fibre).arcsec < 3
            on_control = satellite.separation(fibre).arcsec < 3
            dv = abs(velocity_offset_kms(table.z, source.satellite_zhel))
            record[f"{service}_candidate_spectra"] = int(on_target.sum())
            record[f"{service}_control_spectra"] = int((on_control & (dv <= 300)).sum())
        rows.append(record)
    report = pd.DataFrame(rows)
    write_text_atomic(paths.P30_POINTINGS, report.to_csv(index=False, float_format="%.8f"))
    print(report.to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report-only", action="store_true", help="Build pointings from the archived replies offline")
    parser.add_argument("services", nargs="*", metavar="SERVICE")
    args = parser.parse_args()
    if args.report_only:
        pointing_report()
        raise SystemExit(0)
    selected = args.services or list(SERVICES)
    if set(selected) - SERVICES.keys():
        parser.error(f"Choose from {', '.join(SERVICES)}")
    with ThreadPoolExecutor(max_workers=3) as pool:
        futures = {name: pool.submit(fetch, name) for name in selected}
        errors = []
        for name, result in futures.items():
            try:
                result.result()
            except Exception as error:
                errors.append(f"{name}: {error}")
        if errors:
            raise SystemExit("\n".join(errors))
