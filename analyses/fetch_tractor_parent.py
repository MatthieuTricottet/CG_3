"""Fetch and freeze Legacy Surveys DR9 Tractor shapes for all 2,292 SDSS parent satellites (R-2026-09).

Queries NOIRLab Data Lab TAP (`ls_dr9.tractor`) strictly for the frozen SDSS parent
satellites (0.005 <= z_BGG <= 0.0452; no DESI z > 0.0452 galaxies are queried).
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from datetime import date
import hashlib
import json
import math
import time
import urllib.parse
import urllib.request

import pandas as pd

from cg3 import paths
from cg3.latex_values import write_text_atomic

DATALAB_TAP = "https://datalab.noirlab.edu/tap/sync"
COLUMNS = [
    "objid", "sep_arcsec", "ra", "dec", "type", "shape_r", "shape_e1", "shape_e2",
    "sersic", "flux_r", "fracflux_r", "flux_w1", "flux_w2", "flux_w3",
    "flux_ivar_w2", "flux_ivar_w3", "fracflux_w3", "maskbits",
]


def ang_sep_arcsec(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    s = math.sin((d2 - d1) / 2.0) ** 2 + math.cos(d1) * math.cos(d2) * math.sin((r2 - r1) / 2.0) ** 2
    return 2.0 * math.asin(min(1.0, math.sqrt(max(0.0, s)))) * 206264.806


def fetch_batch(batch_id: int, chunk: list[tuple[str, float, float]]) -> list[dict[str, str]]:
    clauses = []
    for _, ra, dec in chunk:
        dra = 0.0012 / max(0.2, math.cos(math.radians(dec)))
        ddec = 0.0012
        clauses.append(
            f"(ra BETWEEN {ra - dra:.6f} AND {ra + dra:.6f} AND dec BETWEEN {dec - ddec:.6f} AND {dec + ddec:.6f})"
        )
    sql = (
        "SELECT ra, dec, type, shape_r, shape_e1, shape_e2, sersic, "
        "flux_r, fracflux_r, flux_w1, flux_w2, flux_w3, flux_ivar_w2, flux_ivar_w3, fracflux_w3, maskbits "
        "FROM ls_dr9.tractor WHERE " + " OR ".join(clauses)
    )
    payload = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": sql}).encode()
    rows: list[dict[str, str]] = []
    for attempt in range(4):
        try:
            req = urllib.request.Request(DATALAB_TAP, data=payload)
            with urllib.request.urlopen(req, timeout=75) as stream:
                txt = stream.read().decode("utf-8", errors="replace")
            rows = list(csv.DictReader(txt.splitlines()))
            break
        except Exception as exc:
            if attempt == 3:
                raise RuntimeError(f"Tractor batch {batch_id} failed after 4 attempts: {exc}") from exc
            time.sleep(2.0 * (attempt + 1))

    matched: list[dict[str, str]] = []
    for oid, ra, dec in chunk:
        cands = []
        for rec in rows:
            try:
                r_ra, r_dec = float(rec["ra"]), float(rec["dec"])
            except Exception:
                continue
            sep = ang_sep_arcsec(ra, dec, r_ra, r_dec)
            if sep <= 3.0:
                flux_r = float(rec["flux_r"]) if rec["flux_r"] else -1e9
                cands.append((sep, -flux_r, rec))
        if not cands:
            continue
        inner = [c for c in cands if c[0] <= 1.5]
        best = min(inner, key=lambda x: x[1]) if inner else min(cands, key=lambda x: x[0])
        out_rec = {k: best[2].get(k, "") for k in COLUMNS if k not in ("objid", "sep_arcsec")}
        out_rec["objid"] = oid
        out_rec["sep_arcsec"] = f"{best[0]:.3f}"
        matched.append(out_rec)
    return matched


def main() -> None:
    paths.STRUCTURE_INPUTS.mkdir(parents=True, exist_ok=True)
    sats = pd.read_csv(paths.PARENT_SATELLITES, dtype={"objid": str}, usecols=["objid", "RA", "Dec", "z"])
    if sats["z"].max() > 0.06:
        raise ValueError("Unexpected redshift > 0.06 in SDSS parent satellites")
    uniq = sats.drop_duplicates("objid").sort_values("objid")

    # Reuse already-fetched WP0 DR9 Tractor rows when present, and query only missing SDSS parent satellites.
    existing: dict[str, dict[str, str]] = {}
    wp0_tractor = paths.WP0_FETCHED / "ls_dr9_tractor.csv"
    if wp0_tractor.exists():
        with wp0_tractor.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                existing[str(row["objid"])] = {k: row.get(k, "") for k in COLUMNS}

    to_fetch = [
        (r.objid, float(r.RA), float(r.Dec))
        for r in uniq.itertuples(index=False)
        if r.objid not in existing
    ]
    print(f"Parent satellites: {len(uniq)} unique ({len(uniq) - len(to_fetch)} cached in WP0, {len(to_fetch)} to fetch)")

    fetched_rows: list[dict[str, str]] = []
    if to_fetch:
        batches = [(i, to_fetch[i * 50 : (i + 1) * 50]) for i in range((len(to_fetch) + 49) // 50)]
        with ThreadPoolExecutor(max_workers=4) as pool:
            futs = [pool.submit(fetch_batch, bid, ch) for bid, ch in batches]
            for fut in as_completed(futs):
                fetched_rows.extend(fut.result())

    combined = {oid: existing[oid] for oid in uniq.objid if oid in existing}
    for row in fetched_rows:
        combined[row["objid"]] = row

    ordered = [combined[oid] for oid in uniq.objid if oid in combined]
    out_frame = pd.DataFrame(ordered, columns=COLUMNS)
    csv_text = out_frame.to_csv(index=False)
    write_text_atomic(paths.TRACTOR_PARENT, csv_text)
    sha256 = hashlib.sha256(csv_text.encode("utf-8")).hexdigest()
    meta = {
        "fetched_date": date.today().isoformat(),
        "registry_id": "R-2026-09",
        "tap_url": DATALAB_TAP,
        "table": "ls_dr9.tractor",
        "n_targets": int(len(uniq)),
        "n_reused_wp0": int(len(uniq) - len(to_fetch)),
        "n_newly_fetched": int(len(fetched_rows)),
        "n_matched_total": int(len(ordered)),
        "sha256": sha256,
    }
    write_text_atomic(paths.STRUCTURE_INPUTS / "sources.json", json.dumps(meta, indent=2, sort_keys=True) + "\n")
    print(f"Wrote {paths.TRACTOR_PARENT.name}: {len(ordered)}/{len(uniq)} matched, sha256={sha256[:12]}...")


if __name__ == "__main__":
    main()
