"""Fetch the positional matches of R-2026-07 (DS18 rescue and Nair & Abraham 2010).

For every distinct galaxy of the four frozen Paper II samples (CG4, Control4C,
Control4B, RG4), query VizieR (CfA mirror) for all entries within 3 arcsec of
its SDSS position in

* Meert et al. (2015), J/MNRAS/446/3943/catalog: the parent sample of DS18,
  with the SDSS DR7 objID and the galnum used as the M15 key of DS18;
* Nair & Abraham (2010), J/ApJS/186/427/table2: visual T-types of bright
  (g < 16) DR4 galaxies, the training set of the DS18 E/S0 separation.

Only public SDSS positions are sent. The extracts, the request parameters and
their SHA-256 are written to data/external/morphology_match/.
Run from CG_3: python -m cg3 --include-data --only claude_fetch_morphology_matches
"""

import hashlib
import json
import subprocess
import tempfile
import time
from datetime import date
from pathlib import Path

import pandas as pd

from cg3 import paths
from cg3.latex_values import write_text_atomic

VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
RADIUS_ARCSEC = 3.0
CHUNK = 250
SAMPLES = ("CG4", "Control4C", "Control4B", "RG4")
CATALOGUES = {
    paths.MEERT_CONES: ("J/MNRAS/446/3943/catalog", "ID,objID,_RA,_DE"),
    paths.NAIR_CONES: ("J/ApJS/186/427/table2", "SDSS,TT,g'mag,r'mag,zs,_RA,_DE"),
}


def distinct_galaxies():
    """Distinct objid with their SDSS position, from the four Paper II galaxy tables."""
    frames = [pd.read_csv(paths.PAPER2_DATA / f"{s}_Gals.csv", dtype={"objid": str},
                          usecols=["objid", "RA", "Dec"]) for s in SAMPLES]
    gals = pd.concat(frames).drop_duplicates("objid")
    frozen = set(pd.read_csv(paths.FROZEN_GALAXY_LABELS, dtype={"objid": str}, usecols=["objid"]).objid)
    if not frozen <= set(gals.objid):
        raise ValueError("Some frozen galaxies lack a position in the Paper II tables")
    # The CG4 table also lists the 16 splits, which the frozen labels leave out.
    gals = gals.loc[gals.objid.isin(frozen)].sort_values("objid").reset_index(drop=True)
    gals["target"] = [f"{ra:.9f} {dec:+.9f}" for ra, dec in zip(gals.RA, gals.Dec)]
    if not gals.target.is_unique:
        raise ValueError("Two galaxies share the same formatted position")
    return gals


def parse_blocks(text):
    """Parse VizieR multi-target TSV (one header block per target with matches)."""
    rows, header, lines, i = [], None, text.splitlines(), 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("_1\t"):
            header = [h.strip() for h in line.split("\t")]
            i += 3  # header, units, dashes
            while i < len(lines) and lines[i].strip() and not lines[i].startswith("#"):
                values = [v.strip() for v in lines[i].split("\t")]
                if len(values) != len(header):
                    raise ValueError(f"Malformed VizieR row: {lines[i]!r}")
                rows.append(values)
                i += 1
        else:
            i += 1
    return header, rows


def cone_query(source, columns, targets):
    header, records = None, []
    for start in range(0, len(targets), CHUNK):
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as handle:
            handle.write("\n".join(targets[start:start + CHUNK]) + "\n")
            name = handle.name
        command = ["curl", "-sS", "--fail", "--max-time", "120",
                   "--form-string", f"-source={source}", "--form-string", f"-c.rs={RADIUS_ARCSEC}",
                   "--form-string", f"-out={columns}", "--form-string", "-out.add=_r,_1",
                   "--form-string", "-out.max=unlimited", "--form-string", "-oc.form=dec",
                   "-F", f"-c=@{name}", VIZIER]
        result = subprocess.run(command, capture_output=True, text=True, check=False)
        Path(name).unlink(missing_ok=True)
        if result.returncode != 0:
            raise RuntimeError(f"{source} chunk {start}: curl failed: {result.stderr[:200]}")
        block_header, rows = parse_blocks(result.stdout)
        if block_header is not None:
            if header is not None and block_header != header:
                raise ValueError("VizieR header changed between chunks")
            header = block_header
        records.extend(rows)
        print(f"  {source}: {min(start + CHUNK, len(targets))}/{len(targets)} targets, "
              f"{len(records)} rows", flush=True)
        time.sleep(0.3)
    return pd.DataFrame(records, columns=header)


def main():
    gals = distinct_galaxies()
    key = gals.set_index("target").objid
    sources = {"date": date.today().isoformat(), "service": VIZIER, "radius_arcsec": RADIUS_ARCSEC,
               "n_targets": len(gals), "files": {}}
    for out, (source, columns) in CATALOGUES.items():
        table = cone_query(source, columns, list(gals.target))
        unknown = ~table["_1"].isin(key.index)
        if unknown.any():
            raise ValueError(f"{source}: {unknown.sum()} rows echo an unknown target")
        table.insert(0, "objid", table["_1"].map(key))
        table = table.drop(columns="_1").rename(columns={"_r": "sep_arcsec"})
        text = table.to_csv(sep="\t", index=False)
        write_text_atomic(out, text)
        sources["files"][out.name] = {"source": source, "columns": columns, "rows": len(table),
                                      "galaxies_matched": int(table.objid.nunique()),
                                      "sha256": hashlib.sha256(text.encode()).hexdigest()}
        print(f"{out.name}: {len(table)} rows for {table.objid.nunique()} galaxies")
    write_text_atomic(paths.MORPHOLOGY_MATCH / "sources.json", json.dumps(sources, indent=2) + "\n")


if __name__ == "__main__":
    main()
