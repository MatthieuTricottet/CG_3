"""Fetch and freeze the full public ALFALFA alpha.100 and FASHI DR1 HI catalogues for R-2026-08."""

from __future__ import annotations

from datetime import date
import hashlib
import json
from urllib.request import Request, urlopen

from cg3 import paths
from cg3.latex_values import write_text_atomic

SOURCES = {
    "alfalfa_a100.csv": {
        "url": "https://egg.astro.cornell.edu/alfalfa/data/a100files/a100.code12.table2.190808.csv",
        "dest": paths.ALFALFA_FULL,
        "reference": "Haynes et al. (2018), ApJ, 861, 49 (ALFALFA alpha.100, Codes 1 & 2)",
    },
    "fashi_dr1.csv": {
        "url": "https://raw.githubusercontent.com/zcp521/zcp521.github.io/master/img/Table2-FASHI_extragalactic_HI_source_catalog.csv",
        "dest": paths.FASHI_DR1_FULL,
        "reference": "Zhang et al. (2024), SCPMA, 67, 219511 (FASHI DR1 Table 2)",
    },
}


def download_text(url: str, timeout: int = 120) -> bytes:
    req = Request(url, headers={"User-Agent": "cg3-pipeline/1.0"})
    with urlopen(req, timeout=timeout) as stream:
        return stream.read()


def main() -> None:
    paths.HI_CATALOGS.mkdir(parents=True, exist_ok=True)
    meta: dict[str, object] = {
        "fetched_date": date.today().isoformat(),
        "registry_id": "R-2026-08",
        "files": {},
    }
    for name, info in SOURCES.items():
        raw = download_text(info["url"])
        sha256 = hashlib.sha256(raw).hexdigest()
        text = raw.decode("utf-8", errors="replace")
        dest = info["dest"]
        write_text_atomic(dest, text)
        n_lines = text.count("\n")
        meta["files"][name] = {
            "url": info["url"],
            "reference": info["reference"],
            "bytes": len(raw),
            "lines": n_lines,
            "sha256": sha256,
        }
        print(f"Fetched {name}: {len(raw):,} bytes, {n_lines:,} lines, sha256={sha256[:12]}...")
    write_text_atomic(paths.HI_CATALOGS / "sources.json", json.dumps(meta, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
