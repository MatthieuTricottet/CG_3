"""Tour 2 (Gemini, 30 novembre 2026) : récupération Legacy Surveys DR9 Tractor + densité ciel FASHI DR1.

1. NOIRLab Data Lab TAP (ls_dr9.tractor) : formes simultanément déblendées
   (type, shape_r, shape_e1, shape_e2, sersic, fracflux_r) et flux unWISE forcés
   (flux_w1, flux_w2, flux_w3, flux_ivar_w2, flux_ivar_w3, fracflux_w3)
   pour tous les CG4 (62), les 16 splits et tous les Control4C avec R_ij <= 219 kpc (240 groupes).
2. VizieR Harvard CfA (FASHI) : nombre de sources FASHI DR1 dans l'anneau 0,2°–2,0° autour
   de chaque quartet à δ >= 30° (mesure directe de l'homogénéité de la couverture ciel DR1).

Usage : /opt/homebrew/bin/python3 gemini_tests/fetch_tour2_tractor_fashi.py
"""

from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import math
import subprocess
import tempfile
import time
import urllib.parse
import urllib.request
from pathlib import Path

from cg3 import paths

BASE = Path(__file__).resolve().parent
OUT = paths.WP0_FETCHED
OUT.mkdir(exist_ok=True)

DATALAB_TAP = "https://datalab.noirlab.edu/tap/sync"
VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    s = math.sin((d2 - d1) / 2.0) ** 2 + math.cos(d1) * math.cos(d2) * math.sin((r2 - r1) / 2.0) ** 2
    return 2.0 * math.asin(min(1.0, math.sqrt(max(0.0, s)))) * 206264.806


def fetch_tractor_batch(batch_id, chunk):
    clauses = []
    for oid, ra, dec in chunk:
        dra = 0.0012 / max(0.2, math.cos(math.radians(dec)))
        ddec = 0.0012
        clauses.append(f"(ra BETWEEN {ra - dra:.6f} AND {ra + dra:.6f} AND dec BETWEEN {dec - ddec:.6f} AND {dec + ddec:.6f})")
    sql = (
        "SELECT ra, dec, type, shape_r, shape_e1, shape_e2, sersic, "
        "flux_r, fracflux_r, flux_w1, flux_w2, flux_w3, flux_ivar_w2, flux_ivar_w3, fracflux_w3, maskbits "
        "FROM ls_dr9.tractor WHERE " + " OR ".join(clauses)
    )
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": sql}).encode()
    for attempt in range(3):
        try:
            req = urllib.request.Request(DATALAB_TAP, data=data)
            with urllib.request.urlopen(req, timeout=60) as r:
                txt = r.read().decode("utf-8", errors="replace")
            rows = list(csv.DictReader(txt.splitlines()))
            break
        except Exception as e:
            if attempt == 2:
                print(f"  [WARN] batch {batch_id} failed: {e}", flush=True)
                return []
            time.sleep(2.0 * (attempt + 1))

    # Apparier chaque cible à la source Tractor la plus proche (ou la plus brillante dans 3" si multiple)
    matched = []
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
        # Si plusieurs sources < 3", préférer celle < 1.5" la plus brillante (évite un fragment de bord)
        inner = [c for c in cands if c[0] <= 1.5]
        best = min(inner, key=lambda x: x[1]) if inner else min(cands, key=lambda x: x[0])
        out_rec = dict(best[2])
        out_rec["objid"] = oid
        out_rec["sep_arcsec"] = f"{best[0]:.3f}"
        matched.append(out_rec)
    print(f"  Tractor batch {batch_id:2d}: {len(matched)}/{len(chunk)} appariées ({len(rows)} brutes)", flush=True)
    return matched


def fetch_fashi_sky_density(quarts_rows, out_path):
    """Compte les sources FASHI DR1 dans l'anneau 0,2°–2,0° autour de chaque quartet δ >= 28°."""
    targets = []
    for r in quarts_rows:
        dec = float(r["Dec_c"])
        rij = float(r["rij"])
        if dec >= 28.0 and (r["sample"] in ("CG4", "CG4_Split") or rij <= 219.0):
            targets.append((r["quartet_uid"], f"{float(r['RA_c']):.6f} {dec:+.6f}"))
    print(f"\n[2/2] Densité ciel FASHI DR1 (anneau 0,2°–2,0°) pour {len(targets)} quartets δ >= 28° ...", flush=True)

    counts = {ck: [0, 0] for _, ck in targets}  # [n_0.2_2.0, n_0.2_1.0]
    for start in range(0, len(targets), 40):
        chunk = targets[start : start + 40]
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as tf:
            for _, ck in chunk:
                tf.write(ck + "\n")
            tname = tf.name
        cmd = [
            "curl", "-sS", "--max-time", "90",
            "-F", "-source=FASHI",
            "-F", "-c.r=2",
            "-F", "-c.u=deg",
            "-F", "-out=_r,FASHI",
            "-F", "-out.add=_1",
            "-F", "-out.max=unlimited",
            "-F", "-oc.form=dec",
            "-F", f"-c=@{tname}",
            VIZIER_URL,
        ]
        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        Path(tname).unlink(missing_ok=True)
        lines = res.stdout.splitlines()
        i = 0
        while i < len(lines):
            if lines[i].startswith("_1\t"):
                i += 3
                while i < len(lines) and lines[i] and not lines[i].startswith("#") and not lines[i].startswith("_1\t"):
                    parts = [v.strip() for v in lines[i].split("\t")]
                    if len(parts) >= 2 and parts[0] in counts:
                        try:
                            rdeg = float(parts[1])  # _r est déjà en degrés avec -c.u=deg
                            if 0.2 <= rdeg <= 2.0:
                                counts[parts[0]][0] += 1
                            if 0.2 <= rdeg <= 1.0:
                                counts[parts[0]][1] += 1
                        except ValueError:
                            pass
                    i += 1
            else:
                i += 1
        print(f"  FASHI anneau: {min(start + 40, len(targets))}/{len(targets)}", flush=True)

    with open(out_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["quartet_uid", "fashi_n_ring_2deg", "fashi_n_ring_1deg"])
        for quid, ck in targets:
            w.writerow([quid, counts[ck][0], counts[ck][1]])
    print(f"-> Écrit {out_path.name} ({len(targets)} quartets)", flush=True)


def main():
    with open(paths.WP0_GALAXIES_MASTER) as f:
        gals = list(csv.DictReader(f))
    with open(paths.WP0_QUARTETS_MASTER) as f:
        quarts = list(csv.DictReader(f))

    # Sélectionner tous les CG4 (62), les 16 splits, et tous les Control4C <= 219 kpc
    uniq = {}
    for r in gals:
        rij = float(r["rij"])
        if r["sample"] in ("CG4", "CG4_Split") or rij <= 219.0:
            oid = r["objid"]
            if oid not in uniq:
                uniq[oid] = (oid, float(r["RA"]), float(r["Dec"]))
    targets = list(uniq.values())
    print(f"[1/2] Legacy Surveys DR9 Tractor pour {len(targets)} galaxies uniques (CG4 + splits + 4C <= 219 kpc) ...", flush=True)

    tractor_out = OUT / "ls_dr9_tractor.csv"
    if not tractor_out.exists() or tractor_out.stat().st_size < 1000:
        batches = [(i, targets[i * 50 : (i + 1) * 50]) for i in range((len(targets) + 49) // 50)]
        all_matched = []
        with ThreadPoolExecutor(max_workers=3) as ex:
            futs = [ex.submit(fetch_tractor_batch, bid, ch) for bid, ch in batches]
            for fut in as_completed(futs):
                all_matched.extend(fut.result())
        if all_matched:
            cols = ["objid", "sep_arcsec", "ra", "dec", "type", "shape_r", "shape_e1", "shape_e2", "sersic",
                    "flux_r", "fracflux_r", "flux_w1", "flux_w2", "flux_w3", "flux_ivar_w2", "flux_ivar_w3", "fracflux_w3", "maskbits"]
            with open(tractor_out, "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
                w.writeheader()
                w.writerows(all_matched)
            print(f"-> Écrit {tractor_out.name} ({len(all_matched)}/{len(targets)} galaxies)", flush=True)
    else:
        print("  ls_dr9_tractor.csv déjà présent.", flush=True)

    fetch_fashi_sky_density(quarts, OUT / "fashi_sky_density.csv")


if __name__ == "__main__":
    main()
