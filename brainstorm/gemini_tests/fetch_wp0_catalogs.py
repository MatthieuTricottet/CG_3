"""Rapatriement des catalogues externes WP0 via VizieR Harvard CfA et SDSS SkyServer.

Exécution avec /opt/homebrew/bin/python3 (OpenSSL 3, stdlib uniquement — aucune dépendance externe).
Lit les tables générées par prepare_crossmatch_wp0.py :
  - gemini_tests/wp0_galaxies_master.csv  (3 124 galaxies : 62 CG4 + 16 splits + 703 Control4C)
  - gemini_tests/wp0_quartets_master.csv  (781 quartets)

Écrit dans gemini_tests/wp0_fetched/ :
  1. simard_t1_BT.tsv        (J/ApJS/196/11/table1 : (B/T)r, (B/T)g, Re, e, Rd, i, PpS)
  2. gz_desi.tsv             (J/MNRAS/526/4768 : SFSM, SFFDF, BSD..BSNo, RR..RCS, MNo, MMiD, MMaD, MM)
  3. allwise.tsv             (II/328/allwise : W1, W2, W3, W4, erreurs, ccf, ex)
  4. alfalfa_quartets.tsv    (J/ApJ/861/49/table2 : détections H I dans 240" des quartets)
  5. fashi_quartets.tsv      (FASHI VizieR : détections H I dans 240" des quartets)
  6. sdss_photo_shape.csv    (PhotoObjAll : deVAB_r, expAB_r, fracDeV_r, petroR90_r, petroR50_r)
  7. sdss_galspecindx.csv    (galSpecIndx : lick_mgb, lick_fe5270, lick_fe5335, d4000_n, lick_hd_a)
  8. sdss_manga_match.csv    (mangaDrpAll : recouvrement exact MaNGA)
"""

import csv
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

VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
SDSS_SQL = "https://skyserver.sdss.org/dr16/SkyServerWS/SearchTools/SqlSearch"


def read_csv_rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def vizier_batch_query(source, coords_list, radius_arcsec, out_path, chunk_size=250):
    """Envoie des lots de coordonnées à VizieR CfA via curl multipart et fusionne les TSV."""
    all_header = None
    records = []
    n = len(coords_list)
    for start in range(0, n, chunk_size):
        chunk = coords_list[start : start + chunk_size]
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as tf:
            for c in chunk:
                tf.write(c + "\n")
            tname = tf.name
        cmd = [
            "curl", "-sS", "--max-time", "90",
            "-F", f"-source={source}",
            "-F", f"-c.r={radius_arcsec}",
            "-F", "-c.u=arcsec",
            "-F", "-out.add=_r,_1",
            "-F", "-out.max=unlimited",
            "-F", "-oc.form=dec",
            "-F", f"-c=@{tname}",
            VIZIER_URL,
        ]
        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        Path(tname).unlink(missing_ok=True)
        if res.returncode != 0:
            print(f"  [WARN] {source} chunk {start}: curl rc={res.returncode} {res.stderr[:120]}")
            continue
        # Parse TSV blocks (VizieR repeats header per input target!)
        lines = res.stdout.splitlines()
        i = 0
        while i < len(lines):
            line = lines[i]
            if not line or line.startswith("#"):
                i += 1
                continue
            if line.startswith("_1\t"):
                hdr = [h.strip() for h in line.split("\t")]
                if all_header is None:
                    all_header = hdr
                # Skip units line and dashes line
                i += 3
                while i < len(lines) and lines[i] and not lines[i].startswith("#") and not lines[i].startswith("_1\t"):
                    vals = [v.strip() for v in lines[i].split("\t")]
                    if len(vals) == len(hdr):
                        records.append(vals)
                    i += 1
            else:
                i += 1
        print(f"  {source}: {min(start + chunk_size, n)}/{n} traités ({len(records)} correspondances brutes)", flush=True)
        time.sleep(0.2)

    if all_header is None:
        print(f"  [WARN] Aucune donnée pour {source}")
        return
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(all_header)
        w.writerows(records)
    print(f"-> Écrit {out_path.name} ({len(records)} lignes)", flush=True)


def sdss_sql_batches(id_list, sql_template, out_path, batch_size=250):
    """Interroge SDSS DR16 SkyServer par lots d'IDs."""
    ids = [str(x).strip() for x in id_list if str(x).strip().isdigit()]
    ids = list(dict.fromkeys(ids))
    header = None
    rows = []
    for start in range(0, len(ids), batch_size):
        batch = ",".join(ids[start : start + batch_size])
        sql = sql_template.format(batch=batch)
        url = SDSS_SQL + "?" + urllib.parse.urlencode({"cmd": sql, "format": "csv"})
        for attempt in range(3):
            try:
                with urllib.request.urlopen(url, timeout=45) as r:
                    txt = r.read().decode("utf-8", errors="replace")
                break
            except Exception as e:
                if attempt == 2:
                    print(f"  [WARN] SDSS batch {start}: {e}")
                    txt = ""
                else:
                    time.sleep(1.0)
        lines = [l for l in txt.splitlines() if l and not l.startswith("#")]
        if len(lines) > 1:
            if header is None:
                header = lines[0]
            rows.extend(lines[1:])
        if (start // batch_size) % 4 == 0 or start + batch_size >= len(ids):
            print(f"  {out_path.name}: {min(start + batch_size, len(ids))}/{len(ids)} ({len(rows)} lignes)", flush=True)
    if header:
        with open(out_path, "w") as f:
            f.write(header + "\n")
            for r in rows:
                f.write(r + "\n")
        print(f"-> Écrit {out_path.name} ({len(rows)} lignes)", flush=True)


def fetch_manga_all(out_path):
    """Télécharge la table compacte mangaDrpAll (coordonnées des ~10 000 galaxies MaNGA) pour croisement local."""
    sql = "SELECT plateifu, mangaid, objra, objdec, nsa_z, nsa_elpetro_mass FROM mangaDrpAll"
    url = SDSS_SQL + "?" + urllib.parse.urlencode({"cmd": sql, "format": "csv"})
    with urllib.request.urlopen(url, timeout=60) as r:
        txt = r.read().decode("utf-8", errors="replace")
    lines = [l for l in txt.splitlines() if l and not l.startswith("#")]
    with open(out_path, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"-> Écrit {out_path.name} ({len(lines) - 1} galaxies MaNGA)", flush=True)


def fetch_irsa_allwise(gals_rows, out_path):
    """Croisement AllWISE en un seul appel sur Caltech IRSA TAP (allwise_p3as_psd, rayon 3\")."""
    # Générer une VOTable minimale (gid, ra_deg, dec_deg) sans mots réservés SQL
    uniq = {}
    for r in gals_rows:
        oid = r["objid"]
        if oid not in uniq:
            uniq[oid] = (float(r["RA"]), float(r["Dec"]))
    with tempfile.NamedTemporaryFile("w", suffix=".xml", delete=False) as tf:
        tf.write('<?xml version="1.0" encoding="UTF-8"?>\n')
        tf.write('<VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">\n<RESOURCE><TABLE>\n')
        tf.write('<FIELD name="gid" datatype="char" arraysize="*"/>\n')
        tf.write('<FIELD name="ra" datatype="double"/>\n')
        tf.write('<FIELD name="dec" datatype="double"/>\n')
        tf.write('<DATA><TABLEDATA>\n')
        for oid, (ra, dec) in uniq.items():
            tf.write(f'<TR><TD>{oid}</TD><TD>{ra:.6f}</TD><TD>{dec:.6f}</TD></TR>\n')
        tf.write('</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>\n')
        tname = tf.name
    query = (
        "SELECT t.gid AS objid, t.ra AS in_ra, t.dec AS in_dec, w.ra, w.dec, w.designation, "
        "w.w1mpro, w.w1sigmpro, w.w1snr, w.w2mpro, w.w2sigmpro, w.w2snr, "
        "w.w3mpro, w.w3sigmpro, w.w3snr, w.w4mpro, w.w4snr, "
        "w.cc_flags, w.ext_flg, w.w1gmag, w.w2gmag, w.w3gmag "
        "FROM allwise_p3as_psd w, TAP_UPLOAD.t t "
        "WHERE CONTAINS(POINT('J2000',w.ra,w.dec),CIRCLE('J2000',t.ra,t.dec,0.000833333))=1"
    )
    cmd = [
        "curl", "-sS", "--max-time", "120",
        "-F", "REQUEST=doQuery",
        "-F", "LANG=ADQL",
        "-F", "FORMAT=csv",
        "-F", "UPLOAD=t,param:u",
        "-F", f"u=@{tname}",
        "-F", f"QUERY={query}",
        "-o", str(out_path),
        "https://irsa.ipac.caltech.edu/TAP/sync",
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    Path(tname).unlink(missing_ok=True)
    if res.returncode != 0:
        print(f"  [WARN] IRSA AllWISE rc={res.returncode} {res.stderr[:200]}", flush=True)
        return
    with open(out_path) as f:
        lines = f.readlines()
    print(f"-> Écrit {out_path.name} ({max(0, len(lines) - 1)} lignes ; en-tête: {lines[0].strip()[:80] if lines else 'VIDE'})", flush=True)


def main():
    gals = read_csv_rows(paths.WP0_GALAXIES_MASTER)
    quarts = read_csv_rows(paths.WP0_QUARTETS_MASTER)

    # Coordonnées uniques des galaxies (format exact conservé dans _1)
    uniq_gal = {}
    for r in gals:
        oid = r["objid"]
        if oid not in uniq_gal:
            ra, dec = float(r["RA"]), float(r["Dec"])
            uniq_gal[oid] = f"{ra:.6f} {dec:+.6f}"
    gal_coords = list(uniq_gal.values())
    with open(OUT / "gal_coord_key.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["objid", "coord_key"])
        for oid, ck in uniq_gal.items():
            w.writerow([oid, ck])

    q_coords = []
    with open(OUT / "quartet_coord_key.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["quartet_uid", "coord_key"])
        for r in quarts:
            ra, dec = float(r["RA_c"]), float(r["Dec_c"])
            ck = f"{ra:.6f} {dec:+.6f}"
            q_coords.append(ck)
            w.writerow([r["quartet_uid"], ck])

    print(f"Cibles : {len(gal_coords)} galaxies uniques, {len(q_coords)} quartets.", flush=True)

    # 1. Simard et al. 2011 Table 1 (B/T, inclinaison i, Rd, Re, e, PpS)
    if not (OUT / "simard_t1_BT.tsv").exists() or (OUT / "simard_t1_BT.tsv").stat().st_size == 0:
        print("\n[1/7] Simard+2011 Table 1 (B/T) ...", flush=True)
        vizier_batch_query("J/ApJS/196/11/table1", gal_coords, radius_arcsec=2.5, out_path=OUT / "simard_t1_BT.tsv", chunk_size=250)
    else:
        print("\n[1/7] Simard+2011 Table 1 déjà présent.", flush=True)

    # 2. Galaxy Zoo DESI (Walmsley+2023 : perturbations, fusions, bulbe, rondeur)
    if not (OUT / "gz_desi.tsv").exists() or (OUT / "gz_desi.tsv").stat().st_size == 0:
        print("\n[2/7] Galaxy Zoo DESI (J/MNRAS/526/4768) ...", flush=True)
        vizier_batch_query("J/MNRAS/526/4768", gal_coords, radius_arcsec=3.0, out_path=OUT / "gz_desi.tsv", chunk_size=250)
    else:
        print("\n[2/7] Galaxy Zoo DESI déjà présent.", flush=True)

    # 3. AllWISE en un seul appel sur Caltech IRSA TAP (allwise_p3as_psd)
    if not (OUT / "irsa_allwise.csv").exists() or (OUT / "irsa_allwise.csv").stat().st_size < 1000:
        print("\n[3/7] AllWISE via Caltech IRSA TAP (allwise_p3as_psd) ...", flush=True)
        fetch_irsa_allwise(gals, OUT / "irsa_allwise.csv")
    else:
        print("\n[3/7] AllWISE déjà présent.", flush=True)

    # 4. ALFALFA alpha.100 au niveau quartet (rayon 240" pour couvrir tout le faisceau + θ_G)
    if not (OUT / "alfalfa_quartets.tsv").exists() or (OUT / "alfalfa_quartets.tsv").stat().st_size == 0:
        print("\n[4/7] ALFALFA alpha.100 (J/ApJ/861/49/table2) ...", flush=True)
        vizier_batch_query("J/ApJ/861/49/table2", q_coords, radius_arcsec=240.0, out_path=OUT / "alfalfa_quartets.tsv", chunk_size=150)

    # 5. FASHI VizieR au niveau quartet (rayon 240")
    if not (OUT / "fashi_quartets.tsv").exists() or (OUT / "fashi_quartets.tsv").stat().st_size == 0:
        print("\n[5/7] FASHI (VizieR) ...", flush=True)
        vizier_batch_query("FASHI", q_coords, radius_arcsec=240.0, out_path=OUT / "fashi_quartets.tsv", chunk_size=150)

    # 6. SDSS PhotoObjAll (deVAB_r, expAB_r, fracDeV_r, petroR90_r, petroR50_r) + galSpecIndx (Mgb, Fe5270, Fe5335)
    print("\n[6/7] SDSS DR16 PhotoObjAll & galSpecIndx ...", flush=True)
    if not (OUT / "sdss_photo_shape.csv").exists() or (OUT / "sdss_photo_shape.csv").stat().st_size == 0:
        sdss_sql_batches(
            [r["objid"] for r in gals],
            "SELECT CAST(objid AS VARCHAR(30)) AS objid, deVAB_r, expAB_r, fracDeV_r, petroR90_r, petroR50_r, lnLDeV_r, lnLExp_r FROM PhotoObjAll WHERE objid IN ({batch})",
            OUT / "sdss_photo_shape.csv",
        )
    if not (OUT / "sdss_galspecindx.csv").exists() or (OUT / "sdss_galspecindx.csv").stat().st_size == 0:
        sdss_sql_batches(
            [r["specobjid"] for r in gals],
            "SELECT CAST(specObjID AS VARCHAR(30)) AS specobjid, d4000_n, d4000_n_err, lick_hd_a, lick_hd_a_err, lick_mgb, lick_mgb_err, lick_fe5270, lick_fe5270_err, lick_fe5335, lick_fe5335_err FROM galSpecIndx WHERE specObjID IN ({batch})",
            OUT / "sdss_galspecindx.csv",
        )

    # 7. MaNGA DR16 overlap
    if not (OUT / "sdss_manga_drpall.csv").exists() or (OUT / "sdss_manga_drpall.csv").stat().st_size == 0:
        print("\n[7/7] MaNGA mangaDrpAll ...", flush=True)
        fetch_manga_all(OUT / "sdss_manga_drpall.csv")


if __name__ == "__main__":
    main()
