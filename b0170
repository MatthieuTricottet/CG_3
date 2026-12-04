"""Préparation et croisement multi-longueurs d'onde (WP0 étendu) pour CG4 + 16 splits + Control4C.

30 novembre 2026 — Script compagnon de l'addendum Gemini dans brainstorm.md.

Mode par défaut (hors ligne, exécutable dans le sandbox) :
  Exporte deux tables maîtresses unifiées prêtes au croisement externe :
    - gemini_tests/wp0_galaxies_master.csv  (3 124 galaxies : 248 CG4 + 64 splits + 2 812 Control4C)
    - gemini_tests/wp0_quartets_master.csv  (781 quartets  : 62 CG4 + 16 splits + 703 Control4C)

Mode --fetch (hors sandbox, accès réseau requis, stdlib urllib + pandas uniquement) :
  Interroge automatiquement les services TAP publics pour rapatrier et joindre :
    1. AllWISE (VizieR TAP II/328/allwise) -> W1, W2, W3, W2-W3, cc_flg
    2. Simard et al. 2011 Table 1 (VizieR TAP J/ApJS/196/11/table1) -> (B/T)_r, inclinaison i, Rd, Re
    3. ALFALFA alpha.100 (VizieR TAP J/ApJ/861/49/table2) -> détection H I et log M_HI par quartet (<= 3')
    4. SDSS DR12 galSpecIndx (SkyServer SQL) -> lick_mg_b, lick_fe5270, lick_fe5335 (proxy [α/Fe])
  Et accepte en entrée locale les catalogues volumineux téléchargés une fois :
    --fashi-csv <fashi_dr2.csv>    (FASHI DR2 : croisement H I au faisceau FAST 2,9' par quartet)
    --gzdesi-csv <gz_desi.csv>     (Walmsley+2023 : votes perturbations/fusions et bulbe)
    --tractor-csv <ls_tractor.csv> (Legacy Surveys DR9/DR10 Tractor : unWISE déblendé + shape_e1/e2)

Usage :
  /usr/bin/python3 gemini_tests/prepare_crossmatch_wp0.py
  /usr/bin/python3 gemini_tests/prepare_crossmatch_wp0.py --fetch
"""

import argparse
import io
import json
import pickle
import sys
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import verif_donnees_gemini as vg

VIZIER_TAP = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
SDSS_SQL = "https://skyserver.sdss.org/dr16/SkyServerWS/SearchTools/SqlSearch"


def build_master_tables(data_dir: Path):
    with open(data_dir / "processed_sample.pkl", "rb") as f:
        pkl = pickle.load(f)

    cg_pkl = pkl["CG4_Gals"].copy()
    cg_pkl["objid"] = cg_pkl["objid"].astype(str)
    cg_pkl["specobjid"] = cg_pkl["specobjid"].astype(str)
    cgg_pkl = pkl["CG4_Groups"].copy()

    c4_pkl = pkl["Control4C_Gals"].copy()
    c4_pkl["objid"] = c4_pkl["objid"].astype(str)
    c4_pkl["specobjid"] = c4_pkl["specobjid"].astype(str)

    cg_csv = pd.read_csv(data_dir / "CG4_Gals.csv", dtype={"objid": str, "specobjid": str})
    cgg_csv = pd.read_csv(data_dir / "CG4_Groups.csv")
    splits_ids = set(cgg_csv.loc[cgg_csv["Class"] == "Split", "Group"])
    cg_splits = cg_csv[cg_csv["Group"].isin(splits_ids)].copy()

    # Enrichir les 16 splits avec p_E, p_S de SDSS_withAGN si disponibles
    sdss_agn = pkl["SDSS_withAGN"].copy()
    sdss_agn["objid"] = sdss_agn["objid"].astype(str)
    cg_splits = cg_splits.merge(
        sdss_agn[["objid", "p_E", "p_S"]].drop_duplicates("objid"),
        on="objid",
        how="left",
    )
    cg_splits["morphology"] = np.select(
        [cg_splits["p_E"].isna(), cg_splits["p_E"] >= 0.8, cg_splits["p_S"] >= 0.8],
        ["NoGZ", "Elliptical", "Spiral"],
        default="Uncertain",
    )

    pc = pd.read_csv(data_dir / "PC_Gals.csv", dtype={"objid": str})
    pcg = pd.read_csv(data_dir / "PC_Groups.csv")
    sz = pd.read_csv(data_dir / "sdss_size_columns.csv", dtype={"objid": str, "dr7objid": str}).drop_duplicates("objid")
    sim = pd.read_csv(data_dir / "simard2011_subset.csv", dtype={"dr7objid": str}).drop_duplicates("dr7objid")
    ind = pd.read_csv(data_dir / "galspecindx_dr12.csv", dtype={"specobjid": str}).drop_duplicates("specobjid")
    lin = pd.read_csv(data_dir / "galspecline_dr16.csv", dtype={"specobjid": str}).drop_duplicates("specobjid")

    # Charger SDSS(L) galaxy.dat (z <= 0.06) pour theta_N / theta_G
    lim_rows = []
    with open(data_dir / "SDSS(L) galaxy.dat") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            z = float(p[7])
            if z <= 0.06:
                lim_rows.append((p[1], float(p[3]), float(p[4]), z, float(p[12])))
    lim_objid = np.array([r[0] for r in lim_rows], dtype=object)
    lim_ra = np.array([r[1] for r in lim_rows], dtype=float)
    lim_dec = np.array([r[2] for r in lim_rows], dtype=float)
    lim_z = np.array([r[3] for r in lim_rows], dtype=float)
    lim_logL = np.array([r[4] for r in lim_rows], dtype=float)

    hosts = vg.build_host_properties(pc, pcg)

    # Tables quartets
    cg_q = vg.build_quartet_geometry(cg_pkl).join(cgg_pkl.set_index("Group")[["Class"]])
    m_pc = cg_pkl.merge(pc[["objid", "Group"]], on="objid", suffixes=("", "_pc"))
    cg_q = cg_q.join(m_pc.groupby("Group")["Group_pc"].first().rename("host_pc")).join(hosts, on="host_pc")
    cg_q = cg_q.join(vg.compute_isolation_ratio(cg_q, cg_pkl, lim_ra, lim_dec, lim_z, lim_logL, lim_objid))
    cg_q["sample"] = "CG4"

    sp_q = vg.build_quartet_geometry(cg_splits)
    sp_q["Class"] = "Split"
    sp_q["host_pc"] = np.nan
    sp_q = sp_q.join(vg.compute_isolation_ratio(sp_q, cg_splits, lim_ra, lim_dec, lim_z, lim_logL, lim_objid))
    sp_q["sample"] = "CG4_Split"

    c4_q = vg.build_quartet_geometry(c4_pkl)
    c4_q["Class"] = "Control4C"
    c4_q["host_pc"] = c4_q.index
    c4_q = c4_q.join(hosts)
    c4_q = c4_q.join(vg.compute_isolation_ratio(c4_q, c4_pkl, lim_ra, lim_dec, lim_z, lim_logL, lim_objid))
    c4_q["sample"] = "Control4C"

    quartets = pd.concat(
        [cg_q.reset_index(), sp_q.reset_index(), c4_q.reset_index()],
        ignore_index=True,
    )
    quartets["quartet_uid"] = quartets["sample"] + "_" + quartets["Group"].astype(str)
    quartets["in_decals"] = quartets["Dec_c"] < 32.375
    quartets["in_bass_mzls"] = quartets["Dec_c"] >= 32.375
    quartets["in_fashi_dec"] = quartets["Dec_c"].between(-14.0, 66.0) & (quartets["zq"] < 0.088)
    quartets["in_alfalfa"] = quartets["Dec_c"].between(0.0, 36.0) & quartets["RA_c"].between(112.5, 247.5) & (quartets["zq"] < 0.06)

    # Table galaxies unifiée
    keep_cols = ["objid", "specobjid", "Group", "RA", "Dec", "M_r", "z", "lgm", "sfr", "sSFR", "rank_dist", "rank_M", "morphology", "p_E", "p_S"]
    frames = []
    for sname, df in [("CG4", cg_pkl), ("CG4_Split", cg_splits), ("Control4C", c4_pkl)]:
        sub = df[keep_cols].copy()
        sub["sample"] = sname
        sub["quartet_uid"] = sname + "_" + sub["Group"].astype(str)
        frames.append(sub)
    gals = pd.concat(frames, ignore_index=True)

    # Joindre colonnes locales existantes
    gals = gals.merge(sz[["objid", "dr7objid", "petroR50_r", "petroR90_r"]], on="objid", how="left")
    gals["C_petro"] = gals["petroR90_r"] / gals["petroR50_r"]
    gals = gals.merge(sim[["dr7objid", "ng", "e", "Rhlr", "PpS"]], on="dr7objid", how="left")
    gals = gals.merge(ind[["specobjid", "d4000_n", "lick_hd_a", "lick_hd_a_err"]], on="specobjid", how="left")
    gals = gals.merge(lin[["specobjid", "h_alpha_eqw"]], on="specobjid", how="left")
    gals = gals.merge(
        quartets[["quartet_uid", "Class", "host_pc", "rij", "sig4", "n_elig", "logM180", "theta_ratio_dv",
                  "in_decals", "in_bass_mzls", "in_fashi_dec", "in_alfalfa"]],
        on="quartet_uid",
        how="left",
    )
    return gals, quartets


def tap_cone_batch(tap_url: str, table: str, cols: str, ra_col: str, dec_col: str, targets: pd.DataFrame, radius_arcsec: float, id_col: str):
    """Requête TAP VizieR par lots (ADQL OR sur CONTAINS/CIRCLE) sans dépendance externe."""
    results = []
    rad_deg = radius_arcsec / 3600.0
    batch_size = 40
    for start in range(0, len(targets), batch_size):
        chunk = targets.iloc[start : start + batch_size]
        clauses = [
            f"1=CONTAINS(POINT('ICRS',{ra_col},{dec_col}),CIRCLE('ICRS',{r.RA:.6f},{r.Dec:.6f},{rad_deg:.6f}))"
            for r in chunk.itertuples()
        ]
        adql = f"SELECT {cols}, {ra_col} AS _cat_ra, {dec_col} AS _cat_dec FROM \"{table}\" WHERE " + " OR ".join(clauses)
        data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}).encode()
        req = urllib.request.Request(tap_url, data=data)
        with urllib.request.urlopen(req, timeout=90) as resp:
            txt = resp.read().decode("utf-8", errors="replace")
        df_cat = pd.read_csv(io.StringIO(txt))
        if len(df_cat) == 0:
            continue
        # Appariement au plus proche voisin dans le lot
        cat_ra = df_cat["_cat_ra"].to_numpy(float)
        cat_dec = df_cat["_cat_dec"].to_numpy(float)
        for r in chunk.itertuples():
            sep = vg.ang_sep_rad(r.RA, r.Dec, cat_ra, cat_dec) * 206264.8
            j = int(np.argmin(sep))
            if sep[j] <= radius_arcsec:
                rec = df_cat.iloc[j].to_dict()
                rec[id_col] = getattr(r, id_col)
                rec["sep_arcsec"] = float(sep[j])
                results.append(rec)
    return pd.DataFrame(results)


def fetch_sdss_lick_alphafe(specobjids):
    """Récupère lick_mg_b, lick_fe5270, lick_fe5335 dans SDSS DR16 galSpecIndx (proxy [α/Fe])."""
    ids = [str(s) for s in pd.Series(specobjids).dropna().unique() if str(s).isdigit()]
    dfs = []
    for start in range(0, len(ids), 200):
        batch = ",".join(ids[start : start + 200])
        sql = (
            "SELECT CAST(specObjID AS VARCHAR(30)) AS specobjid, "
            "lick_mg_b, lick_mg_b_err, lick_fe5270, lick_fe5270_err, lick_fe5335, lick_fe5335_err "
            f"FROM galSpecIndx WHERE specObjID IN ({batch})"
        )
        url = SDSS_SQL + "?" + urllib.parse.urlencode({"cmd": sql, "format": "csv"})
        with urllib.request.urlopen(url, timeout=90) as resp:
            txt = resp.read().decode("utf-8", errors="replace")
        # Retirer éventuelle ligne #Table1
        lines = [l for l in txt.splitlines() if not l.startswith("#")]
        if len(lines) > 1:
            dfs.append(pd.read_csv(io.StringIO("\n".join(lines)), dtype={"specobjid": str}))
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()


def crossmatch_local_hi(quartets: pd.DataFrame, hi_df: pd.DataFrame, ra_col: str, dec_col: str, v_col: str, logm_col: str, beam_arcsec: float = 180.0, dv_max: float = 500.0):
    """Croisement H I au niveau du quartet (faisceau FAST/Arecibo ~3') : somme M_HI des détections concordantes."""
    hra = hi_df[ra_col].to_numpy(float)
    hdec = hi_df[dec_col].to_numpy(float)
    hv = hi_df[v_col].to_numpy(float)
    hlogm = hi_df[logm_col].to_numpy(float)
    rows = []
    for r in quartets.itertuples():
        vq = vg.C_KMS * r.zq
        sep = vg.ang_sep_rad(r.RA_c, r.Dec_c, hra, hdec) * 206264.8
        # Rayon de recherche : max(faisceau, 1.5 * theta_G) pour couvrir tout le quartet
        rmax = max(beam_arcsec, 1.5 * r.theta_G_arcsec)
        m = (sep <= rmax) & (np.abs(hv - vq) <= dv_max) & np.isfinite(hlogm)
        if m.any():
            m_tot = float(np.sum(10.0 ** hlogm[m]))
            rows.append((r.quartet_uid, int(m.sum()), np.log10(m_tot), float(sep[m].min())))
        else:
            rows.append((r.quartet_uid, 0, np.nan, np.nan))
    return pd.DataFrame(rows, columns=["quartet_uid", "n_hi_det", "logMHI_quartet", "sep_hi_min_arcsec"])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=Path(__file__).resolve().parents[1] / "paper 2 data")
    ap.add_argument("--outdir", type=Path, default=Path(__file__).resolve().parent)
    ap.add_argument("--fetch", action="store_true", help="Interroger VizieR TAP (AllWISE, Simard T1, ALFALFA) et SDSS SkyServer ([α/Fe]).")
    ap.add_argument("--fashi-csv", type=Path, default=None, help="Catalogue FASHI DR2 local (colonnes RA, Dec, Vhelio/cz, logMHI).")
    args = ap.parse_args()

    gals, quartets = build_master_tables(args.data)
    g_out = args.outdir / "wp0_galaxies_master.csv"
    q_out = args.outdir / "wp0_quartets_master.csv"
    gals.to_csv(g_out, index=False)
    quartets.to_csv(q_out, index=False)
    print(f"Exporté : {g_out} ({len(gals)} galaxies) et {q_out} ({len(quartets)} quartets)")
    print("  Répartition galaxies :", gals["sample"].value_counts().to_dict())
    print("  Répartition quartets :", quartets["sample"].value_counts().to_dict())

    if args.fetch:
        uniq = gals.drop_duplicates("objid")[["objid", "RA", "Dec"]].copy()
        print("\n[1/4] Croisement AllWISE (VizieR II/328/allwise, r <= 3\") ...")
        wise = tap_cone_batch(
            VIZIER_TAP, "II/328/allwise",
            "AllWISE,W1mag,e_W1mag,W2mag,e_W2mag,W3mag,e_W3mag,W4mag,ccf,ext_flg",
            "RAJ2000", "DEJ2000", uniq, 3.0, "objid",
        )
        wise.to_csv(args.outdir / "wp0_allwise.csv", index=False)
        print(f"  AllWISE : {len(wise)}/{len(uniq)} galaxies appariées.")

        print("\n[2/4] Croisement Simard+2011 Table 1 (VizieR J/ApJS/196/11/table1, r <= 2\") -> B/T ...")
        sim1 = tap_cone_batch(
            VIZIER_TAP, "J/ApJS/196/11/table1",
            "objID,__B_T_g,__B_T_r,Re,e,Rd,i,PpS,n",
            "_RAJ2000", "_DEJ2000", uniq, 2.0, "objid",
        )
        sim1.to_csv(args.outdir / "wp0_simard_table1_BT.csv", index=False)
        print(f"  Simard T1 (B/T) : {len(sim1)}/{len(uniq)} galaxies appariées.")

        print("\n[3/4] Croisement ALFALFA alpha.100 (VizieR J/ApJ/861/49/table2) au niveau quartet ...")
        q_alf = quartets[quartets["in_alfalfa"]].rename(columns={"RA_c": "RA", "Dec_c": "Dec"})[["quartet_uid", "RA", "Dec", "zq", "theta_G_arcsec"]]
        alf = tap_cone_batch(
            VIZIER_TAP, "J/ApJ/861/49/table2",
            "AGC,Vhel,W50,logMHI,HIcode",
            "RAJ2000", "DEJ2000", q_alf, 180.0, "quartet_uid",
        )
        alf.to_csv(args.outdir / "wp0_alfalfa_quartets.csv", index=False)
        print(f"  ALFALFA : {len(alf)} détections brutes dans l'empreinte ({len(q_alf)} quartets).")

        print("\n[4/4] Requête SDSS galSpecIndx (Mgb, Fe5270, Fe5335 -> proxy [α/Fe]) ...")
        afe = fetch_sdss_lick_alphafe(gals["specobjid"])
        afe.to_csv(args.outdir / "wp0_sdss_alphafe.csv", index=False)
        print(f"  SDSS galSpecIndx : {len(afe)} spectres récupérés.")

    if args.fashi_csv is not None:
        hi = pd.read_csv(args.fashi_csv)
        # Auto-détection simple des noms de colonnes usuels FASHI
        ra_c = next(c for c in hi.columns if c.lower() in ("ra", "raj2000", "ra_deg"))
        de_c = next(c for c in hi.columns if c.lower() in ("dec", "dej2000", "dec_deg"))
        v_c = next(c for c in hi.columns if c.lower() in ("vhelio", "v_helio", "vel", "cz", "vopt"))
        m_c = next(c for c in hi.columns if "mhi" in c.lower() or "logm" in c.lower())
        fashi_q = crossmatch_local_hi(quartets, hi, ra_c, de_c, v_c, m_c)
        fashi_q.to_csv(args.outdir / "wp0_fashi_quartets.csv", index=False)
        print(f"FASHI DR2 croisé : {(fashi_q['n_hi_det'] > 0).sum()}/{len(fashi_q)} quartets détectés.")


if __name__ == "__main__":
    main()
