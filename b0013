"""Tour 2 (Claude, 30 novembre 2026) : contrôle positif du nul GZ DESI et dépendance B/T–ellipticité.

Question 1. Dans NOS données (mêmes images Legacy Surveys, mêmes redshifts), le classifieur
GZ DESI détecte-t-il les perturbations des galaxies en paire physique serrée ?
  - Si oui, le nul CG4 − Control4C du WP0 de Gemini devient une borne : un excès Δ correspond à
    une fraction f = Δ / A de membres portant la signature d'une paire serrée, où A est
    l'amplitude mesurée sur les paires.
  - Si les paires projetées (|Δv| ≥ 1000 km/s) donnent le même excès que les paires physiques,
    le classifieur réagit à la présence d'un compagnon sur l'image, pas à l'interaction, et
    le nul ne dit rien de la physique.
Les voisins sont cherchés dans tout SDSS(L) galaxy.dat (Lim et al.), pas seulement dans le quartet.

Question 2. Les satellites éteints / GZ1 E de CG4 sont plus ronds (Gemini, Codex) et ont un B/T
plus faible (Gemini). S'agit-il de deux résultats ou d'un seul ?

Lecture seule : paper 2 data/ et gemini_tests/ (jointures et catalogues rapatriés par Gemini).
Exécution depuis la racine de CG_3 : python -m cg3 --only claude_tour2_controle_positif
Les valeurs citées dans l'article sont écrites dans paper/values/claude_tour2_controle_positif.tex,
seulement par main() : tour3_derniere_passe, audit_plan (Codex) et tour2_tests_decisifs (Gemini)
importent ce module pour ses fonctions.
"""

from pathlib import Path
import contextlib
import io
import sys

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import ValueStore

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "gemini_tests"))
with contextlib.redirect_stdout(io.StringIO()):
    import analyse_wp0_complete as aw  # chargement + jointures WP0 de Gemini (réutilisés tels quels)
    import verif_donnees_gemini as vg

C_KMS = 299792.458
RNG = np.random.default_rng(20261130)
NBOOT = 2000
SPEC_SRC = (0, 1, 2, 5, 6)  # z_src de Lim : spectroscopie (SDSS, 2dF, 6dF, KIAS, LAMOST)
CATS = ["P30", "P60", "C60", "J60", "P100", "AUTRE"]  # référence : ISO
LIBELLES = {
    "ISO": "isolée (aucun compagnon majeur < 100 kpc)",
    "P30": "paire physique, r_p < 30 kpc, |Δv| ≤ 300",
    "P60": "paire physique, 30–60 kpc",
    "C60": "compagnon < 60 kpc à z emprunté (collision)",
    "J60": "compagnon projeté seul < 60 kpc, |Δv| ≥ 1000",
    "P100": "paire physique, 60–100 kpc",
    "AUTRE": "autres configurations",
}


def lire_lim():
    cols = ["gid", "sid", "grp", "ra", "dec", "l", "b", "zcmb", "zedd", "zcomp", "zsrc", "distnn", "logL", "logMs", "color"]
    lim = pd.read_csv(paths.LIM_GALAXIES, comment="#", sep=r"\s+", header=None,
                      names=cols, usecols=["ra", "dec", "zcmb", "zsrc", "logMs"])
    return lim.sort_values("dec", kind="mergesort").reset_index(drop=True)


def voisins(gals, lim, rmax_kpc=100.0, dlogm_max=1.0, self_tol_as=3.0):
    """Pour chaque galaxie : z_src propre et distance projetée au plus proche compagnon majeur
    (|Δ log M*| ≤ 1) de chaque type : physique (z spectro, |Δv| ≤ 300), projeté (z spectro,
    |Δv| ≥ 1000), à redshift emprunté au plus proche voisin (z_src = 3), quelconque."""
    dec_s, ra_s = lim["dec"].to_numpy(), lim["ra"].to_numpy()
    z_s, src, lm = lim["zcmb"].to_numpy(), lim["zsrc"].to_numpy().astype(int), lim["logMs"].to_numpy()
    rows = []
    for r in gals.itertuples(index=False):
        da = float(vg.da_kpc(r.z))
        thr = np.degrees(1.2 * rmax_kpc / da)
        lo, hi = np.searchsorted(dec_s, [r.Dec - thr, r.Dec + thr])
        idx = np.arange(lo, hi)
        dra = np.abs(((ra_s[idx] - r.RA + 180.0) % 360.0) - 180.0) * np.cos(np.radians(r.Dec))
        idx = idx[dra <= thr]
        sep_as = vg.ang_sep_rad(r.RA, r.Dec, ra_s[idx], dec_s[idx]) * 206264.806
        if len(idx) == 0 or sep_as.min() > self_tol_as:
            rows.append((r.objid, -1, np.nan, np.inf, np.inf, np.inf, np.inf))
            continue
        k = int(np.argmin(sep_as))
        zt, lmt, srct = z_s[idx[k]], lm[idx[k]], src[idx[k]]
        m = np.arange(len(idx)) != k
        idx, rp = idx[m], sep_as[m] / 206264.806 * da
        keep = (rp < rmax_kpc) & (np.abs(lm[idx] - lmt) <= dlogm_max)
        idx, rp = idx[keep], rp[keep]
        dv = C_KMS * np.abs(z_s[idx] - zt) / (1.0 + zt)
        spec = np.isin(src[idx], SPEC_SRC)

        def rmin(mask):
            return float(rp[mask].min()) if mask.any() else np.inf

        rows.append((r.objid, srct, zt, rmin(spec & (dv <= 300.0)), rmin(spec & (dv >= 1000.0)),
                     rmin(src[idx] == 3), rmin(np.ones(len(idx), bool))))
    return pd.DataFrame(rows, columns=["objid", "zsrc_self", "zcmb_self", "rp_phys", "rp_proj", "rp_coll", "rp_any"])


def categorie(v):
    if v.rp_phys < 30:
        return "P30"
    if v.rp_phys < 60:
        return "P60"
    if v.rp_coll < 60:
        return "C60"
    if v.rp_proj < 60 and v.rp_any >= min(v.rp_proj, 60):
        # seul compagnon < 60 kpc : un projeté (aucun physique, aucun collisionné, aucun intermédiaire plus proche)
        return "J60"
    if v.rp_any >= 100:
        return "ISO"
    if v.rp_phys < 100 and v.rp_any >= 60:
        return "P100"
    return "AUTRE"


def ols_boot_multi(df, ycol, xcols, cluster="host_uid", nboot=NBOOT):
    """OLS ; IC 95 % par bootstrap des hôtes. Renvoie dict coef -> (estimation, bas, haut)."""
    sub = df.dropna(subset=[ycol, *xcols])
    X = np.column_stack([np.ones(len(sub))] + [sub[c].to_numpy(float) for c in xcols])
    y = sub[ycol].to_numpy(float)
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    groups = [np.flatnonzero(sub[cluster].to_numpy() == h) for h in sub[cluster].unique()]
    draws = []
    for _ in range(nboot):
        sel = np.concatenate([groups[i] for i in RNG.integers(len(groups), size=len(groups))])
        Xs = X[sel]
        if np.linalg.matrix_rank(Xs) < X.shape[1]:
            continue
        draws.append(np.linalg.lstsq(Xs, y[sel], rcond=None)[0])
    draws = np.array(draws)
    return {c: (b[i + 1], *np.percentile(draws[:, i + 1], [2.5, 97.5])) for i, c in enumerate(xcols)}, draws, len(sub)


def spearman(x, y):
    rx, ry = pd.Series(x).rank().to_numpy(), pd.Series(y).rank().to_numpy()
    return float(np.corrcoef(rx, ry)[0, 1])


def main():
    values = ValueStore("claude_tour2_controle_positif", source=__file__)
    with contextlib.redirect_stdout(io.StringIO()):
        gals, _ = aw.load_all_merged()
    gals = gals.copy()
    gals["is_bgg"] = (gals["rank_dist"] == 1).astype(float)

    # ------------------------------------------------------------------ 1. contrôle positif
    lim = lire_lim()
    uniq = gals.drop_duplicates("objid").copy()
    nb = voisins(uniq, lim)
    pc = uniq.merge(nb, on="objid", how="left")
    pc = pc[pc["zsrc_self"].isin(SPEC_SRC) & pc["MNo"].notna() & pc["lgm"].notna()].copy()
    pc["cat"] = [categorie(v) for v in pc.itertuples(index=False)]
    cats = [c for c in CATS if (pc["cat"] == c).sum() >= 10]  # catégories assez peuplées pour la régression
    for c in cats:
        pc[c] = (pc["cat"] == c).astype(float)
    pc["y_pert"] = 100.0 * pc["gzd_disturbed"]
    pc["y_maj"] = 100.0 * pc["gzd_maj_merger"]

    print("=== 1. CONTRÔLE POSITIF : GZ DESI voit-il les paires physiques serrées dans nos données ? ===")
    zs = lim["zsrc"].value_counts().sort_index()
    print(f"Galaxies uniques avec z spectroscopique, GZ DESI et M* : {len(pc)} "
          f"(compagnons cherchés dans SDSS(L), {len(lim)} galaxies ; compagnon majeur : |Δ log M*| ≤ 1)")
    print("Origine des redshifts dans SDSS(L) (z_src : effectif) : " + ", ".join(f"{int(k)} : {v}" for k, v in zs.items()))
    print("Votes moyens en points ; Δ ajusté = écart à la catégorie « isolée » à M*, z et statut BGG fixés ;")
    print(f"IC 95 % par bootstrap des hôtes ({NBOOT} tirages).\n")
    values.add_count("pairs_galaxies", len(pc))
    values.add_count("lim_galaxies", len(lim))
    covs = [*cats, "lgm", "z", "is_bgg"]
    res = {}
    for y, lib in [("y_pert", "perturbé + fusion (1 − MNo)"), ("y_maj", "perturbation majeure + fusion (MMaD + MM)")]:
        coefs, draws, n = ols_boot_multi(pc, y, covs)
        tag = y.removeprefix("y_")
        res[y] = (coefs, draws)
        print(f"-- {lib} (n = {n}) --")
        print(f"  {'catégorie':52s} {'N':>5s} {'r_p méd.':>9s} {'moy. brute':>11s}   Δ ajusté [IC 95 %]")
        for c in ["ISO", *CATS]:
            s = pc[pc["cat"] == c]
            rp = {"P30": "rp_phys", "P60": "rp_phys", "P100": "rp_phys", "C60": "rp_coll", "J60": "rp_proj"}.get(c)
            rpm = f"{s[rp].median():7.1f}" if (rp and len(s)) else "      –"
            if c == "ISO":
                d = "référence"
            elif c in coefs:
                d = f"{coefs[c][0]:+6.2f} [{coefs[c][1]:+6.2f} ; {coefs[c][2]:+6.2f}]"
            else:
                d = "effectif insuffisant"
            moy = f"{s[y].mean():10.1f}" if len(s) else "         –"
            print(f"  {LIBELLES[c]:52s} {len(s):5d} {rpm:>9s} {moy}   {d}")
            if tag == "pert":
                values.add_count(f"n_{c.lower()}", len(s))
            if c in coefs:
                values.add_estimate(f"{tag}_{c.lower()}", *coefs[c], 2, note="vote points, vs isolated")
        i_p, i_j = cats.index("P30"), cats.index("J60")
        diff = draws[:, i_p + 1] - draws[:, i_j + 1]  # colonne 0 = constante
        est = coefs["P30"][0] - coefs["J60"][0]
        print(f"  Paires physiques < 30 kpc moins projetées < 60 kpc : {est:+.2f} "
              f"[{np.percentile(diff, 2.5):+.2f} ; {np.percentile(diff, 97.5):+.2f}]\n")
        values.add_estimate(f"{tag}_p30_minus_j60", est, np.percentile(diff, 2.5), np.percentile(diff, 97.5), 2)

    # ------------------------------------------------------------------ conversion du nul en borne
    print("=== 2. DU NUL À UNE BORNE : fraction maximale de satellites CG4 à signature de paire serrée ===")
    sat = gals[gals["rank_dist"] > 1]
    sat_w = sat[sat["rij"].between(94, 219) & sat["sample"].isin(["CG4", "Control4C"])].copy()
    covs_base = ["is_cg", "lrij", "lgm", "lnel", "logM180", "lrbgg", "z"]
    print("Contraste CG4 − Control4C (94–219 kpc, covariables de Gemini sans θ_nn, car θ_nn peut")
    print("être un médiateur de l'interaction) ; A = amplitude « paire physique » du § 1.\n")
    print(f"  {'mesure':44s} {'Δ CG4 [IC 95 %]':>24s} {'A (P30)':>8s} {'f_max':>7s} {'f_max (A bas)':>14s} {'A (P60)':>8s} {'f_max':>7s}")
    for y, col, lib in [("y_pert", "gzd_disturbed", "perturbé + fusion (1 − MNo)"),
                        ("y_maj", "gzd_maj_merger", "perturbation majeure + fusion")]:
        est, lo, hi, n1, n0 = aw.ols_cluster_boot(sat_w, col, covs_base)
        coefs = res[y][0]
        a30, a30lo, _ = coefs["P30"]
        a60 = coefs["P60"][0]

        def fmax(a):
            return f"{1e4 * hi / a:6.0f} %" if a > 0 else "    n.d."  # hi en fraction de vote, a en points

        print(f"  {lib:44s} {100 * est:+6.2f} [{100 * lo:+6.2f} ; {100 * hi:+6.2f}] {a30:8.2f} {fmax(a30):>7s} "
              f"{fmax(a30lo):>14s} {a60:8.2f} {fmax(a60):>7s}   (n = {n1}, {n0})")
        tag = y.removeprefix("y_")
        values.add_estimate(f"{tag}_delta_cg4", est, lo, hi, 2, scale=100, note="vote points, CG4 - Control4C")
        for amplitude_key, amplitude in (("p30", a30), ("p30low", a30lo), ("p60", a60)):
            if amplitude > 0:   # f_max en pour cent : hi en fraction de vote, A en points
                values.add_percent(f"{tag}_fmax_{amplitude_key}", 1e4 * hi / amplitude, from_fraction=False)
        if tag == "pert":
            values.add_count("window_satellites_cg4", n1)
            values.add_count("window_satellites_control", n0)
    print("\n  f_max = borne haute à 95 % du contraste / amplitude A. Lecture : si une fraction f des satellites")
    print("  de CG4 portait la signature d'une paire physique serrée, le contraste vaudrait f·A.")

    # ------------------------------------------------------------------ 3. B/T et ellipticité
    print("\n=== 3. ELLIPTICITÉ PLUS FAIBLE ET B/T PLUS FAIBLE : UN SEUL SIGNAL OU DEUX ? ===")
    covs_full = [*covs_base, "ltnn"]
    for subset, lib, m in [("quenched", "Satellites éteints (sSFR < −11), 94–219 kpc", sat_w["sSFR"] < -11),
                           ("elliptical", "Satellites GZ1 « Elliptical », 94–219 kpc", sat_w["morphology"] == "Elliptical")]:
        s = sat_w[m].dropna(subset=["BT_r", "e_dev"])
        c0 = s[s["is_cg"] == 0]
        rho = spearman(c0["e_dev"], c0["BT_r"])
        hosts = c0["host_uid"].unique()
        grp = [np.flatnonzero(c0["host_uid"].to_numpy() == h) for h in hosts]
        bs = []
        for _ in range(NBOOT):
            sel = np.concatenate([grp[i] for i in RNG.integers(len(hosts), size=len(hosts))])
            bs.append(spearman(c0["e_dev"].to_numpy()[sel], c0["BT_r"].to_numpy()[sel]))
        print(f"\n-- {lib} : n = {int((s['is_cg'] == 1).sum())} CG4, {len(c0)} Control4C --")
        print(f"  Spearman(e_SDSS, B/T) dans Control4C : {rho:+.2f} [{np.percentile(bs, 2.5):+.2f} ; {np.percentile(bs, 97.5):+.2f}]")
        values.add_count(f"{subset}_n_cg4", int((s["is_cg"] == 1).sum()))
        values.add_count(f"{subset}_n_control", len(c0))
        values.add_estimate(f"{subset}_spearman_e_bt", rho, np.percentile(bs, 2.5), np.percentile(bs, 97.5), 2)
        for key, ycol, extra, txt in [("dbt", "BT_r", [], "Δ B/T, covariables de Gemini"),
                                      ("dbt_given_e", "BT_r", ["e_dev"], "Δ B/T, + ellipticité e_SDSS"),
                                      ("de", "e_dev", [], "Δ e_SDSS, covariables de Gemini"),
                                      ("de_given_bt", "e_dev", ["BT_r"], "Δ e_SDSS, + B/T")]:
            est, lo, hi, n1, n0 = aw.ols_cluster_boot(s, ycol, [*covs_full, *extra])
            print(f"  {txt:36s} {est:+.3f} [{lo:+.3f} ; {hi:+.3f}]")
            values.add_estimate(f"{subset}_{key}", est, lo, hi, 3)
    values.write()


if __name__ == "__main__":
    main()
