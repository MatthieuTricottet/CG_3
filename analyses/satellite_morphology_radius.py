"""R-2026-07: E/S0/late type of satellites versus projected distance to the BGG.

Samples: satellites (rank > 1) of the frozen Paper II quartets of CG4, Control4C,
Control4B and RG4. Morphology from Dominguez Sanchez et al. (2018, DS18), identified
through the DR7 bridge of the morphology pilot and, for the rest, by position on
its parent catalogue (Meert et al. 2015). See docs/registre_analyses.md, R-2026-07.

Run from CG_3: python -m cg3 --only claude_satellite_morphology_radius
"""

import gzip

import numpy as np
import pandas as pd
import statsmodels.api as sm
from astropy.coordinates import angular_separation
from astropy.cosmology import Planck15
from scipy.special import softmax
from scipy.stats import spearmanr

from cg3 import paths
from cg3.latex_values import ValueStore, write_text_atomic

SAMPLES = ("CG4", "Control4C", "Control4B", "RG4")
CONTROLS = SAMPLES[1:]
KEYS = {"CG4": "cg", "Control4C": "c4c", "Control4B": "c4b", "RG4": "rg"}
CLASSES = ("late", "S0", "E")          # codes 0, 1, 2; "late" is the reference outcome
ABBREV = {"late": "L", "S0": "S0", "E": "E"}
RINGS = (0, 75, 150, 300, 600, np.inf)
RING_LABELS = ("0-75", "75-150", "150-300", "300-600", ">600")
MATCH_ARCSEC = 1.5
SEED = 20261204
N_BOOT = 1999
FIG_TABLE = paths.OUTPUT_DIR / "morphology_radius" / "ring_fractions.csv"
pd.set_option("display.width", 200)


# ----------------------------------------------------------------------------- morphology
def read_ds18(wanted):
    """DS18 TType and PS0 for the wanted DR7 objIDs (byte layout of the VizieR ReadMe)."""
    with gzip.open(paths.CG_GALS_AUDIT_CACHE / "ds18/catalog.dat.gz", "rt") as stream:
        records = [(s[:19].strip(), float(s[111:119]), float(s[120:131]))
                   for s in stream if s[:19].strip() in wanted]
    ds = pd.DataFrame(records, columns=["dr7", "T", "PS0"]).set_index("dr7")
    assert ds.index.is_unique and ds.PS0.between(0, 1).all()
    return ds


def identify(rows):
    """Return one row per distinct galaxy with its DS18 and Nair & Abraham (2010) types."""
    u = rows.drop_duplicates("objid").set_index("objid")
    photo = pd.read_csv(paths.CG_GALS_AUDIT_CACHE / "photoobjdr7_map.csv", dtype=str).set_index("dr8objid")
    assert photo.index.is_unique and photo.dr7objid.is_unique
    meert = pd.read_csv(paths.MEERT_CONES, sep="\t", dtype={"objid": str, "objID": str})
    ds = read_ds18(set(photo.dr7objid) | set(u.dr7objid.dropna()) | set(meert.objID))

    # (i) bridge of the morphology pilot: identifier map, then frozen dr7objid at <= 1.5".
    initial = photo.dr7objid.reindex(u.index)
    initial = initial.where(initial.isin(ds.index))
    valid = u.sep_arcsec.le(1.5) & u.bridge_collision.eq(False) & u.dr7objid.isin(ds.index)
    alternate = u.dr7objid.where(valid)
    both = initial.notna() & alternate.notna()
    assert initial[both].eq(alternate[both]).all()
    bridge = initial.fillna(alternate)

    # (ii) position on Meert+15: nearest entry, each Meert object claimed by one galaxy only.
    n_meert = meert.groupby("objid").size()
    nearest = meert.sort_values(["objid", "sep_arcsec"]).drop_duplicates("objid").set_index("objid")
    nearest = nearest.loc[~nearest.objID.duplicated(keep=False) & nearest.objID.isin(ds.index)]
    position = nearest.objID.reindex(u.index)
    separation = nearest.sep_arcsec.reindex(u.index)
    checked = bridge.notna() & position.notna()
    agree = int(bridge[checked].eq(position[checked]).sum())
    rescue = bridge.isna() & position.notna() & separation.le(MATCH_ARCSEC)
    loose = bridge.isna() & position.notna() & separation.gt(MATCH_ARCSEC)
    u["dr7"] = bridge.where(bridge.notna(), position.where(rescue))
    assert u.dr7.dropna().is_unique
    u = u.join(ds, on="dr7")
    u["ds18_route"] = np.select([bridge.notna(), rescue], ["bridge", "position"], "none")

    print("=== DS18 identification (distinct galaxies of the four samples)")
    print(f"Distinct galaxies: {len(u)}; through the DR7 bridge: {bridge.notna().sum()}")
    print(f"Meert+15 entries within 3\": {meert.objid.nunique()} galaxies "
          f"({(n_meert > 1).sum()} with two entries); bridge and position agree for "
          f"{agree}/{checked.sum()} galaxies identified both ways")
    sep_ok = separation[checked & bridge.eq(position)]
    print("Separation of these confirmed matches (arcsec, 50/90/99/100 %):",
          np.percentile(sep_ok, [50, 90, 99, 100]).round(2))
    print(f"Rescued by position at <= {MATCH_ARCSEC}\": {rescue.sum()}; "
          f"between {MATCH_ARCSEC} and 3\" (counted, not used): {loose.sum()}")
    print(f"Galaxies with DS18: {u['T'].notna().sum()} / {len(u)}")

    # Nair & Abraham (2010), used only in the declared sensitivity variant.
    nair = pd.read_csv(paths.NAIR_CONES, sep="\t", dtype={"objid": str})
    nair = nair.sort_values(["objid", "sep_arcsec"]).drop_duplicates("objid").set_index("objid")
    nair = nair.loc[nair.sep_arcsec.le(MATCH_ARCSEC)]
    tt = pd.to_numeric(nair.TT, errors="coerce")
    n10 = pd.Series(np.select([tt.le(-4), tt.between(-3, 0), tt.between(1, 10)], [2, 1, 0], -1), tt.index)
    u["n10"] = n10.where(n10.ge(0)).reindex(u.index)
    return u, {"bridge": int(bridge.notna().sum()), "rescue": int(rescue.sum()), "loose": int(loose.sum()),
               "agree": agree, "checked": int(checked.sum()), "distinct": len(u)}


def classify(T, ps0, cut=0.5):
    """0 = late (TType > 0), 1 = S0 (TType <= 0, PS0 > cut), 2 = E; NaN without DS18."""
    cls = pd.Series(np.select([T.gt(0), ps0.gt(cut)], [0, 1], 2), T.index, dtype=float)
    return cls.where(T.notna())


# ----------------------------------------------------------------------------- satellites
def host_bgg_positions(hosts):
    """Position of the most luminous Lim member of each physical host 'Lim:<group>'."""
    lim = pd.read_csv(paths.LIM_GALAXIES, sep=r"\s+", comment="#", header=None,
                      usecols=[2, 3, 4, 12], names=["group", "ra", "dec", "logL"])
    wanted = {int(h.split(":")[1]) for h in hosts}
    lim = lim.loc[lim.group.isin(wanted)].sort_values(["group", "logL"], ascending=[True, False])
    top = lim.drop_duplicates("group").set_index("group")
    return top.rename(index=lambda g: f"Lim:{g}")[["ra", "dec"]]


def load_satellites():
    rows = pd.read_csv(paths.FROZEN_GALAXY_LABELS, dtype={"objid": str, "dr7objid": str})
    galaxies, ident = identify(rows)
    frames = []
    for s in SAMPLES:
        g = pd.read_csv(paths.PAPER2_DATA / f"{s}_Gals.csv", dtype={"objid": str},
                        usecols=["objid", "Group", "RA", "Dec"])
        g["group_uid"] = s + ":" + g.Group.astype(str)
        frames.append(g.drop(columns="Group"))
    pos = pd.concat(frames)
    rows = rows.merge(pos, on=["objid", "group_uid"], how="left", validate="1:1")
    assert rows.RA.notna().all()
    geo = pd.read_csv(paths.FROZEN_GEOMETRY_TABLES / "02_quartet_geometry.csv", usecols=["group_uid", "quartet_z"])
    rows = rows.merge(geo, on="group_uid", how="left", validate="m:1")
    assert rows.quartet_z.notna().all()
    bgg = rows.loc[rows["rank"].eq(1)].set_index("group_uid", verify_integrity=True)
    rows["RA_BGG"], rows["Dec_BGG"] = rows.group_uid.map(bgg.RA), rows.group_uid.map(bgg.Dec)
    da = Planck15.angular_diameter_distance(rows.quartet_z.to_numpy()).to_value("kpc")
    rows["R"] = angular_separation(*np.deg2rad([rows.RA, rows.Dec, rows.RA_BGG, rows.Dec_BGG])) * da

    # Sensitivity: distance to the most luminous galaxy of the Lim host instead of the quartet BGG.
    top = host_bgg_positions(rows.physical_host_id.unique())
    hra, hdec = rows.physical_host_id.map(top.ra), rows.physical_host_id.map(top.dec)
    rows["R_host"] = angular_separation(*np.deg2rad([rows.RA, rows.Dec, hra, hdec])) * da
    c4c = rows.loc[rows["sample"].eq("Control4C") & rows["rank"].eq(1)]
    # Paper II ranks by M_r, Lim by K+E-corrected log L: near ties can swap the brightest galaxy.
    assert c4c.R_host.lt(1).mean() > 0.95, "the Lim host BGG should almost always be the Control4C BGG"
    print(f"Control4C BGG = most luminous Lim member of the host for {c4c.R_host.lt(1).sum()}/{len(c4c)} quartets")

    # Radius of the halo (180 times the mean density, Lim masses in Msun/h, h = 0.7, Omega_m = 0.275).
    rho_m = 0.275 * 2.775e11 / 1e9                     # h^2 Msun kpc^-3
    rows["R180"] = (3 * 10**rows.host_mass / (4 * np.pi * 180 * rho_m))**(1 / 3) / 0.7

    sat = rows.loc[rows["rank"].gt(1)].copy()
    sat["mass_valid"] = sat.mass_valid.astype(bool) & sat.logMstar.notna()
    sat = sat.join(galaxies[["T", "PS0", "n10", "ds18_route"]], on="objid")
    sat["host"] = pd.factorize(sat.physical_host_id)[0]
    return sat, ident


# ----------------------------------------------------------------------------- statistics
def host_bootstrap_weights(hosts, rng):
    """Counts (N_BOOT x n_hosts) of each host in N_BOOT resamples of the hosts."""
    n = len(hosts)
    draws = rng.integers(0, n, size=(N_BOOT, n))
    return np.stack([np.bincount(d, minlength=n) for d in draws])


def fraction_table(d, rng):
    """Fractions of each class per ring with host-bootstrap 95 % intervals."""
    hosts, inverse = np.unique(d.host, return_inverse=True)
    weights = host_bootstrap_weights(hosts, rng)
    ring = pd.cut(d.R, RINGS, labels=RING_LABELS, right=False)
    out = []
    for label in RING_LABELS:
        sel = ring.eq(label).to_numpy()
        counts = np.zeros((len(hosts), 4))
        np.add.at(counts[:, 0], inverse[sel], 1)
        for k in range(3):
            np.add.at(counts[:, k + 1], inverse[sel & d.cls.eq(k).to_numpy()], 1)
        boot = weights @ counts
        with np.errstate(invalid="ignore", divide="ignore"):
            frac = boot[:, 1:] / boot[:, :1]
        n = int(counts[:, 0].sum())
        for k, name in enumerate(CLASSES):
            point = counts[:, k + 1].sum() / n if n else np.nan
            lo, hi = np.nanpercentile(frac[:, k], [2.5, 97.5]) if n >= 5 else (np.nan, np.nan)
            out.append(dict(ring=label, cls=name, n=n, frac=point, lo=lo, hi=hi))
    return pd.DataFrame(out)


def spearman_boot(d, rng):
    order = np.argsort(d.host.to_numpy(), kind="stable")
    x, y, h = d.logMstar.to_numpy()[order], np.log(d.R.to_numpy())[order], d.host.to_numpy()[order]
    hosts, start, size = np.unique(h, return_index=True, return_counts=True)
    stats = []
    for _ in range(N_BOOT):
        pick = rng.integers(0, len(hosts), len(hosts))
        lens = size[pick]
        idx = np.repeat(start[pick] - np.cumsum(lens) + lens, lens) + np.arange(lens.sum())
        stats.append(spearmanr(x[idx], y[idx]).statistic)
    return spearmanr(x, y).statistic, *np.percentile(stats, [2.5, 97.5])


def fit_mnlogit(frame, y, columns, n_classes=3):
    if set(np.unique(np.asarray(y, dtype=int))) != set(range(n_classes)):
        raise ValueError("an outcome class is absent from this stratum")
    X = sm.add_constant(frame[columns].astype(float), has_constant="add")
    fit = sm.MNLogit(np.asarray(y, dtype=int), X).fit(
        disp=False, method="newton", maxiter=100, cov_type="cluster", cov_kwds={"groups": frame.host.to_numpy()})
    if not fit.mle_retvals["converged"] or not np.isfinite(fit.cov_params().to_numpy()).all():
        raise np.linalg.LinAlgError("MNLogit did not converge")
    return fit, X


def average_contrast(fit, terms):
    """sum_i w_i * mean predicted probabilities on design matrix M_i; delta-method s.e."""
    params = fit.params.to_numpy()
    def value(vector):
        theta = vector.reshape(params.shape, order="F")
        total = 0
        for weight, matrix in terms:
            logits = np.column_stack([np.zeros(len(matrix)), matrix @ theta])
            total = total + weight * softmax(logits, axis=1).mean(axis=0)
        return total
    vector = params.ravel(order="F")             # equation-major, as in cov_params()
    eps = 1e-5
    jac = np.stack([(value(vector + e) - value(vector - e)) / (2 * eps)
                    for e in np.eye(len(vector)) * eps], axis=1)
    return value(vector), np.sqrt(np.diag(jac @ fit.cov_params().to_numpy() @ jac.T))


def shifted(X, **changes):
    M = X.copy()
    for column, delta in changes.items():
        M[column] = M[column] + delta
    return M.to_numpy()


def halving_effect(d, y, columns, n_classes=3):
    """Change of each class fraction (points) when R is halved, averaged over the sample."""
    fit, X = fit_mnlogit(d, y, columns, n_classes)
    est, se = average_contrast(fit, [(1, shifted(X, x=-1)), (-1, X.to_numpy())])
    return 100 * est, 100 * se, fit, X


def covariates(d, radius="R"):
    d = d.copy()
    d["x"] = np.log2(d[radius] / (150 if radius != "R180_ratio" else 0.3))
    d["m"] = d.logMstar - 10.3
    d["zc"] = (d.z_numeric - 0.03) / 0.01
    return d


def fmt(est, se):
    lo, hi = est - 1.96 * se, est + 1.96 * se
    return f"{est:+6.1f} [{lo:+6.1f}, {hi:+6.1f}]"


# ----------------------------------------------------------------------------- analyses
def gradients(sat, label, values=None, mass_bins=None):
    """(c): radial gradient per sample, raw, mass-adjusted and within mass bins."""
    print(f"\n--- (c) Change of fraction when R is halved, points [95 % CI] — {label}")
    print("      sample  model           n  hosts   late                  S0                    E")
    results = {}
    for s in SAMPLES:
        d = sat.loc[sat["sample"].eq(s) & sat.cls.notna() & sat.mass_valid]
        models = [("raw", d, ["x", "zc"]), ("mass-adjusted", d, ["x", "m", "zc"])]
        if mass_bins is not None:
            models += [(f"mass bin {b}", d.loc[d.mbin.eq(b)], ["x", "zc"]) for b in range(3)]
        for name, part, cols in models:
            try:
                est, se, *_ = halving_effect(part, part.cls, cols)
            except Exception as err:  # non-convergence or separation in a small stratum
                print(f"{s:>12}  {name:<14} {len(part):5d}  not estimable ({type(err).__name__})")
                continue
            results[(s, name)] = (est, se)
            print(f"{s:>12}  {name:<14} {len(part):5d} {part.host.nunique():5d}   "
                  + "  ".join(fmt(e, v) for e, v in zip(est, se)))
            if values is not None and name in ("raw", "mass-adjusted") + tuple(f"mass bin {b}" for b in range(3)):
                tag = {"raw": "raw", "mass-adjusted": "adj"}.get(name, f"m{name[-1]}")
                for k, cls in enumerate(CLASSES):
                    values.add_estimate(f"smr_grad_{KEYS[s]}_{tag}_{cls.lower()}", est[k],
                                        est[k] - 1.96 * se[k], est[k] + 1.96 * se[k], 1)
    return results


def cg4_contrasts(sat, label, values=None):
    """(d): CG4 minus each control at fixed radius, mass and redshift, on the common radial support."""
    print(f"\n--- (d) CG4 − control at fixed R, M* and z, points [95 % CI] — {label}")
    print("     control  support (kpc)   n_CG4 n_ctrl hosts  late                  S0                    E"
          "                     MDE(S0)  slope diff. S0")
    out = {}
    for c in CONTROLS:
        arms = sat.loc[sat["sample"].isin(["CG4", c]) & sat.cls.notna() & sat.mass_valid].copy()
        q = arms.groupby("sample").x.quantile([0.05, 0.95]).unstack()
        lo, hi = q[0.05].max(), q[0.95].min()
        d = arms.loc[arms.x.between(lo, hi)].copy()
        d["cg"] = d["sample"].eq("CG4").astype(float)
        try:
            fit, X = fit_mnlogit(d, d.cls, ["x", "m", "zc", "cg"])
        except Exception as err:  # non-convergence or separation
            print(f"{c:>12}  not estimable ({type(err).__name__})")
            continue
        Xc = X.loc[d.cg.eq(1).to_numpy()]
        est, se = average_contrast(fit, [(1, Xc.assign(cg=1.).to_numpy()), (-1, Xc.assign(cg=0.).to_numpy())])
        est, se = 100 * est, 100 * se
        d["cg_x"] = d.cg * d.x
        fit2, X2 = fit_mnlogit(d, d.cls, ["x", "m", "zc", "cg", "cg_x"])
        X2c = X2.loc[d.cg.eq(1).to_numpy()]
        def arm(flag, dx):
            M = X2c.assign(cg=flag, x=X2c.x + dx)
            return M.assign(cg_x=M.cg * M.x).to_numpy()
        sl, sl_se = average_contrast(fit2, [(1, arm(1., -1)), (-1, arm(1., 0)), (-1, arm(0., -1)), (1, arm(0., 0))])
        n_cg, n_c = int(d.cg.sum()), int((1 - d.cg).sum())
        support = np.array([d.R.min(), d.R.max()])
        print(f"{c:>12}  {support[0]:5.0f}–{support[1]:4.0f}   {n_cg:5d} {n_c:6d} {d.host.nunique():5d}  "
              + "  ".join(fmt(e, v) for e, v in zip(est, se))
              + f"   {2.8 * se[1]:5.1f}    {fmt(100 * sl[1], 100 * sl_se[1])}")
        out[c] = (est, se)
        if values is not None:
            for k, cls in enumerate(CLASSES):
                values.add_estimate(f"smr_diff_{KEYS[c]}_{cls.lower()}", est[k],
                                    est[k] - 1.96 * se[k], est[k] + 1.96 * se[k], 1)
            values.add(f"smr_diff_{KEYS[c]}_mde_s0", 2.8 * se[1], 1)
            values.add_count(f"smr_diff_{KEYS[c]}_n_cg", n_cg)
            values.add_count(f"smr_diff_{KEYS[c]}_n_ctrl", n_c)
            values.add(f"smr_diff_{KEYS[c]}_rmin", support[0], 0)
            values.add(f"smr_diff_{KEYS[c]}_rmax", support[1], 0)
    return out


def main():
    values = ValueStore("claude_satellite_morphology_radius", source=__file__)
    rng = np.random.default_rng(SEED)
    sat, ident = load_satellites()
    for key in ("distinct", "bridge", "rescue", "loose", "agree", "checked"):
        values.add_count(f"smr_ident_{key}", ident[key])

    # Mass bins: tertiles of the pooled distinct satellites with a valid mass (no morphology used).
    pooled = sat.loc[sat.mass_valid].drop_duplicates("objid").logMstar
    edges = pooled.quantile([1 / 3, 2 / 3]).to_numpy()
    sat["mbin"] = np.digitize(sat.logMstar, edges).astype(float)
    sat.loc[~sat.mass_valid, "mbin"] = np.nan
    values.add("smr_mass_edge_low", edges[0], 2)
    values.add("smr_mass_edge_high", edges[1], 2)
    print(f"\nMass bins (pooled tertiles of {len(pooled)} distinct satellites): "
          f"log M* < {edges[0]:.2f} | {edges[0]:.2f}–{edges[1]:.2f} | ≥ {edges[1]:.2f}")

    sat["cls"] = classify(sat["T"], sat.PS0)
    sat = covariates(sat)

    print("\n=== Coverage of satellites (rows; a galaxy may belong to several samples)")
    print("      sample  quartets  satellites  mass ok  DS18  (rescued)  N10 only  DS18 per mass bin (%)")
    for s in SAMPLES:
        d = sat.loc[sat["sample"].eq(s)]
        ok = d.loc[d.mass_valid]
        by_bin = ok.groupby("mbin").cls.apply(lambda c: 100 * c.notna().mean()).round(0).tolist()
        n10_only = int((ok.cls.isna() & ok.n10.notna()).sum())
        print(f"{s:>12}  {d.group_uid.nunique():8d}  {len(d):10d}  {len(ok):7d}  {ok.cls.notna().sum():4d}  "
              f"{(ok.ds18_route == 'position').sum():9d}  {n10_only:8d}  {by_bin}")
        values.add_count(f"smr_n_{KEYS[s]}_sat", len(d))
        values.add_count(f"smr_n_{KEYS[s]}_ds18", int(ok.cls.notna().sum()))
        values.add_count(f"smr_n_{KEYS[s]}_n10only", n10_only)

    # Validation of the Nair & Abraham coding on galaxies classified both ways.
    g = sat.drop_duplicates("objid")
    both = g.loc[g.cls.notna() & g.n10.notna()]
    table = pd.crosstab(both.n10.map(dict(enumerate(CLASSES))), both.cls.map(dict(enumerate(CLASSES))))
    print(f"\nNair & Abraham class (rows) versus DS18 class (columns), {len(both)} distinct satellites:")
    print(table)
    values.add_percent("smr_n10_agreement", (both.n10 == both.cls).mean(), 0)

    print("\n=== Pooled class fractions (satellites with DS18 and valid mass)")
    for s in SAMPLES:
        d = sat.loc[sat["sample"].eq(s) & sat.cls.notna() & sat.mass_valid]
        f = d.cls.value_counts(normalize=True).reindex(range(3), fill_value=0)
        print(f"{s:>12}: n = {len(d):4d}  " + "  ".join(f"{c} {100 * f[k]:5.1f} %" for k, c in enumerate(CLASSES))
              + f"   median R = {d.R.median():5.0f} kpc, median log M* = {d.logMstar.median():.2f}")
        for k, c in enumerate(CLASSES):
            values.add_percent(f"smr_frac_{KEYS[s]}_{c.lower()}", f[k], 1)

    print("\n=== (a) Mass segregation: Spearman rho(log M*, log R) [host bootstrap 95 %]")
    for s in SAMPLES:
        d = sat.loc[sat["sample"].eq(s) & sat.mass_valid]
        rho, lo, hi = spearman_boot(d, rng)
        med = d.groupby(pd.cut(d.R, RINGS, labels=RING_LABELS, right=False), observed=False).logMstar.median()
        print(f"{s:>12}: rho = {rho:+.3f} [{lo:+.3f}, {hi:+.3f}]  median log M* per ring: "
              + " ".join(f"{v:.2f}" if np.isfinite(v) else "  -  " for v in med))
        values.add_estimate(f"smr_rho_{KEYS[s]}", rho, lo, hi, 2)

    print("\n=== (b) Class fractions per ring and mass bin (%, host bootstrap 95 %)")
    figure = []
    for s in SAMPLES:
        for b, name in [(np.nan, "all masses"), (0, "low"), (1, "mid"), (2, "high")]:
            d = sat.loc[sat["sample"].eq(s) & sat.cls.notna() & sat.mass_valid]
            if not np.isnan(b):
                d = d.loc[d.mbin.eq(b)]
            t = fraction_table(d, rng).assign(sample=s, mass=name)
            figure.append(t)
            print(f"{s:>12} {name:<10} " + " | ".join(
                f"{r}: n={g.n.iloc[0]:3d} " + " ".join(
                    f"{ABBREV[c]} {100 * v:3.0f}" if np.isfinite(v) else f"{ABBREV[c]}  -"
                    for c, v in zip(g.cls, g.frac))
                for r, g in t.groupby("ring", sort=False)))
    write_text_atomic(FIG_TABLE, pd.concat(figure).to_csv(index=False, float_format="%.5f"))

    gradients(sat, "primary (DS18, PS0 > 0.5, R to the quartet BGG)", values, mass_bins=True)

    print("\n--- Positive controls")
    print("Quenched fraction (sSFR flag, independent of DS18): change when R is halved, points [95 %]")
    for s in SAMPLES:
        d = sat.loc[sat["sample"].eq(s) & sat.mass_valid & sat.quenched.notna()]
        for name, cols in (("raw", ["x", "zc"]), ("mass-adjusted", ["x", "m", "zc"])):
            est, se, *_ = halving_effect(d, d.quenched, cols, n_classes=2)
            print(f"{s:>12}  {name:<14} n = {len(d):4d}  quenched {fmt(est[1], se[1])}")
            if name == "mass-adjusted":
                values.add_estimate(f"smr_pc_quenched_{KEYS[s]}", est[1], est[1] - 1.96 * se[1],
                                    est[1] + 1.96 * se[1], 1)
    print("Late-type fraction: change for +0.5 dex in M* at fixed R and z, points [95 %]")
    for s in SAMPLES:
        d = sat.loc[sat["sample"].eq(s) & sat.cls.notna() & sat.mass_valid]
        fit, X = fit_mnlogit(d, d.cls, ["x", "m", "zc"])
        est, se = average_contrast(fit, [(1, shifted(X, m=0.5)), (-1, X.to_numpy())])
        print(f"{s:>12}  " + "  ".join(f"{c} {fmt(100 * e, 100 * v)}" for c, e, v in zip(CLASSES, est, se)))
        values.add_estimate(f"smr_pc_mass_late_{KEYS[s]}", 100 * est[0], 100 * (est[0] - 1.96 * se[0]),
                            100 * (est[0] + 1.96 * se[0]), 1)

    cg4_contrasts(sat, "primary", values)

    print("\n=== Declared sensitivity variants")
    variants = {}
    for cut in (0.4, 0.6):
        v = sat.copy(); v["cls"] = classify(v["T"], v.PS0, cut); variants[f"PS0 > {cut}"] = v
    v = sat.copy(); v["cls"] = v.cls.fillna(v.n10); variants["DS18 + Nair & Abraham (2010)"] = v
    v = sat.copy(); v["R180_ratio"] = v.R / v.R180; variants["R / R180"] = covariates(v, "R180_ratio")
    v = sat.copy(); cg = v["sample"].eq("CG4"); v.loc[cg, "R"] = v.loc[cg, "R_host"]
    variants["CG4 radius to the Lim host BGG"] = covariates(v)
    moved = sat.loc[cg & (sat.R_host - sat.R).abs().gt(1)]
    print(f"CG4 satellites whose host BGG is not the quartet BGG: {len(moved)} in {moved.group_uid.nunique()} quartets")
    for label, v in variants.items():
        gradients(v, label)
        cg4_contrasts(v, label)

    n_tests = 4 * 3 * 5 + 3 * 3
    print(f"\nContrasts reported in the primary analysis: {n_tests} (no multiplicity correction; exploratory).")
    values.write()


if __name__ == "__main__":
    main()
