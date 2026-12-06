"""R-2026-18 (finalizing draft R-2026-02): SDSS reference baselines under the exact DESI-transportable
definitions proposed for Paper IV.

Uses strictly frozen SDSS tables (z <= 0.0452; zero DESI galaxy data, Rule 5 strictly observed):
  - Positive control: GZ1 (E/S) <-> GZ DESI (SFSM >= 0.8 vs SFFDF >= 0.8) concordance bridge.
  - Contrast (i): GZ DESI smooth fraction (M_r <= -19.31) at <R_ij> = 150 kpc in 94-219 kpc
    (logistic regression with Paper II / Paper IV covariates, plus continuous SFSM sensitivity).
  - Contrast (ii): Parent-first isolation matrix (<R_ij> <= 450 kpc, N_elig >= 5, M_r <= -19.31)
    in GZ DESI smooth fraction (external-only - internal-only and isolated - non-isolated, plus
    continuous SFSM sensitivity).
  - Contrast (iii): Old-satellite Tractor ellipticity interaction Q x CG4 (D_n4000 >= 1.6,
    R_e >= 1.85 kpc, M_r <= -19.31, free SER/DEV/EXP) in both axis ellipticity
    e_axis = 2*eps/(1+eps) (Paper IV §6) and Tractor distortion eps = sqrt(e1^2+e2^2).
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd

from cg3 import paths
from cg3.latex_values import ValueStore
from cg3.zcompletion import nearest

sys.path.insert(0, str(paths.BRAINSTORM_DIR / "gemini_tests"))
from verif_donnees_gemini import ang_sep_rad, da_kpc

C_KMS = 299792.458
N_BOOT = 3999
SEED = 20261206
SMOOTH_CUT = 0.8
MR_MAX = -19.31
RE_MIN_KPC = 1.85
DN4000_MIN = 1.6


def gapper_sigma(z_vals: np.ndarray) -> float:
    """Beers et al. (1990) gapper line-of-sight velocity dispersion (km/s)."""
    z = np.sort(np.asarray(z_vals, dtype=float))
    n = len(z)
    if n < 2:
        return np.nan
    z_mean = float(np.mean(z))
    v = C_KMS * (z - z_mean) / (1.0 + z_mean)
    gaps = np.diff(v)
    i = np.arange(1, n, dtype=float)
    weights = i * (n - i)
    return float(np.sqrt(np.pi) / (n * (n - 1)) * np.sum(weights * gaps))


def fit_logistic_irls(
    X: np.ndarray,
    y: np.ndarray,
    weights: np.ndarray | None = None,
    max_iter: int = 40,
    tol: float = 1e-8,
    ridge: float = 1e-6,
) -> tuple[np.ndarray, bool]:
    """Fast weighted Newton-Raphson / IRLS logistic regression with internal column scaling."""
    n, k = X.shape
    w = np.ones(n, dtype=float) if weights is None else np.asarray(weights, dtype=float)
    active = w > 0
    Xa, ya, wa = X[active], y[active], w[active]
    if len(ya) <= k + 1 or np.unique(ya).size < 2:
        return np.full(k, np.nan), False

    # Standardize non-intercept columns internally for numerical conditioning (e.g. z in 0.005-0.045)
    means = np.zeros(k, dtype=float)
    scales = np.ones(k, dtype=float)
    if k > 1:
        means[1:] = np.average(Xa[:, 1:], axis=0, weights=wa)
        var = np.average((Xa[:, 1:] - means[1:]) ** 2, axis=0, weights=wa)
        scales[1:] = np.sqrt(var)
        if np.any(scales[1:] <= 1e-12):
            return np.full(k, np.nan), False
    Xs = np.ones_like(Xa)
    if k > 1:
        Xs[:, 1:] = (Xa[:, 1:] - means[1:]) / scales[1:]

    beta_s = np.zeros(k, dtype=float)
    p0 = float(np.clip(np.average(ya, weights=wa), 1e-4, 1.0 - 1e-4))
    beta_s[0] = np.log(p0 / (1.0 - p0))
    eye = np.eye(k, dtype=float)
    eye[0, 0] = 0.0

    for _ in range(max_iter):
        eta = np.clip(Xs @ beta_s, -30.0, 30.0)
        p = 1.0 / (1.0 + np.exp(-eta))
        wt = wa * np.maximum(p * (1.0 - p), 1e-9)
        grad = Xs.T @ (wa * (ya - p)) - ridge * (eye @ beta_s)
        hess = (Xs.T * wt) @ Xs + ridge * eye
        try:
            step = np.linalg.solve(hess, grad)
        except np.linalg.LinAlgError:
            return np.full(k, np.nan), False
        norm = float(np.linalg.norm(step))
        if norm > 10.0:
            step = step * (10.0 / norm)
        beta_s = beta_s + step
        if float(np.max(np.abs(step))) < tol:
            if not np.all(np.isfinite(beta_s)) or float(np.max(np.abs(beta_s))) > 30.0:
                return np.full(k, np.nan), False
            # Transform back to original predictor coordinates
            beta = np.zeros(k, dtype=float)
            if k > 1:
                beta[1:] = beta_s[1:] / scales[1:]
                beta[0] = beta_s[0] - float(np.dot(beta[1:], means[1:]))
            else:
                beta[0] = beta_s[0]
            return beta, True
    return np.full(k, np.nan), False


def ols_hc3(X: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Ordinary least squares coefficients and HC3 heteroscedasticity-robust SEs."""
    beta, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    if rank != X.shape[1]:
        raise ValueError("Rank-deficient OLS design matrix")
    xtx_inv = np.linalg.inv(X.T @ X)
    resid = y - X @ beta
    h = np.sum((X @ xtx_inv) * X, axis=1)
    scale = (resid / np.maximum(1.0 - h, 1e-6)) ** 2
    meat = (X.T * scale) @ X
    cov = xtx_inv @ meat @ xtx_inv
    return beta, np.sqrt(np.diag(cov))


def cohen_kappa(y1: np.ndarray, y2: np.ndarray) -> float:
    """Binary Cohen's kappa agreement statistic."""
    a = np.asarray(y1, dtype=bool)
    b = np.asarray(y2, dtype=bool)
    po = float(np.mean(a == b))
    p1 = float(np.mean(a))
    p2 = float(np.mean(b))
    pe = p1 * p2 + (1.0 - p1) * (1.0 - p2)
    return float((po - pe) / (1.0 - pe)) if pe < 1.0 else np.nan


def compute_core_kinematics_lum(cores: pd.DataFrame, pc: pd.DataFrame) -> pd.DataFrame:
    """Compute quartet total luminosity and gapper velocity dispersion sigma_4 from the 4 core members."""
    pc_idx = pc.drop_duplicates("objid").set_index("objid")[["z", "Lum"]]
    rows = []
    for r in cores.itertuples(index=False):
        ids = [r.bgg_objid, r.sat1_objid, r.sat2_objid, r.sat3_objid]
        zs = np.array([pc_idx.at[i, "z"] for i in ids], dtype=float)
        lums = np.array([pc_idx.at[i, "Lum"] for i in ids], dtype=float)
        sig = gapper_sigma(zs)
        ltot = float(np.sum(lums))
        rows.append({
            "Group": int(r.Group),
            "log_sigma4": np.log10(max(sig, 1.0)) if np.isfinite(sig) else np.nan,
            "log_ltot": np.log10(ltot) if np.isfinite(ltot) and ltot > 0 else np.nan,
        })
    return pd.DataFrame(rows)


def main() -> None:
    values = ValueStore("gemini_desi_baselines", source=__file__)

    cores = pd.read_csv(
        paths.PARENT_CORES,
        dtype={c: str for c in ("bgg_objid", "sat1_objid", "sat2_objid", "sat3_objid")},
    )
    sats = pd.read_csv(paths.PARENT_SATELLITES, dtype={"objid": str, "specobjid": str})
    pc = pd.read_csv(paths.PARENT_GALAXIES, dtype={"objid": str}, usecols=["objid", "RA_BGG", "Dec_BGG", "z", "Lum"])

    # Quartet kinematics & luminosity
    c_kin = compute_core_kinematics_lum(cores, pc)
    cores = cores.merge(c_kin, on="Group", validate="1:1")

    # Attach GZ DESI smooth/featured votes (< 3 arcsec)
    gz = pd.read_csv(paths.WP0_FETCHED / "gz_desi.tsv", sep="\t", comment="#", usecols=["RAJ2000", "DEJ2000", "SFSM", "SFFDF"])
    for col in ("RAJ2000", "DEJ2000", "SFSM", "SFFDF"):
        gz[col] = pd.to_numeric(gz[col], errors="coerce")
    gz = gz.dropna().reset_index(drop=True)
    idx, ok = nearest(sats.RA, sats.Dec, gz.RAJ2000, gz.DEJ2000, 3.0)
    sats["sfsm"] = np.where(ok, gz.SFSM.to_numpy(dtype=float)[idx], np.nan)
    sats["sffdf"] = np.where(ok, gz.SFFDF.to_numpy(dtype=float)[idx], np.nan)
    sats["gzd_decisive"] = (sats.sfsm >= SMOOTH_CUT) | (sats.sffdf >= SMOOTH_CUT)
    sats["gzd_smooth"] = np.where(sats.gzd_decisive, (sats.sfsm >= SMOOTH_CUT).astype(float), np.nan)

    # Attach Tractor DR9 parent shapes & MPA-JHU Dn4000
    tr = pd.read_csv(
        paths.TRACTOR_PARENT,
        dtype={"objid": str},
        usecols=["objid", "type", "shape_r", "shape_e1", "shape_e2", "fracflux_r"],
    )
    spec = pd.read_csv(paths.PAPER2_DATA / "galspecindx_dr12.csv", dtype={"specobjid": str}, usecols=["specobjid", "d4000_n"])
    spec["d4000_n"] = pd.to_numeric(spec["d4000_n"], errors="coerce")
    spec = spec.drop_duplicates("specobjid")

    s = sats.drop(columns=[c for c in sats.columns if c.startswith("tractor_")], errors="ignore")
    s = s.merge(pc[["objid", "RA_BGG", "Dec_BGG"]], on="objid", validate="1:1")
    s = s.merge(
        cores[[
            "Group", "rij", "zq", "n_elig", "logM180", "theta_ratio_dv",
            "in_isolation_domain", "internal", "external", "log_sigma4", "log_ltot",
        ]],
        on="Group",
        validate="m:1",
    )
    s = s.merge(tr, on="objid", how="left", validate="1:1")
    s = s.merge(spec, on="specobjid", how="left", validate="m:1")

    s["is_cg"] = s["sample"].eq("CG4").astype(float)
    s["log_rij"] = np.log10(s.rij.to_numpy(dtype=float))
    s["log_nelig"] = np.log10(s.n_elig.to_numpy(dtype=float))
    rbgg = ang_sep_rad(s.RA, s.Dec, s.RA_BGG, s.Dec_BGG) * da_kpc(s.zq)
    s["log_rbgg"] = np.log10(np.maximum(rbgg, 1.0))
    theta_r = np.where(np.isfinite(s.theta_ratio_dv), np.clip(s.theta_ratio_dv, 0.1, 10.0), 10.0)
    s["log_theta_nn"] = np.log10(theta_r)

    # Free Tractor shapes & both ellipticity conventions
    eps = np.hypot(s.shape_e1.to_numpy(dtype=float), s.shape_e2.to_numpy(dtype=float))
    free = s["type"].isin(["DEV", "EXP", "SER"]) & (s.shape_r > 0) & np.isfinite(eps) & (eps < 1.0)
    s["free_shape"] = free
    s["eps_tractor"] = np.where(free, eps, np.nan)
    s["e_axis"] = np.where(free, 2.0 * eps / (1.0 + eps), np.nan)
    s["re_kpc"] = np.where(free, s.shape_r.to_numpy(dtype=float) * (da_kpc(s.z.to_numpy(dtype=float)) / 206264.806), np.nan)

    # ------------------------------------------------------------------ 0. Positive control: GZ1 <-> GZ DESI bridge
    s_mr = s[s.M_r <= MR_MAX].copy()
    bridge = s_mr[s_mr.es_label.isin(["E", "S"]) & s_mr.gzd_decisive].copy()
    gz1_e = bridge.es_label.eq("E").to_numpy()
    gzd_s = bridge.gzd_smooth.eq(1.0).to_numpy()
    agree = float(np.mean(gz1_e == gzd_s))
    kappa = cohen_kappa(gz1_e, gzd_s)
    smooth_in_e = float(np.mean(gzd_s[gz1_e]))
    smooth_in_s = float(np.mean(gzd_s[~gz1_e]))
    mr_keep_win = float((s[s.in_window & s["sample"].isin(["CG4", "Control4C"])].M_r <= MR_MAX).mean())

    values.add_percent("desib_mr_keep_win", mr_keep_win, 1)
    values.add_count("desib_bridge_n", len(bridge))
    values.add_percent("desib_bridge_agree", agree, 1)
    values.add("desib_bridge_kappa", kappa, 2)
    values.add_percent("desib_bridge_smooth_in_e", smooth_in_e, 1)
    values.add_percent("desib_bridge_smooth_in_s", smooth_in_s, 1)

    print("=== 0. Positive Control: GZ1 (E/S) <-> GZ DESI (smooth/featured >= 0.8) Bridge (M_r <= -19.31) ===")
    print(f"  Window M_r <= -19.31 retention: {mr_keep_win:.1%}")
    print(f"  Dual-decisive satellites: N={len(bridge)} | exact agreement={agree:.1%}, kappa={kappa:.3f}, "
          f"P(smooth|GZ1 E)={smooth_in_e:.1%}, P(smooth|GZ1 S)={smooth_in_s:.1%}")

    # ------------------------------------------------------------------ 1. Contrast (i): Smooth fraction at 150 kpc
    c1_cols = ["is_cg", "log_rij", "log_mass", "z", "log_ltot", "log_sigma4"]
    w1_base = s_mr[s_mr.in_window & s_mr["sample"].isin(["CG4", "Control4C"])].copy()
    w1_dec = w1_base[w1_base.gzd_decisive].dropna(subset=["gzd_smooth", *c1_cols]).reset_index(drop=True)
    w1_cont = w1_base.dropna(subset=["sfsm", *c1_cols]).reset_index(drop=True)

    def make_c1_design(df: pd.DataFrame, is_cg_override: float | None = None, log_rij_override: float | None = None) -> np.ndarray:
        cg = df["is_cg"].to_numpy(dtype=float) if is_cg_override is None else np.full(len(df), is_cg_override)
        lrij = (
            df["log_rij"].to_numpy(dtype=float) - np.log10(150.0)
            if log_rij_override is None
            else np.full(len(df), log_rij_override - np.log10(150.0))
        )
        return np.column_stack([
            np.ones(len(df)),
            cg,
            lrij,
            cg * lrij,
            df["log_mass"].to_numpy(dtype=float),
            df["z"].to_numpy(dtype=float),
            df["log_ltot"].to_numpy(dtype=float),
            df["log_sigma4"].to_numpy(dtype=float),
        ])

    X1 = make_c1_design(w1_dec)
    y1 = w1_dec["gzd_smooth"].to_numpy(dtype=float)
    beta1, ok1 = fit_logistic_irls(X1, y1)
    if not ok1:
        raise RuntimeError("Contrast (i) logistic regression failed")

    cg_sub = w1_dec[w1_dec.is_cg == 1.0].reset_index(drop=True)
    X_cg_150 = make_c1_design(cg_sub, is_cg_override=1.0, log_rij_override=np.log10(150.0))
    X_ct_150 = make_c1_design(cg_sub, is_cg_override=0.0, log_rij_override=np.log10(150.0))

    def std_diff_150(beta: np.ndarray) -> float:
        p_cg = 1.0 / (1.0 + np.exp(-np.clip(X_cg_150 @ beta, -30.0, 30.0)))
        p_ct = 1.0 / (1.0 + np.exp(-np.clip(X_ct_150 @ beta, -30.0, 30.0)))
        return float(np.mean(p_cg - p_ct))

    est1 = std_diff_150(beta1)
    hosts1 = pd.Index(w1_dec.Group.unique())
    hpos1 = hosts1.get_indexer(w1_dec.Group.to_numpy())
    draws1 = np.random.default_rng(SEED).multinomial(len(hosts1), np.full(len(hosts1), 1.0 / len(hosts1)), size=N_BOOT)
    boot1 = np.full(N_BOOT, np.nan)
    fail1 = 0
    for b in range(N_BOOT):
        wt = draws1[b, hpos1].astype(float)
        bb, okb = fit_logistic_irls(X1, y1, weights=wt)
        if okb:
            boot1[b] = std_diff_150(bb)
        else:
            fail1 += 1
    lo1, hi1 = [float(x) for x in np.nanquantile(boot1, [0.025, 0.975])]

    # Continuous SFSM sensitivity (OLS at 150 kpc, same design)
    X1c = make_c1_design(w1_cont)
    y1c = w1_cont["sfsm"].to_numpy(dtype=float)
    beta1c, _, _, _ = np.linalg.lstsq(X1c, y1c, rcond=None)
    est1c = float(beta1c[1])  # centered at log10(150), so beta[1] is exact CG4 - Control4C at 150 kpc!
    hosts1c = pd.Index(w1_cont.Group.unique())
    hpos1c = hosts1c.get_indexer(w1_cont.Group.to_numpy())
    draws1c = np.random.default_rng(SEED + 10).multinomial(
        len(hosts1c), np.full(len(hosts1c), 1.0 / len(hosts1c)), size=N_BOOT
    )
    boot1c = np.full(N_BOOT, np.nan)
    for b in range(N_BOOT):
        wt = draws1c[b, hpos1c].astype(float)
        sw = np.sqrt(wt)
        bb, _, rank, _ = np.linalg.lstsq(X1c * sw[:, None], y1c * sw, rcond=None)
        if rank == X1c.shape[1]:
            boot1c[b] = bb[1]
    lo1c, hi1c = [float(x) for x in np.nanquantile(boot1c, [0.025, 0.975])]

    values.add_count("desib_c1_n", len(w1_dec))
    values.add_count("desib_c1_cg_n", int(w1_dec.is_cg.sum()))
    values.add_count("desib_c1_ctrl_n", int((1 - w1_dec.is_cg).sum()))
    values.add_count("desib_c1_hosts", len(hosts1))
    values.add_count("desib_c1_fail", fail1)
    values.add_estimate("desib_c1_smooth_150", est1, lo1, hi1, 1, scale=100.0)
    values.add_count("desib_c1_cont_n", len(w1_cont))
    values.add_estimate("desib_c1_sfsm_150", est1c, lo1c, hi1c, 1, scale=100.0)

    print("\n=== 1. Paper IV Contrast (i): GZ DESI smooth at 150 kpc (94-219 kpc, M_r <= -19.31) ===")
    print(f"  Decisive smooth (>=0.8): N={len(w1_dec)} ({int(w1_dec.is_cg.sum())} CG4, "
          f"{int((1-w1_dec.is_cg).sum())} Ctrl4C, {len(hosts1)} hosts, fail={fail1}): "
          f"{est1*100:+.1f} [{lo1*100:+.1f}, {hi1*100:+.1f}] pts")
    print(f"  Continuous SFSM (N={len(w1_cont)}): {est1c*100:+.1f} [{lo1c*100:+.1f}, {hi1c*100:+.1f}] pts")

    # ------------------------------------------------------------------ 2. Contrast (ii): Parent-first isolation in GZ DESI
    iso_s = s_mr[s_mr.in_isolation_domain].copy()
    per_core_dec = (
        iso_s[iso_s.gzd_decisive]
        .groupby("Group", as_index=False)["gzd_smooth"]
        .mean()
        .rename(columns={"gzd_smooth": "smooth_frac"})
    )
    per_core_cont = (
        iso_s.dropna(subset=["sfsm"])
        .groupby("Group", as_index=False)["sfsm"]
        .mean()
        .rename(columns={"sfsm": "sfsm_mean"})
    )
    iso_c = cores[cores.in_isolation_domain].copy()
    iso_c["log_rij"] = np.log10(iso_c.rij.to_numpy(dtype=float))
    iso_c["log_nelig"] = np.log10(iso_c.n_elig.to_numpy(dtype=float))
    iso_c["int_f"] = iso_c["internal"].astype(float)
    iso_c["ext_f"] = iso_c["external"].astype(float)
    iso_c["int_x_ext"] = iso_c["int_f"] * iso_c["ext_f"]

    def run_iso_model(frame: pd.DataFrame, y_col: str, seed_off: int) -> dict[str, tuple[float, float, float]]:
        df = frame.dropna(subset=[y_col, "log_rij", "log_nelig", "logM180"]).reset_index(drop=True)
        # 4-cell model: baseline = internal-only (int=1, ext=0) so coefs directly give 00-10, 01-10, 11-10!
        is_00 = ((df.int_f == 0) & (df.ext_f == 0)).astype(float).to_numpy()
        is_01 = ((df.int_f == 0) & (df.ext_f == 1)).astype(float).to_numpy()
        is_11 = ((df.int_f == 1) & (df.ext_f == 1)).astype(float).to_numpy()
        cov = df[["log_rij", "log_nelig", "logM180"]].to_numpy(dtype=float)
        X4 = np.column_stack([np.ones(len(df)), is_01, is_00, is_11, cov])
        y = df[y_col].to_numpy(dtype=float)
        b4, se4 = ols_hc3(X4, y)

        # Binary isolated (00) vs non-isolated
        X2 = np.column_stack([np.ones(len(df)), is_00, cov])
        b2, se2 = ols_hc3(X2, y)

        # Host bootstrap (1 row = 1 host)
        rng = np.random.default_rng(SEED + seed_off)
        draws = rng.multinomial(len(df), np.full(len(df), 1.0 / len(df)), size=N_BOOT)
        b_ext = np.full(N_BOOT, np.nan)
        b_iso = np.full(N_BOOT, np.nan)
        for b in range(N_BOOT):
            sw = np.sqrt(draws[b].astype(float))
            c4, _, r4, _ = np.linalg.lstsq(X4 * sw[:, None], y * sw, rcond=None)
            if r4 == X4.shape[1]:
                b_ext[b] = c4[1]
            c2, _, r2, _ = np.linalg.lstsq(X2 * sw[:, None], y * sw, rcond=None)
            if r2 == X2.shape[1]:
                b_iso[b] = c2[1]
        return {
            "n": len(df),
            "n_00": int(is_00.sum()),
            "n_01": int(is_01.sum()),
            "ext_hc3": (float(b4[1]), float(b4[1] - 1.96 * se4[1]), float(b4[1] + 1.96 * se4[1])),
            "ext_boot": (float(b4[1]), float(np.nanquantile(b_ext, 0.025)), float(np.nanquantile(b_ext, 0.975))),
            "iso_boot": (float(b2[1]), float(np.nanquantile(b_iso, 0.025)), float(np.nanquantile(b_iso, 0.975))),
        }

    iso_dec = iso_c.merge(per_core_dec, on="Group", how="inner")
    iso_cont = iso_c.merge(per_core_cont, on="Group", how="inner")
    res_dec = run_iso_model(iso_dec, "smooth_frac", 20)
    res_cont = run_iso_model(iso_cont, "sfsm_mean", 30)

    values.add_count("desib_c2_cores", res_dec["n"])
    values.add_count("desib_c2_ext_only", res_dec["n_01"])
    values.add_count("desib_c2_iso_only", res_dec["n_00"])
    values.add_estimate("desib_c2_ext_vs_int", *res_dec["ext_boot"], 1, scale=100.0)
    values.add_estimate("desib_c2_ext_vs_int_hc3", *res_dec["ext_hc3"], 1, scale=100.0)
    values.add_estimate("desib_c2_iso_vs_noniso", *res_dec["iso_boot"], 1, scale=100.0)
    values.add_count("desib_c2_cont_cores", res_cont["n"])
    values.add_count("desib_c2_cont_ext_only", res_cont["n_01"])
    values.add_estimate("desib_c2_sfsm_ext_vs_int", *res_cont["ext_boot"], 1, scale=100.0)

    # Cost of the binary 0.8 cut: fraction of the continuous sample it discards and CI-width ratio
    c1_drop = 1.0 - len(w1_dec) / len(w1_cont)
    c2_drop = 1.0 - res_dec["n"] / res_cont["n"]
    c1_width = (hi1 - lo1) / (hi1c - lo1c)
    c2_width = (res_dec["ext_boot"][2] - res_dec["ext_boot"][1]) / (res_cont["ext_boot"][2] - res_cont["ext_boot"][1])
    values.add_percent("desib_c1_drop", c1_drop, 0)
    values.add_percent("desib_c2_drop", c2_drop, 0)
    values.add("desib_c1_width_ratio", c1_width, 1)
    values.add("desib_c2_width_ratio", c2_width, 1)

    print("\n=== 2. Paper IV Contrast (ii): Parent-first isolation in GZ DESI smooth (M_r <= -19.31) ===")
    e, lo, hi = res_dec["ext_boot"]
    eh, loh, hih = res_dec["ext_hc3"]
    ei, loi, hii = res_dec["iso_boot"]
    ec, loc, hic = res_cont["ext_boot"]
    print(f"  Decisive smooth (N={res_dec['n']} cores, {res_dec['n_01']} ext-only, {res_dec['n_00']} iso):")
    print(f"    Ext-only - Int-only (boot): {e*100:+.1f} [{lo*100:+.1f}, {hi*100:+.1f}] pts "
          f"| HC3: {eh*100:+.1f} [{loh*100:+.1f}, {hih*100:+.1f}] pts")
    print(f"    Iso - Non-iso (boot):       {ei*100:+.1f} [{loi*100:+.1f}, {hii*100:+.1f}] pts")
    print(f"  Continuous SFSM (N={res_cont['n']} cores, {res_cont['n_01']} ext-only): Ext-only - Int-only = "
          f"{ec*100:+.1f} [{loc*100:+.1f}, {hic*100:+.1f}] pts")
    print(f"  Binary cut discards {c1_drop:.1%} of window satellites (CI {c1_width:.1f}x wider) "
          f"and {c2_drop:.1%} of isolation cores (CI {c2_width:.1f}x wider)")

    # ------------------------------------------------------------------ 3. Contrast (iii): Old-satellite ellipticity interaction
    c3_covs = ["log_rij", "log_mass", "log_nelig", "logM180", "log_rbgg", "z", "log_theta_nn"]
    w3 = s_mr[
        s_mr.in_window
        & s_mr["sample"].isin(["CG4", "Control4C"])
        & s_mr.free_shape
        & (s_mr.re_kpc >= RE_MIN_KPC)
        & np.isfinite(s_mr.d4000_n)
    ].dropna(subset=["e_axis", "eps_tractor", *c3_covs]).reset_index(drop=True)
    w3["q_old"] = (w3.d4000_n >= DN4000_MIN).astype(float)

    # Exact Paper IV §7 full interaction model: e ~ Q * (CG4 + all 7 covariates)
    base_terms = np.column_stack([w3["is_cg"].to_numpy(dtype=float), w3[c3_covs].to_numpy(dtype=float)])
    q_vec = w3["q_old"].to_numpy(dtype=float)
    X3 = np.column_stack([np.ones(len(w3)), q_vec, base_terms, q_vec[:, None] * base_terms])
    # Column indices: 0=1, 1=Q, 2=CG4 (young), 3..9=covs, 10=Q:CG4 (interaction!)
    hosts3 = pd.Index(w3.Group.unique())
    hpos3 = hosts3.get_indexer(w3.Group.to_numpy())
    draws3 = np.random.default_rng(SEED + 40).multinomial(
        len(hosts3), np.full(len(hosts3), 1.0 / len(hosts3)), size=N_BOOT
    )

    values.add_count("desib_c3_n", len(w3))
    values.add_count("desib_c3_hosts", len(hosts3))
    values.add_count("desib_c3_old_cg", int(((w3.q_old == 1) & (w3.is_cg == 1)).sum()))
    values.add_count("desib_c3_old_ctrl", int(((w3.q_old == 1) & (w3.is_cg == 0)).sum()))

    print("\n=== 3. Paper IV Contrast (iii): Old-satellite ellipticity interaction (D_n4000>=1.6, R_e>=1.85 kpc, M_r<=-19.31) ===")
    print(f"  N={len(w3)} satellites in {len(hosts3)} hosts "
          f"(old CG4={int(((w3.q_old==1)&(w3.is_cg==1)).sum())}, old Ctrl4C={int(((w3.q_old==1)&(w3.is_cg==0)).sum())})")

    for tag, ycol in (("eaxis", "e_axis"), ("eps", "eps_tractor")):
        y = w3[ycol].to_numpy(dtype=float)
        b0, _, rank0, _ = np.linalg.lstsq(X3, y, rcond=None)
        if rank0 != X3.shape[1]:
            raise RuntimeError(f"Rank-deficient Contrast (iii) model on {ycol}")
        est_int = float(b0[10])
        est_old = float(b0[2] + b0[10])  # CG4 - Control4C among old satellites
        b_int = np.full(N_BOOT, np.nan)
        b_old = np.full(N_BOOT, np.nan)
        fail3 = 0
        for b in range(N_BOOT):
            sw = np.sqrt(draws3[b, hpos3].astype(float))
            bb, _, rnk, _ = np.linalg.lstsq(X3 * sw[:, None], y * sw, rcond=None)
            if rnk == X3.shape[1]:
                b_int[b] = bb[10]
                b_old[b] = bb[2] + bb[10]
            else:
                fail3 += 1
        lo_i, hi_i = [float(x) for x in np.nanquantile(b_int, [0.025, 0.975])]
        lo_o, hi_o = [float(x) for x in np.nanquantile(b_old, [0.025, 0.975])]
        values.add_estimate(f"desib_c3_{tag}_int", est_int, lo_i, hi_i, 3)
        values.add_estimate(f"desib_c3_{tag}_old", est_old, lo_o, hi_o, 3)
        values.add_count(f"desib_c3_{tag}_fail", fail3)
        print(f"  {tag:5s} | QxCG4 interaction: {est_int:+.3f} [{lo_i:+.3f}, {hi_i:+.3f}] | "
              f"Old CG4-Ctrl4C: {est_old:+.3f} [{lo_o:+.3f}, {hi_o:+.3f}] (fail={fail3})")

    values.write()


if __name__ == "__main__":
    main()
