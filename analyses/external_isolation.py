"""R-2026-21: Descriptive characterisation of the 22 external-only isolation cores.

Inspects the 489 frozen parent cores in the isolation domain (<R_ij> <= 450 kpc,
N_elig >= 5), comparing the 22 external-only cores (internal=0, external=1) against
the other three isolation cells and characterising the disqualifying external
Lim+17 neighbours (separation, velocity offset, host halo mass, richness, and known
cluster associations).
"""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from cg3 import paths
from cg3.latex_values import ValueStore, write_text_atomic
from cg3.optical import sky_vectors
from cg3.p30_origin import MEMBER_COLUMNS
from cg3.zcompletion import C_KMS

sys.path.insert(0, str(paths.BRAINSTORM_DIR / "gemini_tests"))
from verif_donnees_gemini import da_kpc


def load_lim_groups() -> pd.DataFrame:
    """Parse Lim+17 group table (handling optional known cluster name column)."""
    rows = []
    with open(paths.LIM_GROUPS, encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if not parts[0].isdigit():
                continue
            rows.append(
                dict(
                    lim_group=int(parts[0]),
                    cen_id=int(parts[1]),
                    grp_ra=float(parts[2]),
                    grp_dec=float(parts[3]),
                    grp_z=float(parts[4]),
                    grp_logmh=float(parts[5]),
                    grp_nmem=int(parts[6]),
                    known_as=parts[9] if len(parts) >= 10 else "",
                )
            )
    return pd.DataFrame(rows).set_index("lim_group")


def main() -> None:
    values = ValueStore("gemini_external_isolation", source=__file__)

    cores = pd.read_csv(paths.PARENT_CORES, dtype=dict.fromkeys(MEMBER_COLUMNS, str))
    dom = cores[cores["in_isolation_domain"]].copy().reset_index(drop=True)
    lim_groups = load_lim_groups()

    # Verify scale offset between cores.logM180 (Planck15 Msun) and LIM_GROUPS log_mh (Msun/h).
    dom["core_logmh"] = dom["Group"].map(lim_groups["grp_logmh"])
    dom["core_nmem"] = dom["Group"].map(lim_groups["grp_nmem"])
    h_offset = float(np.nanmedian(dom["logM180"] - dom["core_logmh"]))
    print(f"Scale check median(cores.logM180 - lim_groups.log_mh) = {h_offset:+.4f} dex (expected -log10(h) ~ +0.169)")

    # 1. Compare core properties across the four isolation cells.
    print("\n=== 1. Isolation-domain core properties (N=489, <R_ij> <= 450 kpc, N_elig >= 5) ===")
    cells = [
        ("iso", (dom["internal"] == 0) & (dom["external"] == 0), "None (isolated)"),
        ("ext", (dom["internal"] == 0) & (dom["external"] == 1), "External only"),
        ("int", (dom["internal"] == 1) & (dom["external"] == 0), "Internal only"),
        ("both", (dom["internal"] == 1) & (dom["external"] == 1), "Both"),
    ]
    for tag, mask, label in cells:
        sub = dom.loc[mask]
        n = len(sub)
        med_m = float(sub["logM180"].median())
        med_n = float(sub["n_elig"].median())
        med_rij = float(sub["rij"].median())
        med_th = float(sub["theta_G_arcsec"].median())
        n_cg4 = int(sub["sample"].eq("CG4").sum())
        values.add_count(f"extiso_{tag}_n", n)
        values.add(f"extiso_{tag}_logm_med", med_m, 2)
        values.add(f"extiso_{tag}_nelig_med", med_n, 1)
        values.add(f"extiso_{tag}_rij_med", med_rij, 1)
        values.add_count(f"extiso_{tag}_cg4_n", n_cg4)
        print(
            f"  {label:16s} (N={n:3d}, CG4={n_cg4:2d}): "
            f"med logM180={med_m:.2f}, med N_elig={med_n:.1f}, "
            f"med Rij={med_rij:.1f} kpc, med theta_G={med_th:.0f}\""
        )

    # 2. Identify exact disqualifying external neighbours for the 22 external-only cores.
    ext_cores = dom[(dom["internal"] == 0) & (dom["external"] == 1)].copy().reset_index(drop=True)
    if len(ext_cores) != 22:
        raise ValueError(f"Expected 22 external-only cores, found {len(ext_cores)}")

    lim = pd.read_csv(
        paths.LIM_GALAXIES,
        sep=r"\s+",
        comment="#",
        header=None,
        usecols=[1, 2, 3, 4, 7, 10, 12],
        dtype={1: str},
    )
    lim.columns = ["objid", "lim_host", "ra", "dec", "zcmb", "zsrc", "logL"]
    lim = lim.loc[lim["zcmb"].le(0.06)].reset_index(drop=True)
    obj_to_logL = dict(zip(lim["objid"], lim["logL"]))

    xyz = sky_vectors(lim["ra"].to_numpy(dtype=float), lim["dec"].to_numpy(dtype=float))
    tree = cKDTree(xyz)
    centres = sky_vectors(ext_cores["RA_c"].to_numpy(dtype=float), ext_cores["Dec_c"].to_numpy(dtype=float))
    radii = 2.0 * np.sin(1.5 * ext_cores["theta_G_arcsec"].to_numpy(dtype=float) / 206264.8)
    cand_lists = tree.query_ball_point(centres, radii)

    per_core_rows = []
    all_nb_rows = []
    for row, idxs in zip(ext_cores.itertuples(index=False), cand_lists):
        mids = frozenset(str(getattr(row, col)) for col in MEMBER_COLUMNS)
        cand = lim.iloc[idxs].copy()
        dv = np.abs(C_KMS * (cand["zcmb"].to_numpy(dtype=float) - row.zq) / (1.0 + row.zq))
        cut = max(obj_to_logL[o] for o in mids) - 1.2
        kept = cand.loc[(~cand["objid"].isin(mids)) & (cand["logL"] >= cut) & (dv <= 1000.0)].copy()
        kept["dv"] = dv[(~cand["objid"].isin(mids)) & (cand["logL"] >= cut) & (dv <= 1000.0)]
        kept_ext = kept.loc[kept["lim_host"].ne(row.Group)].copy()
        if kept_ext.empty:
            raise ValueError(f"External-only core Lim {row.Group} yielded 0 external neighbours")

        # Exact angular separation from core centre
        c_vec = sky_vectors(np.array([row.RA_c]), np.array([row.Dec_c]))[0]
        n_vec = sky_vectors(kept_ext["ra"].to_numpy(dtype=float), kept_ext["dec"].to_numpy(dtype=float))
        chords = np.linalg.norm(n_vec - c_vec, axis=1)
        ang_rad = 2.0 * np.arcsin(np.clip(chords / 2.0, 0.0, 1.0))
        theta_arcsec = np.rad2deg(ang_rad) * 3600.0
        rp_kpc = ang_rad * float(da_kpc(row.zq))
        kept_ext["theta_ratio"] = theta_arcsec / float(row.theta_G_arcsec)
        kept_ext["rp_kpc"] = rp_kpc
        kept_ext["ext_logmh"] = kept_ext["lim_host"].map(lim_groups["grp_logmh"])
        kept_ext["ext_logm180"] = kept_ext["ext_logmh"] + h_offset
        kept_ext["ext_nmem"] = kept_ext["lim_host"].map(lim_groups["grp_nmem"])
        kept_ext["ext_known_as"] = kept_ext["lim_host"].map(lim_groups["known_as"]).fillna("")
        kept_ext["is_spec"] = ~kept_ext["zsrc"].isin([3, 4])
        kept_ext = kept_ext.sort_values("theta_ratio")

        # Record nearest external neighbour and most-massive external host per core.
        nearest_nb = kept_ext.iloc[0]
        max_host_logm180 = float(kept_ext["ext_logm180"].max())
        max_host_nmem = int(kept_ext["ext_nmem"].max())
        known_names = sorted({n for n in kept_ext["ext_known_as"] if n})

        per_core_rows.append(
            dict(
                Group=int(row.Group),
                sample=str(row.sample),
                in_window=bool(row.in_window),
                core_logm180=float(row.logM180),
                core_nelig=int(row.n_elig),
                core_rij=float(row.rij),
                n_ext_nb=len(kept_ext),
                n_ext_hosts=int(kept_ext["lim_host"].nunique()),
                nearest_theta_ratio=float(nearest_nb["theta_ratio"]),
                nearest_rp_kpc=float(nearest_nb["rp_kpc"]),
                nearest_dv=float(nearest_nb["dv"]),
                nearest_ext_logm180=float(nearest_nb["ext_logm180"]),
                nearest_ext_nmem=int(nearest_nb["ext_nmem"]),
                max_ext_logm180=max_host_logm180,
                max_ext_nmem=max_host_nmem,
                has_more_massive_host=bool(max_host_logm180 > float(row.logM180)),
                has_massive_135=bool(max_host_logm180 >= 13.5),
                has_cluster_140=bool(max_host_logm180 >= 14.0),
                only_singleton=bool(max_host_nmem == 1),
                all_spec=bool(kept_ext["is_spec"].all()),
                any_spec=bool(kept_ext["is_spec"].any()),
                known_as=",".join(known_names),
            )
        )
        for nb in kept_ext.itertuples(index=False):
            all_nb_rows.append(
                dict(
                    core_Group=int(row.Group),
                    ext_objid=str(nb.objid),
                    ext_host=int(nb.lim_host),
                    theta_ratio=float(nb.theta_ratio),
                    rp_kpc=float(nb.rp_kpc),
                    dv=float(nb.dv),
                    ext_logm180=float(nb.ext_logm180),
                    ext_nmem=int(nb.ext_nmem),
                    is_spec=bool(nb.is_spec),
                    known_as=str(nb.ext_known_as),
                )
            )

    pc_df = pd.DataFrame(per_core_rows)
    nb_df = pd.DataFrame(all_nb_rows)

    print("\n=== 2. Disqualifying external neighbours of the 22 external-only cores ===")
    print(f"  Total external neighbours across 22 cores: {len(nb_df)} (median {pc_df['n_ext_nb'].median():.1f}/core, "
          f"max {pc_df['n_ext_nb'].max()})")
    print(f"  Cores with >=1 spectroscopic external neighbour: {int(pc_df['any_spec'].sum())}/22")
    print(f"  Nearest external neighbour: median theta/theta_G = {pc_df['nearest_theta_ratio'].median():.2f} "
          f"(IQR [{pc_df['nearest_theta_ratio'].quantile(0.25):.2f}, {pc_df['nearest_theta_ratio'].quantile(0.75):.2f}]), "
          f"median r_p = {pc_df['nearest_rp_kpc'].median():.0f} kpc, "
          f"median |dv| = {pc_df['nearest_dv'].median():.0f} km/s")
    print(f"  Most massive external neighbour host per core: median logM180 = {pc_df['max_ext_logm180'].median():.2f} "
          f"(IQR [{pc_df['max_ext_logm180'].quantile(0.25):.2f}, {pc_df['max_ext_logm180'].quantile(0.75):.2f}]), "
          f"median N_mem = {pc_df['max_ext_nmem'].median():.1f}")
    print(f"  Cores near a MORE massive external halo (logM_ext > logM_core): {int(pc_df['has_more_massive_host'].sum())}/22 "
          f"({pc_df['has_more_massive_host'].mean():.1%})")
    print(f"  Cores near a massive group/cluster (logM_ext >= 13.5): {int(pc_df['has_massive_135'].sum())}/22 "
          f"({pc_df['has_massive_135'].mean():.1%}); >= 14.0: {int(pc_df['has_cluster_140'].sum())}/22 "
          f"({pc_df['has_cluster_140'].mean():.1%})")
    print(f"  Cores disqualified solely by singleton(s) (N_mem == 1): {int(pc_df['only_singleton'].sum())}/22 "
          f"({pc_df['only_singleton'].mean():.1%})")
    # Added after reading the per-core table (descriptive): how marginal the disqualifications are.
    n_single_nb = int(pc_df["n_ext_nb"].eq(1).sum())
    n_outer_ring = int(pc_df["nearest_theta_ratio"].gt(2.5).sum())
    print(f"  Cores with a single external neighbour: {n_single_nb}/22")
    print(f"  Cores whose external neighbours all lie beyond 2.5 theta_G: {n_outer_ring}/22")
    known_hits = pc_df[pc_df["known_as"] != ""]
    if not known_hits.empty:
        print("  Known cluster associations:", dict(zip(known_hits["Group"], known_hits["known_as"])))

    print("\n  Per-core summary (sorted by max_ext_logm180 desc):")
    cols = ["Group", "core_logm180", "core_nelig", "core_rij", "n_ext_nb",
            "nearest_theta_ratio", "nearest_rp_kpc", "nearest_dv", "max_ext_logm180", "max_ext_nmem", "known_as"]
    print(pc_df.sort_values("max_ext_logm180", ascending=False)[cols].to_string(index=False))

    # Record headline values
    values.add_count("extiso_nb_total", len(nb_df))
    values.add_count("extiso_any_spec_n", int(pc_df["any_spec"].sum()))
    values.add("extiso_near_ratio_med", float(pc_df["nearest_theta_ratio"].median()), 2)
    values.add_count("extiso_near_rp_med", int(round(float(pc_df["nearest_rp_kpc"].median()))))
    values.add_count("extiso_near_dv_med", int(round(float(pc_df["nearest_dv"].median()))))
    values.add("extiso_max_ext_logm_med", float(pc_df["max_ext_logm180"].median()), 2)
    values.add("extiso_max_ext_logm_q25", float(pc_df["max_ext_logm180"].quantile(0.25)), 2)
    values.add("extiso_max_ext_logm_q75", float(pc_df["max_ext_logm180"].quantile(0.75)), 2)
    values.add_count("extiso_more_massive_n", int(pc_df["has_more_massive_host"].sum()))
    values.add_percent("extiso_more_massive_pct", float(pc_df["has_more_massive_host"].mean()), 0)
    values.add_count("extiso_massive_135_n", int(pc_df["has_massive_135"].sum()))
    values.add_percent("extiso_massive_135_pct", float(pc_df["has_massive_135"].mean()), 0)
    values.add_count("extiso_cluster_140_n", int(pc_df["has_cluster_140"].sum()))
    values.add_count("extiso_singleton_n", int(pc_df["only_singleton"].sum()))
    values.add_percent("extiso_singleton_pct", float(pc_df["only_singleton"].mean()), 0)
    values.add_count("extiso_single_nb_n", n_single_nb)
    values.add_count("extiso_outer_ring_n", n_outer_ring)

    out_csv = paths.OUTPUT_DIR / "isolation" / "external_only_cores.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    write_text_atomic(out_csv, pc_df.to_csv(index=False))
    values.write()


if __name__ == "__main__":
    main()
