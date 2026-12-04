"""Membership and descriptive counts for the registered SDSS core census."""

import pandas as pd


def select_members(pc):
    """Choose one core per eligible host, before consulting historical membership."""
    eligible = pc.loc[pc.Group.ne(3688) & pc.M_r.le(pc.M_BGG + 3)].sort_values(["Group", "rank_dist"])
    if eligible.duplicated(["Group", "rank_dist"]).any() or not eligible.objid.is_unique:
        raise ValueError("Non-unique distance ranks or member IDs in PC")
    members = eligible.groupby("Group").head(4).copy()
    members["core_rank"] = members.groupby("Group").cumcount() + 1
    counts = eligible.groupby("Group").size().rename("n_elig")
    if len(counts) != pc.Group[pc.Group.ne(3688)].nunique() or counts.lt(4).any():
        raise ValueError("A parent host has fewer than four eligible galaxies")
    bgg = members[members.core_rank.eq(1)]
    if not (bgg.rank_M.eq(1) & bgg.dist2BGG.eq(0) & bgg.M_r.eq(bgg.M_BGG)).all():
        raise ValueError("First eligible galaxy is not the BGG")
    return members, counts


def historical_membership(members, archive):
    """Identify exact quartets and retain the strongest partial overlap(s) for audit."""
    if archive.duplicated(["quartet_uid", "objid"]).any() or not archive.groupby("quartet_uid").size().eq(4).all():
        raise ValueError("Historical quartets must have four distinct members")
    shared = members[["Group", "objid"]].merge(archive[["quartet_uid", "objid"]], on="objid")
    counts = shared.groupby(["Group", "quartet_uid"]).size().rename("n").reset_index()
    best = counts[counts.n == counts.groupby("Group").n.transform("max")]
    rows = best.groupby("Group").agg(overlap_uids=("quartet_uid", "|".join), overlap_n=("n", "first"))
    exact = best[best.n.eq(4)].set_index("Group")
    if not exact.index.is_unique:
        raise ValueError("Several historical quartets match the same four IDs")
    samples = archive[["quartet_uid", "sample"]].drop_duplicates().set_index("quartet_uid")
    rows["exact_uid"] = exact.quartet_uid
    rows = rows.reindex(pd.Index(members.Group.unique(), name="Group"))
    rows["sample"] = rows.exact_uid.map(samples["sample"]).fillna("unmatched")
    rows["overlap_n"] = rows.overlap_n.fillna(0).astype(int)
    return rows


def radio_associations(members, sources, source_id, velocity, mass):
    """Return unique (host, optical anchor, radio ID) candidates in the frozen cones."""
    targets = members.loc[members.coord_key.notna(), ["Group", "objid", "coord_key", "zobs"]]
    pairs = targets.merge(
        sources.dropna(subset=[source_id, mass]), left_on="coord_key", right_on="_1", validate="1:m")
    keep = pairs["_r"].between(0, 90) & (pairs[velocity] - 299792.458 * pairs.zobs).abs().le(300)
    return pairs.loc[keep, ["Group", "objid", source_id]].drop_duplicates()


def census_tables(cores, satellites):
    """Count marginal availability, the primary complete cases, and isolation support."""
    rows = []
    for domain, selected in (("all", cores), ("window", cores[cores.in_window])):
        for sample, q in selected.groupby("sample"):
            s = satellites[satellites.Group.isin(q.index)]
            rows.append(dict(domain=domain, sample=sample, cores=len(q), satellites=len(s),
                             spectra=s.has_spec_z.sum(), mass=s.log_mass.notna().sum(),
                             gz_target=s.coord_target.sum(), gz=s.disturbance.notna().sum(),
                             spec_mass=(s.has_spec_z & s.log_mass.notna()).sum(),
                             primary=s.primary_complete.sum(), primary_hosts=s.loc[s.primary_complete, "Group"].nunique(),
                             tractor_target=s.tractor_target.sum(), tractor=s.tractor_shape.sum(),
                             radio_target_members=q.n_coord_target.sum(), radio_target_cores=q.n_coord_target.eq(4).sum(),
                             alfalfa_candidate_cores=q.n_alfalfa.gt(0).sum(),
                             fashi_candidate_cores=q.n_fashi.gt(0).sum()))
    domain = cores[cores.in_isolation_domain]
    cells = domain.groupby(["internal", "external"]).agg(
        cores=("sample", "size"), with_es=("n_es", lambda n: n.gt(0).sum()))
    cells = cells.reindex(pd.MultiIndex.from_product([[0, 1], [0, 1]], names=cells.index.names), fill_value=0)
    return pd.DataFrame(rows), cells.reset_index()
