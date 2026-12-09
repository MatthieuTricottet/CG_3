"""Unit tests for R-2026-21 external-only isolation helpers."""

from __future__ import annotations

from analyses.external_isolation import load_lim_groups


def test_load_lim_groups_parses_known_clusters_and_skips_header_continuations():
    df = load_lim_groups()
    assert 1 in df.index
    assert df.loc[1, "known_as"] == "Coma"
    assert df.loc[1, "grp_nmem"] > 500
    assert 0 not in df.index
