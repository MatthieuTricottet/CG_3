"""Unit tests for cg3.paths: project-root discovery and the layout constants."""

from __future__ import annotations

import pytest

from cg3 import paths


def make_checkout(root):
    """Create the two markers of a CG3 checkout under *root*."""
    (root / "src" / "cg3").mkdir(parents=True)
    (root / "pyproject.toml").write_text("[project]\nname = 'cg3'\n")
    return root


def test_is_project_root(tmp_path):
    assert paths.is_project_root(paths.PROJECT_ROOT)
    assert not paths.is_project_root(tmp_path)


def test_find_project_root_walks_upwards(tmp_path):
    root = make_checkout(tmp_path / "checkout")
    nested = root / "a" / "b"
    nested.mkdir(parents=True)
    assert paths.find_project_root(nested) == root.resolve()


def test_find_project_root_raises_outside_a_checkout(tmp_path):
    with pytest.raises(RuntimeError, match="No CG3 checkout"):
        paths.find_project_root(tmp_path)


def test_resolve_project_root_without_override():
    assert paths.resolve_project_root({}) == paths.PROJECT_ROOT


def test_resolve_project_root_with_valid_override(tmp_path):
    root = make_checkout(tmp_path / "other")
    assert paths.resolve_project_root({paths.ROOT_ENV_VAR: str(root)}) == root.resolve()


def test_resolve_project_root_rejects_invalid_override(tmp_path):
    with pytest.raises(RuntimeError, match=paths.ROOT_ENV_VAR):
        paths.resolve_project_root({paths.ROOT_ENV_VAR: str(tmp_path)})


def test_all_layout_paths_live_inside_the_project():
    constants = [value for name, value in vars(paths).items()
                 if name.isupper() and hasattr(value, "is_relative_to")]
    assert constants, "no path constants found"
    for value in constants:
        assert value.is_relative_to(paths.PROJECT_ROOT), value


@pytest.mark.parametrize("path", [
    paths.LIM_GALAXIES, paths.LIM_GROUPS, paths.PARENT_GALAXIES, paths.PROCESSED_SAMPLE,
    paths.FROZEN_GALAXY_LABELS, paths.FROZEN_GEOMETRY_TABLES, paths.WP0_FETCHED,
    paths.CG_GALS_AUDIT_CACHE, paths.WP0_GALAXIES_MASTER, paths.WP0_QUARTETS_MASTER,
    paths.PAPER_MAIN_TEX,
])
def test_versioned_inputs_exist(path):
    """The repository is self-contained: every input of the pipeline is checked in."""
    assert path.exists(), path
