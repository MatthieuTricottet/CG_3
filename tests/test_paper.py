"""Unit tests for cg3.paper, plus the manuscript/values consistency of the real paper."""

from __future__ import annotations

import shutil

import pytest

from cg3 import paths
from cg3.paper import check_values, compile_paper, latexmk_command, manuscript_sources, strip_comments, used_value_keys


def test_strip_comments_keeps_escaped_percent():
    tex = "a 12\\% b % comment \\val{hidden}\n% full line\nc"
    assert strip_comments(tex) == "a 12\\% b \n\nc"


def test_used_value_keys_ignores_commented_uses():
    tex = "The bound is \\val{bound_upper} (\\val{bound_upper}), see \\val{n_cores}.\n% \\val{old_key}\n"
    assert used_value_keys(tex) == {"bound_upper", "n_cores"}


def test_manuscript_sources(tmp_path):
    (tmp_path / "sections").mkdir()
    (tmp_path / "values").mkdir()
    for name in ["paper.tex", "sections/intro.tex", "values/p.tex"]:
        (tmp_path / name).write_text("")
    names = [path.relative_to(tmp_path).as_posix() for path in manuscript_sources(tmp_path)]
    assert names == ["paper.tex", "sections/intro.tex"]


def test_check_values(tmp_path):
    source = tmp_path / "text.tex"
    source.write_text("\\val{a} and \\val{missing}\n")
    values = tmp_path / "values"
    values.mkdir()
    (values / "p1.tex").write_text("\\defval{a}{1}%\n\\defval{shared}{2}%\n")
    (values / "p2.tex").write_text("\\defval{unused}{3}%\n\\defval{shared}{4}%\n")
    check = check_values([source], values)
    assert check.undefined == {"missing": ["text.tex"]}
    assert check.unused == {"unused", "shared"}
    assert check.duplicates == {"shared": ["p1", "p2"]}
    assert not check.ok


def test_check_values_ok(tmp_path):
    source = tmp_path / "text.tex"
    source.write_text("\\val{a}\n")
    (tmp_path / "p.tex").write_text("\\defval{a}{1}%\n")
    assert check_values([source], tmp_path).ok


def test_latexmk_command(tmp_path):
    command = latexmk_command(tmp_path / "paper.tex", tmp_path / "build")
    assert command[0] == "latexmk" and "-pdf" in command and "-halt-on-error" in command
    assert f"-outdir={tmp_path / 'build'}" in command and command[-1] == str(tmp_path / "paper.tex")


# ----------------------------------------------------------------------------- real manuscript
def test_real_manuscript_uses_only_defined_values():
    """Anti-regression: renaming or dropping a recorded value must not break the paper silently."""
    check = check_values()
    assert check.undefined == {}, f"undefined \\val keys: {check.undefined}"
    assert check.duplicates == {}, f"keys recorded by several producers: {check.duplicates}"


def test_index_inputs_every_fragment():
    index = paths.VALUES_INDEX.read_text(encoding="utf-8")
    for fragment in paths.VALUES_DIR.glob("*.tex"):
        if fragment != paths.VALUES_INDEX:
            assert f"\\input{{values/{fragment.stem}}}" in index, fragment.name


@pytest.mark.latex
@pytest.mark.skipif(shutil.which("latexmk") is None, reason="latexmk not installed")
def test_real_manuscript_compiles(tmp_path):
    assert compile_paper(build_dir=tmp_path) == 0, (tmp_path / "latexmk.log").read_text()[-3000:]
    assert (tmp_path / "paper.pdf").stat().st_size > 10_000
