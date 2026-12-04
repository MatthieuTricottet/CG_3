"""Shared fixtures: throw-away producers living in a temporary directory."""

from __future__ import annotations

import textwrap
from pathlib import Path

import pytest

from cg3 import paths
from cg3.producers import Producer


@pytest.fixture
def values_dir(tmp_path, monkeypatch) -> Path:
    """Redirect paper/values to a temporary directory for the duration of a test."""
    directory = tmp_path / "values"
    directory.mkdir()
    monkeypatch.setattr(paths, "VALUES_DIR", directory)
    return directory


@pytest.fixture
def make_producer(tmp_path, values_dir):
    """Factory: write a small script and return a Producer that runs it.

    ``body`` is Python code; the variable ``FRAGMENT`` (the producer's value
    fragment path) is available to it.
    """
    def factory(name: str = "claude_fake", body: str = "", *, stage: str = "analysis",
                with_output: bool = True, inputs: tuple[Path, ...] = ()) -> Producer:
        script = tmp_path / f"{name}.py"
        fragment = values_dir / f"{name}.tex"
        script.write_text(f"FRAGMENT = {str(fragment)!r}\n" + textwrap.dedent(body), encoding="utf-8")
        output = script.with_suffix(".txt") if with_output else None
        return Producer(name, "claude", script, stage=stage, output=output, inputs=inputs)
    return factory


WRITE_FRAGMENT = """
from pathlib import Path
Path(FRAGMENT).write_text("\\\\defval{fake_value}{1}%\\n")
"""
