r"""Consistency checks between the manuscript and the value fragments, and LaTeX build.

The manuscript prints pipeline results only through ``\val{key}``. Before
compiling, :func:`check_values` verifies that every key used in the text is
defined by some producer (LaTeX would stop on it anyway, but later and with a
less helpful message) and lists defined keys that the text does not use yet.
"""

from __future__ import annotations

import re
import shutil
import subprocess
from collections.abc import Iterable
from dataclasses import dataclass, field
from pathlib import Path

from cg3 import paths
from cg3.latex_values import find_duplicate_keys, read_fragments

_VAL_USE = re.compile(r"\\val\{([^}]*)\}")
_UNESCAPED_COMMENT = re.compile(r"(?<!\\)%.*$", re.MULTILINE)


def strip_comments(tex: str) -> str:
    """Remove LaTeX comments (an unescaped '%' up to the end of the line)."""
    return _UNESCAPED_COMMENT.sub("", tex)


def used_value_keys(tex: str) -> set[str]:
    r"""Keys printed with ``\val{...}`` in *tex*, ignoring commented-out lines."""
    return set(_VAL_USE.findall(strip_comments(tex)))


def manuscript_sources(paper_dir: Path | None = None) -> list[Path]:
    """The hand-written .tex files of the manuscript (generated values excluded)."""
    paper_dir = paths.PAPER_DIR if paper_dir is None else paper_dir
    sources = sorted(paper_dir.glob("*.tex")) + sorted((paper_dir / "sections").glob("*.tex"))
    return [path for path in sources if path.parent.name != paths.VALUES_DIR.name]


@dataclass
class ValueCheck:
    """Result of :func:`check_values`."""

    undefined: dict[str, list[str]] = field(default_factory=dict)  # key -> files using it
    unused: set[str] = field(default_factory=set)
    duplicates: dict[str, list[str]] = field(default_factory=dict)  # key -> producers

    @property
    def ok(self) -> bool:
        """True when the manuscript can be compiled without missing or clashing values."""
        return not self.undefined and not self.duplicates


def check_values(sources: Iterable[Path] | None = None, values_dir: Path | None = None) -> ValueCheck:
    """Compare the keys used in *sources* with those defined in *values_dir* (defaults: the paper)."""
    values_dir = paths.VALUES_DIR if values_dir is None else values_dir
    sources = manuscript_sources() if sources is None else list(sources)
    fragments = read_fragments(values_dir)
    defined = {key for values in fragments.values() for key in values}
    used: dict[str, list[str]] = {}
    for source in sources:
        for key in used_value_keys(source.read_text(encoding="utf-8")):
            used.setdefault(key, []).append(source.name)
    return ValueCheck(
        undefined={key: files for key, files in sorted(used.items()) if key not in defined},
        unused=defined - set(used),
        duplicates=find_duplicate_keys(fragments),
    )


def latexmk_command(main_tex: Path | None = None, build_dir: Path | None = None) -> list[str]:
    """latexmk invocation producing a PDF in *build_dir* (bibtex handled by latexmk)."""
    main_tex = paths.PAPER_MAIN_TEX if main_tex is None else main_tex
    build_dir = paths.PAPER_BUILD_DIR if build_dir is None else build_dir
    return ["latexmk", "-pdf", "-cd", "-interaction=nonstopmode", "-halt-on-error",
            f"-outdir={build_dir}", str(main_tex)]


def compile_paper(main_tex: Path | None = None, build_dir: Path | None = None) -> int:
    """Compile the manuscript with latexmk; return latexmk's exit status.

    Raises FileNotFoundError if latexmk is not installed.
    """
    if shutil.which("latexmk") is None:
        raise FileNotFoundError("latexmk not found: install a TeX distribution (e.g. MacTeX).")
    main_tex = paths.PAPER_MAIN_TEX if main_tex is None else main_tex
    build_dir = paths.PAPER_BUILD_DIR if build_dir is None else build_dir
    build_dir.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(latexmk_command(main_tex, build_dir), check=False,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                               encoding="utf-8", errors="backslashreplace")
    (build_dir / "latexmk.log").write_text(completed.stdout, encoding="utf-8")
    return completed.returncode
