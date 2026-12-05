r"""Format pipeline results for LaTeX and persist them as ``\defval`` macros.

Persistence model (see docs/architecture.md for the comparison with Jinja2)
---------------------------------------------------------------------------
The manuscript is an ordinary LaTeX source that compiles without Python. The
pipeline never touches it: each *producer* (a script that computes results)
owns one :class:`ValueStore`, which writes a small fragment
``paper/values/<producer>.tex`` made of lines such as::

    \defval{hi_slope_alfalfa_base}{\ensuremath{+35.7}}% raw=35.6829

``paper/values/index.tex`` inputs every fragment and the text prints a value
with ``\val{hi_slope_alfalfa_base}`` (both macros live in paper/cgvalues.sty).

Keys are lowercase snake_case (``[a-z][a-z0-9_]*``). LaTeX control-sequence
names cannot contain digits or underscores, so ``\newcommand{\value_name}``
is not an option; ``\val`` looks keys up with ``\csname`` instead, and fails
loudly at compilation if a key is undefined or defined twice.

Numbers are formatted here (rounding, explicit sign, thin-space thousands
separator) and wrapped in ``\ensuremath`` so that they typeset correctly both
in running text and inside formulae.
"""

from __future__ import annotations

import math
import os
import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path

from cg3 import paths

KEY_PATTERN = re.compile(r"[a-z][a-z0-9_]*")
THIN_SPACE = r"\,"
DEFAULT_THOUSANDS_FROM = 10_000   # A&A style: 9500 but 12\,500
_DEFVAL_LINE = re.compile(r"^\\defval\{(?P<key>[^}]*)\}\{(?P<body>.*)\}%(?P<comment>[^%]*)$")
_LATEX_SPECIALS = {
    "\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#",
    "_": r"\_", "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}", "^": r"\textasciicircum{}",
}


# ----------------------------------------------------------------------------- formatting
def validate_key(key: str) -> str:
    """Return *key* unchanged if it is a valid value key, else raise ValueError."""
    if not isinstance(key, str) or not KEY_PATTERN.fullmatch(key):
        raise ValueError(f"Invalid value key {key!r}: use lowercase snake_case, e.g. 'n_cores_window'.")
    return key


def as_finite_float(value: object) -> float:
    """Convert *value* (Python or NumPy number) to a finite float, or raise ValueError."""
    number = float(value)  # type: ignore[arg-type]
    if not math.isfinite(number):
        raise ValueError(f"Cannot record a non-finite value ({value!r}).")
    return number


def group_thousands(digits: str, separator: str = THIN_SPACE) -> str:
    """Insert *separator* every three digits, counting from the right: '1746479' -> '1\\,746\\,479'."""
    if not digits.isdigit():
        raise ValueError(f"Expected a string of digits, got {digits!r}.")
    head = len(digits) % 3 or 3
    groups = [digits[:head]] + [digits[i:i + 3] for i in range(head, len(digits), 3)]
    return separator.join(groups)


def format_number(value: object, decimals: int = 2, *, signed: bool = False,
                  thousands_from: float = DEFAULT_THOUSANDS_FROM) -> str:
    """Format a number for math mode.

    Parameters
    ----------
    value
        Any finite real number.
    decimals
        Number of digits after the decimal point (0 for integers).
    signed
        Prefix positive values with '+', as for contrasts and slopes.
    thousands_from
        Magnitude from which thousands are separated by a thin space.

    A value that rounds to zero is printed without sign ('0.00', never '-0.00').
    """
    if decimals < 0:
        raise ValueError("decimals must be non-negative.")
    number = as_finite_float(value)
    magnitude = f"{abs(number):.{decimals}f}"
    integer_part, _, fraction_part = magnitude.partition(".")
    if float(magnitude) >= thousands_from:
        integer_part = group_thousands(integer_part)
    body = integer_part + (f".{fraction_part}" if fraction_part else "")
    if float(magnitude) == 0.0:
        sign = ""
    elif number < 0:
        sign = "-"
    else:
        sign = "+" if signed else ""
    return sign + body


def format_interval(low: object, high: object, decimals: int = 2, *, signed: bool = False) -> str:
    """Format a confidence interval as '[low,\\,high]' for math mode."""
    low_value, high_value = as_finite_float(low), as_finite_float(high)
    if low_value > high_value:
        raise ValueError(f"Interval bounds are reversed: [{low_value}, {high_value}].")
    return (f"[{format_number(low_value, decimals, signed=signed)},{THIN_SPACE}"
            f"{format_number(high_value, decimals, signed=signed)}]")


def format_offsets(estimate: object, low: object, high: object, decimals: int = 2, *,
                   signed: bool = True) -> str:
    """Format an estimate with its interval as offsets: '-0.057^{+0.089}_{-0.072}' for math mode.

    The offsets are differences of the *rounded* values, so that estimate plus
    the upper offset and estimate minus the lower offset reproduce exactly the
    bounds printed by :func:`format_interval`. Equal offsets give
    '-0.057\\pm0.089'. A percentile interval can, rarely, exclude its own
    estimate; offsets would then change sign and mislead, so the bracketed
    form 'estimate~[low,\\,high]' is returned instead.
    """
    low_value, high_value = as_finite_float(low), as_finite_float(high)
    if low_value > high_value:
        raise ValueError(f"Interval bounds are reversed: [{low_value}, {high_value}].")
    est_value = as_finite_float(estimate)
    est_text = format_number(est_value, decimals, signed=signed)
    rounded = [Decimal(f"{value:.{decimals}f}") for value in (est_value, low_value, high_value)]
    up, down = rounded[2] - rounded[0], rounded[0] - rounded[1]
    if up < 0 or down < 0:
        return f"{est_text}~{format_interval(low_value, high_value, decimals, signed=signed)}"
    up_text, down_text = format_number(up, decimals), format_number(down, decimals)
    if up_text == down_text:
        return rf"{est_text}\pm{up_text}"
    return f"{est_text}^{{+{up_text}}}_{{-{down_text}}}"


def format_percent(value: object, decimals: int = 0, *, from_fraction: bool = True,
                   signed: bool = False) -> str:
    """Format a percentage for math mode: 0.124 -> '12\\%' (or 12.4 with from_fraction=False)."""
    percent = as_finite_float(value) * (100.0 if from_fraction else 1.0)
    return format_number(percent, decimals, signed=signed) + r"\%"


def in_math(body: str) -> str:
    """Wrap *body* so that it typesets in both text and math mode."""
    return rf"\ensuremath{{{body}}}"


def escape_latex(text: str) -> str:
    """Escape the LaTeX special characters of a plain-text string."""
    return "".join(_LATEX_SPECIALS.get(char, char) for char in text)


def clean_note(note: str) -> str:
    """Make a free-text note safe for a one-line LaTeX comment."""
    return " ".join(note.replace("%", " percent").split())


# ----------------------------------------------------------------------------- values
@dataclass(frozen=True)
class Value:
    """One named value: its LaTeX rendering plus, for traceability, its raw number."""

    key: str
    latex: str
    raw: float | int | None = None
    note: str = ""

    def to_line(self) -> str:
        """Render the ``\\defval`` line, with the raw value and note as a comment."""
        comment = []
        if self.raw is not None:
            comment.append(f"raw={self.raw:.6g}" if isinstance(self.raw, float) else f"raw={self.raw}")
        if self.note:
            comment.append(clean_note(self.note))
        return rf"\defval{{{self.key}}}{{{self.latex}}}%" + (" " + " ; ".join(comment) if comment else "")


class ValueStore:
    """Collect the values computed by one producer and write them as a LaTeX fragment.

    Typical use inside a producer script::

        values = ValueStore("claude_tour3_derniere_passe", source=__file__)
        values.add_estimate("hi_slope_alfalfa_base", slope, low, high, decimals=1)
        ...
        values.write()   # -> paper/values/claude_tour3_derniere_passe.tex

    Keys must be unique across *all* producers; recording a key twice in the
    same store raises immediately, collisions between producers are detected
    by ``python -m cg3`` and by LaTeX itself.
    """

    def __init__(self, producer: str, *, source: str | os.PathLike[str] | None = None,
                 directory: str | os.PathLike[str] | None = None) -> None:
        self.producer = validate_key(producer)
        self.source = _project_relative(source) if source is not None else None
        self.directory = Path(directory) if directory is not None else paths.VALUES_DIR
        self._values: dict[str, Value] = {}

    # ---- container protocol
    def __len__(self) -> int:
        return len(self._values)

    def __contains__(self, key: object) -> bool:
        return key in self._values

    @property
    def keys(self) -> list[str]:
        """Keys in recording order."""
        return list(self._values)

    def latex(self, key: str) -> str:
        """Return the LaTeX rendering stored under *key*."""
        return self._values[key].latex

    @property
    def path(self) -> Path:
        """Fragment file written by :meth:`write`."""
        return self.directory / f"{self.producer}.tex"

    # ---- recording
    def _store(self, value: Value) -> str:
        validate_key(value.key)
        if value.key in self._values:
            raise KeyError(f"Value {value.key!r} recorded twice by producer {self.producer!r}.")
        self._values[value.key] = value
        return value.latex

    def add(self, key: str, value: object, decimals: int = 2, *, signed: bool = False,
            scale: float = 1.0, note: str = "") -> str:
        """Record a real number, multiplied by *scale* (e.g. 100 for points)."""
        number = as_finite_float(value) * scale
        return self._store(Value(key, in_math(format_number(number, decimals, signed=signed)), number, note))

    def add_count(self, key: str, count: object, *, note: str = "") -> str:
        """Record an integer count (raises if *count* is not integral)."""
        number = as_finite_float(count)
        if not number.is_integer():
            raise ValueError(f"{key}: a count must be integral, got {count!r}.")
        integer = int(number)
        return self._store(Value(key, in_math(format_number(integer, 0)), integer, note))

    def add_percent(self, key: str, value: object, decimals: int = 0, *, from_fraction: bool = True,
                    signed: bool = False, note: str = "") -> str:
        """Record a percentage; *value* is a fraction unless ``from_fraction=False``."""
        number = as_finite_float(value)
        latex = in_math(format_percent(number, decimals, from_fraction=from_fraction, signed=signed))
        return self._store(Value(key, latex, number, note))

    def add_estimate(self, key: str, estimate: object, low: object, high: object, decimals: int = 2, *,
                     signed: bool = True, scale: float = 1.0, note: str = "") -> str:
        """Record an estimate with its confidence interval under five keys.

        ``key`` (estimate), ``key_lo`` and ``key_hi`` (bounds), ``key_ci``
        (the bracketed interval, e.g. ``[-3.85,\\,+2.59]``) and ``key_pm``
        (estimate and interval as offsets, e.g. ``-0.65^{+3.24}_{-3.20}``,
        the form used in the text).
        """
        est, lo, hi = (as_finite_float(v) * scale for v in (estimate, low, high))
        if lo > hi:
            raise ValueError(f"{key}: interval bounds are reversed ({lo} > {hi}).")
        for suffix in ("", "_lo", "_hi", "_ci", "_pm"):
            if f"{key}{suffix}" in self._values:
                raise KeyError(f"Value {key}{suffix!s} recorded twice by producer {self.producer!r}.")
        self.add(key, est, decimals, signed=signed, note=note)
        self.add(f"{key}_lo", lo, decimals, signed=signed)
        self.add(f"{key}_hi", hi, decimals, signed=signed)
        self._store(Value(f"{key}_ci", in_math(format_interval(lo, hi, decimals, signed=signed))))
        self._store(Value(f"{key}_pm", in_math(format_offsets(est, lo, hi, decimals, signed=signed))))
        return self._values[key].latex

    def add_text(self, key: str, text: str, *, escape: bool = True, note: str = "") -> str:
        """Record a short piece of text (escaped unless ``escape=False``)."""
        if "\n" in text:
            raise ValueError(f"{key}: text values must fit on one line.")
        return self._store(Value(key, escape_latex(text) if escape else text, None, note))

    # ---- output
    def render(self) -> str:
        """Return the content of the fragment file."""
        header = [f"% Generated by cg3 for producer `{self.producer}`: do not edit by hand.",
                  "% Regenerate with `python -m cg3` (see README.md)."]
        if self.source:
            header.append(f"% Source: {self.source}")
        return "\n".join(header + [value.to_line() for value in self._values.values()]) + "\n"

    def write(self) -> Path:
        """Write the fragment atomically and return its path."""
        if not self._values:
            raise ValueError(f"Producer {self.producer!r} recorded no value; nothing to write.")
        return write_text_atomic(self.path, self.render())


# ----------------------------------------------------------------------------- files
def _project_relative(source: str | os.PathLike[str]) -> str:
    """Return *source* relative to the project root when possible (stable across machines)."""
    path = Path(source).resolve()
    try:
        return path.relative_to(paths.PROJECT_ROOT).as_posix()
    except ValueError:
        return path.as_posix()


def write_text_atomic(path: Path, text: str) -> Path:
    """Write *text* to *path* through a temporary file, so readers never see half a file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(text, encoding="utf-8")
    os.replace(temporary, path)
    return path


def parse_fragment(text: str) -> dict[str, str]:
    """Return ``{key: latex}`` for every ``\\defval`` line of a fragment.

    Raises ValueError if a key appears twice or a ``\\defval`` line is malformed.
    """
    values: dict[str, str] = {}
    for number, line in enumerate(text.splitlines(), start=1):
        if not line.startswith(r"\defval"):
            continue
        match = _DEFVAL_LINE.match(line)
        if match is None:
            raise ValueError(f"Malformed \\defval line {number}: {line!r}")
        key = validate_key(match["key"])
        if key in values:
            raise ValueError(f"Key {key!r} defined twice in the same fragment (line {number}).")
        values[key] = match["body"]
    return values


def read_fragments(directory: Path, index_name: str = paths.VALUES_INDEX.name) -> dict[str, dict[str, str]]:
    """Read every fragment of *directory*: ``{producer: {key: latex}}`` (index excluded)."""
    return {path.stem: parse_fragment(path.read_text(encoding="utf-8"))
            for path in sorted(directory.glob("*.tex")) if path.name != index_name}


def find_duplicate_keys(fragments: Mapping[str, Iterable[str]]) -> dict[str, list[str]]:
    """Return ``{key: [producers...]}`` for keys defined by more than one producer."""
    owners: dict[str, list[str]] = {}
    for producer, keys in fragments.items():
        for key in keys:
            owners.setdefault(key, []).append(producer)
    return {key: producers for key, producers in owners.items() if len(producers) > 1}


def render_index(producers: Sequence[str], prefix: str = "values") -> str:
    """Return the index file that inputs the fragments of *producers*, in order."""
    lines = ["% Generated by cg3: inputs every value fragment. Do not edit by hand.",
             "% Loaded by paper.tex after \\usepackage{cgvalues}."]
    lines += [rf"\input{{{prefix}/{validate_key(name)}}}" for name in producers]
    return "\n".join(lines) + "\n"


def write_index(producers: Sequence[str], directory: Path | None = None) -> Path:
    """Write ``index.tex`` in *directory* (default: paper/values) for the given producers."""
    directory = paths.VALUES_DIR if directory is None else directory
    return write_text_atomic(directory / paths.VALUES_INDEX.name, render_index(producers, directory.name))
