"""Unit tests for cg3.latex_values: number formatting and the \\defval fragment format."""

from __future__ import annotations

import math

import numpy as np
import pytest

from cg3 import latex_values as lv


# ----------------------------------------------------------------------------- validate_key
@pytest.mark.parametrize("key", ["a", "n_cores", "hi_slope_alfalfa_base", "cg4_dr1_n90", "x1"])
def test_validate_key_accepts_snake_case(key):
    assert lv.validate_key(key) == key


@pytest.mark.parametrize("key", ["", "1abc", "Abc", "with-dash", "with space", "é", "a.b", None, 3])
def test_validate_key_rejects_invalid(key):
    with pytest.raises(ValueError):
        lv.validate_key(key)


# ----------------------------------------------------------------------------- numbers
def test_as_finite_float_accepts_numpy_scalars():
    assert lv.as_finite_float(np.float32(1.5)) == 1.5
    assert lv.as_finite_float(np.int64(3)) == 3.0


@pytest.mark.parametrize("value", [math.nan, math.inf, -math.inf, np.nan])
def test_as_finite_float_rejects_non_finite(value):
    with pytest.raises(ValueError):
        lv.as_finite_float(value)


@pytest.mark.parametrize("digits, expected", [
    ("1", "1"), ("123", "123"), ("1234", r"1\,234"), ("1746479", r"1\,746\,479"), ("100000", r"100\,000"),
])
def test_group_thousands(digits, expected):
    assert lv.group_thousands(digits) == expected


def test_group_thousands_rejects_non_digits():
    with pytest.raises(ValueError):
        lv.group_thousands("12.5")


@pytest.mark.parametrize("value, decimals, signed, expected", [
    (0.65, 2, False, "0.65"),
    (-0.65, 2, False, "-0.65"),
    (20.824, 2, True, "+20.82"),
    (-3.856, 2, True, "-3.86"),
    (35.68, 1, True, "+35.7"),
    (764, 0, False, "764"),
    (9500, 0, False, "9500"),          # below the thousands threshold
    (1746479, 0, False, r"1\,746\,479"),
    (-0.001, 2, True, "0.00"),        # never '-0.00'
    (0.0, 1, True, "0.0"),            # zero carries no sign
    (2.5, 0, False, "2"),             # Python rounds half to even
])
def test_format_number(value, decimals, signed, expected):
    assert lv.format_number(value, decimals, signed=signed) == expected


def test_format_number_rejects_negative_decimals():
    with pytest.raises(ValueError):
        lv.format_number(1.0, -1)


def test_format_number_thousands_threshold_is_configurable():
    assert lv.format_number(1234, 0, thousands_from=1000) == r"1\,234"


def test_format_interval():
    assert lv.format_interval(-3.85, 2.59, 2, signed=True) == r"[-3.85,\,+2.59]"
    assert lv.format_interval(0.1, 0.2, 1) == r"[0.1,\,0.2]"


def test_format_interval_rejects_reversed_bounds():
    with pytest.raises(ValueError):
        lv.format_interval(2.0, 1.0)


def test_format_offsets_reproduces_the_rounded_bounds():
    # -0.057 [-0.146, +0.032]: offsets +0.089 and -0.089, hence the plus-minus form
    assert lv.format_offsets(-0.0571, -0.1462, 0.0318, 3) == r"-0.057\pm0.089"
    assert lv.format_offsets(-0.65, -3.85, 2.59, 2) == r"-0.65^{+3.24}_{-3.20}"
    assert lv.format_offsets(0.2082, 0.1497, 0.2679, 3, signed=False) == r"0.208^{+0.060}_{-0.058}"


def test_format_offsets_at_a_bound_and_for_large_numbers():
    assert lv.format_offsets(0.0, 0.0, 1.0, 1) == r"0.0^{+1.0}_{-0.0}"
    assert lv.format_offsets(12500, 11000, 15000, 0, signed=False) == r"12\,500^{+2500}_{-1500}"  # A&A: 2500 but 12\,500


def test_format_offsets_falls_back_to_brackets_when_the_interval_excludes_the_estimate():
    assert lv.format_offsets(1.0, 1.5, 2.0, 1) == r"+1.0~[+1.5,\,+2.0]"


def test_format_offsets_rejects_reversed_bounds():
    with pytest.raises(ValueError):
        lv.format_offsets(0.0, 2.0, 1.0)


def test_format_percent():
    assert lv.format_percent(0.124) == r"12\%"
    assert lv.format_percent(0.124, 1) == r"12.4\%"
    assert lv.format_percent(12.4, 0, from_fraction=False) == r"12\%"
    assert lv.format_percent(0.05, 0, signed=True) == r"+5\%"


def test_in_math():
    assert lv.in_math("-0.65") == r"\ensuremath{-0.65}"


def test_escape_latex():
    assert lv.escape_latex("50% of A_B & {x}") == r"50\% of A\_B \& \{x\}"
    assert lv.escape_latex("a~b^c\\") == r"a\textasciitilde{}b\textasciicircum{}c\textbackslash{}"


def test_clean_note_is_single_line_and_comment_safe():
    assert lv.clean_note("12% of\n quartets") == "12 percent of quartets"


# ----------------------------------------------------------------------------- Value
def test_value_line_with_raw_and_note():
    line = lv.Value("delta_y", r"\ensuremath{-0.65}", -0.6534, "points").to_line()
    assert line == r"\defval{delta_y}{\ensuremath{-0.65}}% raw=-0.6534 ; points"


def test_value_line_for_integer_and_text():
    assert lv.Value("n", r"\ensuremath{764}", 764).to_line().endswith("% raw=764")
    assert lv.Value("label", "Control4C").to_line() == r"\defval{label}{Control4C}%"


# ----------------------------------------------------------------------------- ValueStore
@pytest.fixture
def store(tmp_path):
    return lv.ValueStore("test_producer", directory=tmp_path)


def test_store_rejects_invalid_producer_name(tmp_path):
    with pytest.raises(ValueError):
        lv.ValueStore("Test-Producer", directory=tmp_path)


def test_store_add_scales_and_formats(store):
    assert store.add("delta_y", -0.0065, 2, signed=True, scale=100) == r"\ensuremath{-0.65}"
    assert "delta_y" in store and len(store) == 1


def test_store_rejects_duplicate_key(store):
    store.add("x", 1.0)
    with pytest.raises(KeyError):
        store.add("x", 2.0)


def test_store_add_count(store):
    assert store.add_count("n_cores", np.int64(764)) == r"\ensuremath{764}"
    with pytest.raises(ValueError):
        store.add_count("n_half", 2.5)


def test_store_add_percent(store):
    assert store.add_percent("f_max", 0.1234) == r"\ensuremath{12\%}"


def test_store_add_estimate_creates_five_keys(store):
    store.add_estimate("delta_y", -0.65, -3.85, 2.59, 2)
    assert store.keys == ["delta_y", "delta_y_lo", "delta_y_hi", "delta_y_ci", "delta_y_pm"]
    assert store.latex("delta_y") == r"\ensuremath{-0.65}"
    assert store.latex("delta_y_ci") == r"\ensuremath{[-3.85,\,+2.59]}"
    assert store.latex("delta_y_pm") == r"\ensuremath{-0.65^{+3.24}_{-3.20}}"


def test_store_add_estimate_applies_scale_once(store):
    store.add_estimate("a", 0.2082, 0.1497, 0.2679, 1, scale=100)
    assert store.latex("a") == r"\ensuremath{+20.8}"
    assert store.latex("a_ci") == r"\ensuremath{[+15.0,\,+26.8]}"
    assert store.latex("a_pm") == r"\ensuremath{+20.8^{+6.0}_{-5.8}}"


def test_store_add_estimate_is_atomic_on_collision(store):
    store.add("b_ci", 1.0)
    store.add("c_pm", 1.0)
    with pytest.raises(KeyError):
        store.add_estimate("b", 0.0, -1.0, 1.0)
    with pytest.raises(KeyError):
        store.add_estimate("c", 0.0, -1.0, 1.0)
    assert store.keys == ["b_ci", "c_pm"]


def test_store_add_estimate_rejects_reversed_interval(store):
    with pytest.raises(ValueError):
        store.add_estimate("c", 0.0, 1.0, -1.0)


def test_store_add_text(store):
    assert store.add_text("catalogue", "SDSS(L)_galaxy") == r"SDSS(L)\_galaxy"
    assert store.add_text("raw", r"$z<0.1$", escape=False) == r"$z<0.1$"
    with pytest.raises(ValueError):
        store.add_text("two_lines", "a\nb")


def test_store_render_and_write_round_trip(store, tmp_path):
    store.add("x", 1.234, 1)
    store.add_estimate("y", -0.5, -1.0, 0.0, 1)
    path = store.write()
    assert path == tmp_path / "test_producer.tex"
    text = path.read_text()
    assert text.startswith("% Generated by cg3 for producer `test_producer`")
    parsed = lv.parse_fragment(text)
    assert list(parsed) == store.keys
    assert parsed["y_ci"] == r"\ensuremath{[-1.0,\,0.0]}"
    assert not (tmp_path / "test_producer.tex.tmp").exists()


def test_store_records_source_relative_to_project(tmp_path):
    from cg3 import paths
    store = lv.ValueStore("p", source=paths.PROJECT_ROOT / "brainstorm" / "x.py", directory=tmp_path)
    store.add("k", 1)
    assert "% Source: brainstorm/x.py" in store.render()


def test_store_refuses_to_write_nothing(store):
    with pytest.raises(ValueError):
        store.write()


# ----------------------------------------------------------------------------- fragments
def test_parse_fragment_ignores_comments_and_detects_duplicates():
    text = "% header\n\\defval{a}{1}%\n\\defval{b}{\\ensuremath{[1,\\,2]}}% raw=1\n"
    assert lv.parse_fragment(text) == {"a": "1", "b": r"\ensuremath{[1,\,2]}"}
    with pytest.raises(ValueError):
        lv.parse_fragment("\\defval{a}{1}%\n\\defval{a}{2}%\n")


def test_parse_fragment_rejects_malformed_line():
    with pytest.raises(ValueError):
        lv.parse_fragment("\\defval{a}{1}\n")  # missing the trailing '%'


def test_write_text_atomic_creates_parents(tmp_path):
    target = tmp_path / "deep" / "file.tex"
    lv.write_text_atomic(target, "hello\n")
    assert target.read_text() == "hello\n"


def test_read_fragments_skips_index(tmp_path):
    (tmp_path / "p1.tex").write_text("\\defval{a}{1}%\n")
    (tmp_path / "p2.tex").write_text("\\defval{b}{2}%\n")
    (tmp_path / "index.tex").write_text("\\input{values/p1}\n")
    assert lv.read_fragments(tmp_path) == {"p1": {"a": "1"}, "p2": {"b": "2"}}


def test_find_duplicate_keys():
    fragments = {"p1": ["a", "b"], "p2": ["b", "c"], "p3": ["b"]}
    assert lv.find_duplicate_keys(fragments) == {"b": ["p1", "p2", "p3"]}
    assert lv.find_duplicate_keys({"p1": ["a"], "p2": ["c"]}) == {}


def test_render_and_write_index(tmp_path):
    text = lv.render_index(["p1", "p2"])
    assert "\\input{values/p1}\n\\input{values/p2}\n" in text
    path = lv.write_index(["p1"], tmp_path)
    assert path == tmp_path / "index.tex"
    assert f"\\input{{{tmp_path.name}/p1}}" in path.read_text()
    with pytest.raises(ValueError):
        lv.render_index(["Bad-Name"])
