"""Unit tests for cg3.producers: registry integrity and selection rules."""

from __future__ import annotations

import re

import pytest

from cg3 import paths
from cg3.latex_values import KEY_PATTERN
from cg3.producers import (AUTHORS, PRODUCERS, Producer, get_producer, missing_inputs, producer_names,
                           select_producers)


def test_names_are_unique_and_valid_keys():
    names = producer_names()
    assert len(names) == len(set(names))
    for name in names:
        assert KEY_PATTERN.fullmatch(name), name


def test_names_start_with_their_author():
    for producer in PRODUCERS:
        assert producer.name.startswith(producer.author + "_"), producer.name


def test_scripts_exist_under_the_pilot_or_paper_analysis_folder():
    for producer in PRODUCERS:
        assert producer.script.is_file(), producer.script
        assert producer.script.parent in (paths.BRAINSTORM_DIR / f"{producer.author}_tests", paths.ANALYSES_DIR)


def test_outputs_sit_next_to_their_script():
    for producer in PRODUCERS:
        if producer.output is not None:
            assert producer.output.parent == producer.script.parent, producer.name
            assert producer.output.suffix == ".txt"


def test_outputs_are_not_shared():
    outputs = [p.output for p in PRODUCERS if p.output is not None]
    assert len(outputs) == len(set(outputs))


def test_analysis_scripts_record_under_their_own_name():
    """Each analysis script creates ValueStore("<its registry name>") and writes it."""
    for producer in PRODUCERS:
        source = producer.script.read_text(encoding="utf-8")
        stores = re.findall(r'ValueStore\(\s*"([a-z0-9_]+)"', source)
        if producer.records_values:
            assert stores == [producer.name], (producer.name, stores)
            assert ".write()" in source, producer.name
        else:
            assert stores == [], producer.name


def test_data_stage_comes_first():
    stages = [producer.stage for producer in PRODUCERS]
    assert stages == sorted(stages, key=lambda stage: stage != "data")


def test_values_path():
    producer = PRODUCERS[-1]
    assert producer.values_path == paths.VALUES_DIR / f"{producer.name}.tex"


def test_producer_validates_stage_and_author(tmp_path):
    with pytest.raises(ValueError):
        Producer("x_y", "claude", tmp_path / "s.py", stage="plot")
    with pytest.raises(ValueError):
        Producer("x_y", "gpt", tmp_path / "s.py")


def test_get_producer():
    assert get_producer("codex_audit_plan").author == "codex"
    with pytest.raises(KeyError, match="Unknown producer"):
        get_producer("nope")


def test_default_selection_excludes_slow_and_data():
    selected = select_producers()
    assert selected
    assert all(not p.slow and p.stage == "analysis" for p in selected)


def test_selection_flags_and_order():
    everything = select_producers(include_slow=True, include_data=True)
    assert everything == list(PRODUCERS)
    gemini = select_producers(authors=["gemini"], include_slow=True)
    assert {p.author for p in gemini} == {"gemini"} and all(p.stage == "analysis" for p in gemini)


def test_selection_by_name_overrides_flags_and_keeps_registry_order():
    names = ["claude_tour4_callen_desi", "claude_pilote_orientation_jouet"]
    selected = select_producers(names=names)
    assert producer_names(selected) == ["claude_pilote_orientation_jouet", "claude_tour4_callen_desi"]
    with pytest.raises(KeyError):
        select_producers(names=["claude_typo"])


def test_missing_inputs(tmp_path):
    present = tmp_path / "present.csv"
    present.write_text("a\n")
    producer = Producer("claude_x", "claude", tmp_path / "s.py", inputs=(present, tmp_path / "absent.csv"))
    assert missing_inputs(producer) == [tmp_path / "absent.csv"]


def test_every_registered_input_exists():
    """Every static (non-generated) input exists on disk even in a clean checkout."""
    output_root = paths.OUTPUT_DIR.resolve()
    for producer in PRODUCERS:
        missing_static = [
            p for p in missing_inputs(producer)
            if not p.resolve().is_relative_to(output_root)
        ]
        assert missing_static == [], (producer.name, missing_static)


def test_authors_constant_covers_registry():
    assert {p.author for p in PRODUCERS} == set(AUTHORS)
