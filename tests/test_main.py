"""Unit tests for cg3.main: command line, reporting and orchestration (producers are mocked)."""

from __future__ import annotations

import pytest

from cg3 import main as cli
from cg3.paper import ValueCheck
from cg3.producers import PRODUCERS
from cg3.runner import FAILED, OK, SKIPPED, RunResult


def test_parser_defaults_and_flags():
    args = cli.build_parser().parse_args([])
    assert not (args.all or args.include_data or args.paper or args.paper_only or args.list)
    args = cli.build_parser().parse_args(["--only", "a_b", "c_d", "--author", "codex", "--all", "--paper"])
    assert args.only == ["a_b", "c_d"] and args.author == ["codex"] and args.all and args.paper
    with pytest.raises(SystemExit):
        cli.build_parser().parse_args(["--author", "gpt"])


def test_describe_lists_every_producer_with_flags():
    text = cli.describe(PRODUCERS)
    assert len(text.splitlines()) == len(PRODUCERS)
    assert "data,network" in text and "slow" in text


def test_summarize():
    results = [RunResult("a", OK), RunResult("b", SKIPPED), RunResult("c", FAILED)]
    assert cli.summarize(results) == "1 ok, 1 skipped, 1 failed (c)"
    assert cli.summarize([RunResult("a", OK)]) == "1 ok, 0 skipped, 0 failed"


def test_report_check():
    check = ValueCheck(undefined={"k": ["s.tex"]}, unused={"u"}, duplicates={"d": ["p1", "p2"]})
    errors, notes = cli.report_check(check)
    assert errors == ["undefined value 'k' used in s.tex", "value 'd' defined by several producers: p1, p2"]
    assert notes == ["1 recorded values are not (yet) used in the manuscript"]


def test_refresh_index_and_orphans(values_dir):
    analysis = [p for p in PRODUCERS if p.records_values][:2]
    (values_dir / f"{analysis[1].name}.tex").write_text("\\defval{x}{1}%\n")
    (values_dir / "someone_else.tex").write_text("\\defval{y}{1}%\n")
    assert cli.refresh_index(PRODUCERS, values_dir) == [analysis[1].name]
    assert f"\\input{{values/{analysis[1].name}}}" in (values_dir / "index.tex").read_text()
    assert cli.orphan_fragments(PRODUCERS, values_dir) == ["someone_else"]


@pytest.fixture
def mocked_pipeline(monkeypatch):
    """Replace every side effect of main() by recorders."""
    calls = {"run": [], "compile": 0, "index": 0}

    def fake_run(producer, timeout=None):
        calls["run"].append(producer.name)
        return RunResult(producer.name, OK, 0.1)

    def fake_compile():
        calls["compile"] += 1
        return 0

    def fake_index(*args, **kwargs):
        calls["index"] += 1
        return []

    monkeypatch.setattr(cli, "run_producer", fake_run)
    monkeypatch.setattr(cli, "compile_paper", fake_compile)
    monkeypatch.setattr(cli, "refresh_index", fake_index)
    monkeypatch.setattr(cli, "orphan_fragments", lambda: [])
    monkeypatch.setattr(cli, "check_values", lambda: ValueCheck())
    return calls


def test_main_list(capsys, mocked_pipeline):
    assert cli.main(["--list"]) == cli.EXIT_OK
    assert "codex_audit_plan" in capsys.readouterr().out
    assert mocked_pipeline["run"] == [] and mocked_pipeline["index"] == 0


def test_main_default_run(mocked_pipeline):
    assert cli.main([]) == cli.EXIT_OK
    assert mocked_pipeline["run"] and "claude_pilote_orientation_jouet" not in mocked_pipeline["run"]
    assert mocked_pipeline["index"] == 1 and mocked_pipeline["compile"] == 0


def test_main_paper_only_skips_producers(mocked_pipeline):
    assert cli.main(["--paper-only"]) == cli.EXIT_OK
    assert mocked_pipeline["run"] == [] and mocked_pipeline["compile"] == 1


def test_main_reports_producer_failure(monkeypatch, mocked_pipeline):
    monkeypatch.setattr(cli, "run_producer", lambda producer, timeout=None: RunResult(producer.name, FAILED))
    assert cli.main(["--only", "codex_audit_plan"]) == cli.EXIT_PRODUCERS


def test_main_only_fails_when_requested_producer_is_skipped(monkeypatch, mocked_pipeline):
    monkeypatch.setattr(
        cli, "run_producer", lambda producer, timeout=None: RunResult(producer.name, SKIPPED, reason="missing inputs")
    )
    assert cli.main(["--only", "gemini_gz_subvotes"]) == cli.EXIT_PRODUCERS
    assert cli.main(["--only", "gemini_gz_subvotes", "--paper"]) == cli.EXIT_PRODUCERS


def test_main_refuses_to_compile_with_undefined_values(monkeypatch, mocked_pipeline):
    monkeypatch.setattr(cli, "check_values", lambda: ValueCheck(undefined={"k": ["s.tex"]}))
    assert cli.main(["--paper-only"]) == cli.EXIT_PRODUCERS
    assert mocked_pipeline["compile"] == 0


def test_main_reports_latex_failure(monkeypatch, mocked_pipeline):
    monkeypatch.setattr(cli, "compile_paper", lambda: 1)
    assert cli.main(["--paper-only"]) == cli.EXIT_LATEX
