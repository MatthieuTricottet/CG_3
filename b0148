"""Unit tests for cg3.runner: subprocess execution, archiving and failure handling."""

from __future__ import annotations

import os
import sys

from cg3 import paths
from cg3.runner import FAILED, OK, SKIPPED, TIMEOUT, build_command, build_environment, log_paths, run_producer, tail
from conftest import WRITE_FRAGMENT


def test_build_environment_prepends_src_and_fixes_hash_seed():
    env = build_environment({"PYTHONPATH": "/elsewhere", "HOME": "/home/x"})
    assert env["PYTHONPATH"] == str(paths.SOURCE_DIR) + os.pathsep + "/elsewhere"
    assert env["PYTHONHASHSEED"] == "0" and env["PYTHONIOENCODING"] == "utf-8"
    assert env["HOME"] == "/home/x"
    assert build_environment({})["PYTHONPATH"] == str(paths.SOURCE_DIR)


def test_build_command(make_producer):
    producer = make_producer()
    assert build_command(producer, "/usr/bin/python3") == ["/usr/bin/python3", str(producer.script)]


def test_log_paths(make_producer, tmp_path):
    producer = make_producer("claude_logs")
    assert log_paths(producer, tmp_path) == (tmp_path / "claude_logs.stdout.txt",
                                              tmp_path / "claude_logs.stderr.txt")


def test_tail(tmp_path):
    path = tmp_path / "f.txt"
    assert tail(path) == ""
    path.write_text("\n".join(str(i) for i in range(10)))
    assert tail(path, 2) == "8\n9"


def test_successful_run_archives_stdout(make_producer, tmp_path):
    producer = make_producer(body="print('résultat : 42')\nimport sys; print('warn', file=sys.stderr)\n" + WRITE_FRAGMENT)
    result = run_producer(producer, log_dir=tmp_path / "logs", cwd=tmp_path)
    assert result.status == OK and result.ok and result.returncode == 0
    assert producer.output.read_text(encoding="utf-8") == "résultat : 42\n"
    assert (tmp_path / "logs" / "claude_fake.stderr.txt").read_text() == "warn\n"


def test_scripts_can_import_cg3(make_producer, tmp_path):
    producer = make_producer(body="from cg3 import paths\nprint(paths.PROJECT_ROOT.name)\n" + WRITE_FRAGMENT)
    assert run_producer(producer, log_dir=tmp_path, cwd=tmp_path).ok
    assert producer.output.read_text().strip() == paths.PROJECT_ROOT.name


def test_failure_keeps_previous_archive(make_producer, tmp_path):
    producer = make_producer(body="print('partial')\nraise RuntimeError('boom')\n")
    producer.output.write_text("last good output\n")
    result = run_producer(producer, log_dir=tmp_path, cwd=tmp_path)
    assert result.status == FAILED and result.returncode == 1
    assert "RuntimeError: boom" in result.reason
    assert producer.output.read_text() == "last good output\n"


def test_analysis_producer_must_write_its_fragment(make_producer, tmp_path):
    producer = make_producer(body="print('forgot to record')\n")
    result = run_producer(producer, log_dir=tmp_path, cwd=tmp_path)
    assert result.status == FAILED and "did not write" in result.reason
    assert not producer.output.exists()


def test_stale_fragment_does_not_count(make_producer, tmp_path):
    producer = make_producer(body="pass\n")
    producer.values_path.write_text("\\defval{old}{1}%\n")
    os.utime(producer.values_path, (0, 0))  # written long before this run
    assert run_producer(producer, log_dir=tmp_path, cwd=tmp_path).status == FAILED


def test_data_producer_needs_no_fragment(make_producer, tmp_path):
    producer = make_producer("gemini_fetch_fake", body="print('fetched')\n", stage="data", with_output=False)
    result = run_producer(producer, log_dir=tmp_path, cwd=tmp_path)
    assert result.status == OK
    assert (tmp_path / "gemini_fetch_fake.stdout.txt").read_text() == "fetched\n"


def test_missing_inputs_skip_without_running(make_producer, tmp_path):
    producer = make_producer(body="raise SystemExit(3)\n", inputs=(tmp_path / "absent.csv",))
    result = run_producer(producer, log_dir=tmp_path / "logs", cwd=tmp_path)
    assert result.status == SKIPPED and "absent.csv" in result.reason
    assert not (tmp_path / "logs").exists()


def test_timeout(make_producer, tmp_path):
    producer = make_producer(body="import time\ntime.sleep(10)\n")
    result = run_producer(producer, log_dir=tmp_path, cwd=tmp_path, timeout=0.5)
    assert result.status == TIMEOUT and result.reason.startswith("no result after")


def test_python_interpreter_is_configurable(make_producer, tmp_path):
    producer = make_producer(body="import sys\nprint(sys.executable)\n" + WRITE_FRAGMENT)
    assert run_producer(producer, python=sys.executable, log_dir=tmp_path, cwd=tmp_path).ok
