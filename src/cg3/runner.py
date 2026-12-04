"""Run producer scripts in isolated subprocesses and archive what they print.

Each producer runs as ``python <script>`` from the project root, in a fresh
interpreter (the brainstorm scripts manipulate ``sys.path`` and global state,
so in-process execution would let them interfere with one another).

* stdout and stderr go to ``output/logs/<name>.stdout.txt`` / ``.stderr.txt``;
* on success, stdout is copied to the producer's archive file (the ``.txt``
  next to the script), so that ``git diff`` reveals any change of result;
* on failure the archive is left untouched, so a crash never overwrites the
  last good output;
* an analysis producer that exits cleanly but did not rewrite its value
  fragment is reported as failed.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import time
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

from cg3 import paths
from cg3.producers import Producer, missing_inputs

OK, FAILED, TIMEOUT, SKIPPED = "ok", "failed", "timeout", "skipped"


@dataclass(frozen=True)
class RunResult:
    """Outcome of one producer run."""

    name: str
    status: str
    duration_s: float = 0.0
    returncode: int | None = None
    reason: str = ""

    @property
    def ok(self) -> bool:
        return self.status == OK


def build_environment(base: Mapping[str, str] | None = None) -> dict[str, str]:
    """Environment of a producer subprocess.

    ``src/`` is put first on PYTHONPATH so that scripts can ``import cg3`` even
    without an editable install; hashing and I/O encoding are made deterministic.
    """
    env = dict(os.environ if base is None else base)
    existing = env.get("PYTHONPATH")
    env["PYTHONPATH"] = str(paths.SOURCE_DIR) + (os.pathsep + existing if existing else "")
    env["PYTHONHASHSEED"] = "0"
    env["PYTHONIOENCODING"] = "utf-8"
    env.setdefault("MPLBACKEND", "Agg")
    return env


def build_command(producer: Producer, python: str = sys.executable) -> list[str]:
    """Command line that runs *producer*."""
    return [python, str(producer.script)]


def log_paths(producer: Producer, log_dir: Path | None = None) -> tuple[Path, Path]:
    """Paths of the stdout and stderr logs of *producer* (default directory: output/logs)."""
    log_dir = paths.LOG_DIR if log_dir is None else log_dir
    return log_dir / f"{producer.name}.stdout.txt", log_dir / f"{producer.name}.stderr.txt"


def tail(path: Path, lines: int = 5) -> str:
    """Last *lines* lines of a text file (empty string if it does not exist)."""
    if not path.exists():
        return ""
    return "\n".join(path.read_text(encoding="utf-8", errors="replace").splitlines()[-lines:])


def run_producer(producer: Producer, *, python: str = sys.executable, timeout: float | None = None,
                 log_dir: Path | None = None, cwd: Path | None = None) -> RunResult:
    """Run *producer* and return what happened (never raises for a script failure).

    *log_dir* defaults to output/logs and *cwd* to the project root.
    """
    log_dir = paths.LOG_DIR if log_dir is None else log_dir
    cwd = paths.PROJECT_ROOT if cwd is None else cwd
    missing = missing_inputs(producer)
    if missing:
        listed = ", ".join(str(path.relative_to(paths.PROJECT_ROOT)) if path.is_relative_to(paths.PROJECT_ROOT)
                           else str(path) for path in missing)
        return RunResult(producer.name, SKIPPED, reason=f"missing inputs: {listed}")

    log_dir.mkdir(parents=True, exist_ok=True)
    stdout_log, stderr_log = log_paths(producer, log_dir)
    started_wall = time.time()
    started = time.perf_counter()
    try:
        with stdout_log.open("w", encoding="utf-8") as out, stderr_log.open("w", encoding="utf-8") as err:
            completed = subprocess.run(build_command(producer, python), cwd=cwd, env=build_environment(),
                                       stdout=out, stderr=err, timeout=timeout, check=False)
    except subprocess.TimeoutExpired:
        return RunResult(producer.name, TIMEOUT, time.perf_counter() - started,
                         reason=f"no result after {timeout:.0f} s")
    duration = time.perf_counter() - started

    if completed.returncode != 0:
        return RunResult(producer.name, FAILED, duration, completed.returncode,
                         reason=tail(stderr_log) or "non-zero exit status")

    if producer.records_values:
        fragment = producer.values_path
        if not fragment.exists() or fragment.stat().st_mtime < started_wall:
            return RunResult(producer.name, FAILED, duration, completed.returncode,
                             reason=f"exited cleanly but did not write {fragment.name}")

    if producer.output is not None:
        shutil.copyfile(stdout_log, producer.output)
    return RunResult(producer.name, OK, duration, completed.returncode)
