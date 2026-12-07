r"""Entry point of the CG3 pipeline: ``python -m cg3`` (or the ``cg3`` command).

A run has four steps:

1. select the producers (by default every analysis producer that takes less
   than about a minute);
2. run each one in its own subprocess (:mod:`cg3.runner`): its report is
   archived next to the script and its headline numbers are written to
   ``paper/values/<producer>.tex``;
3. rewrite ``paper/values/index.tex``, check that no key is defined twice and
   that every ``\val{key}`` of the manuscript is defined;
4. optionally compile the manuscript with latexmk (``--paper``).

Examples::

    python -m cg3                      # fast analysis producers, then value checks
    python -m cg3 --all                # also the slow toy models (about 8 min more)
    python -m cg3 --only codex_audit_plan claude_tour3_derniere_passe
    python -m cg3 --author gemini --paper
    python -m cg3 --paper-only         # value checks and PDF, no producer run
    python -m cg3 --list

Exit status: 0 on success, 1 if a producer failed or a value check failed,
2 if LaTeX failed.
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence
from pathlib import Path

from cg3 import paths
from cg3.latex_values import write_index
from cg3.paper import ValueCheck, check_values, compile_paper
from cg3.producers import AUTHORS, PRODUCERS, Producer, select_producers
from cg3.runner import OK, SKIPPED, RunResult, run_producer

EXIT_OK, EXIT_PRODUCERS, EXIT_LATEX = 0, 1, 2


def build_parser() -> argparse.ArgumentParser:
    """Command-line interface."""
    parser = argparse.ArgumentParser(prog="python -m cg3", description=__doc__.split("\n\n")[0],
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--only", nargs="+", metavar="NAME", help="run only these producers")
    parser.add_argument("--author", choices=AUTHORS, action="append", help="run only this author's producers")
    parser.add_argument("--all", action="store_true", help="include the slow toy-model producers")
    parser.add_argument("--include-data", action="store_true",
                        help="also rebuild/fetch the input tables (rewrites data/, needs the network)")
    parser.add_argument("--timeout", type=float, default=1800.0, help="per-producer timeout in seconds")
    parser.add_argument("--paper", action="store_true", help="compile the manuscript after the run")
    parser.add_argument("--paper-only", action="store_true", help="skip producers; check values and compile")
    parser.add_argument("--list", action="store_true", help="list the producers and exit")
    return parser


def describe(producers: Sequence[Producer]) -> str:
    """One line per producer, for ``--list``."""
    lines = []
    for producer in producers:
        flags = ",".join(flag for flag, on in [("data", producer.stage == "data"), ("slow", producer.slow),
                                                ("network", producer.network)] if on)
        lines.append(f"{producer.name:38s} {flags:13s} {producer.description}")
    return "\n".join(lines)


def run_producers(producers: Sequence[Producer], *, timeout: float | None = None,
                  echo: bool = True) -> list[RunResult]:
    """Run *producers* in order, printing one status line per producer."""
    results = []
    for producer in producers:
        if echo:
            print(f"-> {producer.name} ...", end=" ", flush=True)
        result = run_producer(producer, timeout=timeout)
        results.append(result)
        if echo:
            print(f"{result.status} ({result.duration_s:.1f} s)" + (f": {result.reason}" if result.reason else ""))
    return results


def refresh_index(producers: Sequence[Producer] = PRODUCERS, directory: Path | None = None) -> list[str]:
    """Rewrite index.tex with every registered producer that has a fragment; return their names."""
    directory = paths.VALUES_DIR if directory is None else directory
    present = [producer.name for producer in producers
               if producer.records_values and (directory / f"{producer.name}.tex").exists()]
    write_index(present, directory)
    return present


def orphan_fragments(producers: Sequence[Producer] = PRODUCERS, directory: Path | None = None) -> list[str]:
    """Fragments in paper/values that belong to no registered producer (ignored by the index)."""
    directory = paths.VALUES_DIR if directory is None else directory
    known = {producer.name for producer in producers} | {paths.VALUES_INDEX.stem}
    return sorted(path.stem for path in directory.glob("*.tex") if path.stem not in known)


def report_check(check: ValueCheck) -> tuple[list[str], list[str]]:
    """Human-readable (errors, notes) describing a value check."""
    errors = [f"undefined value {key!r} used in {', '.join(files)}" for key, files in check.undefined.items()]
    errors += [f"value {key!r} defined by several producers: {', '.join(owners)}"
               for key, owners in check.duplicates.items()]
    notes = [f"{len(check.unused)} recorded values are not (yet) used in the manuscript"]
    return errors, notes


def summarize(results: Sequence[RunResult]) -> str:
    """Final one-line summary of a run."""
    counts = {status: sum(r.status == status for r in results) for status in (OK, SKIPPED)}
    failed = [r.name for r in results if r.status not in (OK, SKIPPED)]
    text = f"{counts[OK]} ok, {counts[SKIPPED]} skipped, {len(failed)} failed"
    return text + (f" ({', '.join(failed)})" if failed else "")


def main(argv: Sequence[str] | None = None) -> int:
    """Run the pipeline; return the process exit status."""
    args = build_parser().parse_args(argv)
    if args.list:
        print(describe(PRODUCERS))
        return EXIT_OK

    status = EXIT_OK
    if not args.paper_only:
        selected = select_producers(names=args.only, authors=args.author, include_slow=args.all,
                                    include_data=args.include_data)
        results = run_producers(selected, timeout=args.timeout)
        print(summarize(results))
        if any(r.status not in (OK, SKIPPED) for r in results):
            status = EXIT_PRODUCERS
        elif args.only and any(r.status == SKIPPED for r in results):
            skipped = [r.name for r in results if r.status == SKIPPED]
            print(f"error: requested producer(s) skipped due to missing inputs: {', '.join(skipped)}")
            status = EXIT_PRODUCERS

    refresh_index()
    for orphan in orphan_fragments():
        print(f"warning: paper/values/{orphan}.tex belongs to no registered producer and is not loaded")
    check = check_values()
    errors, notes = report_check(check)
    for line in errors:
        print(f"error: {line}")
    for line in notes:
        print(f"note: {line}")
    if not check.ok:
        status = EXIT_PRODUCERS

    if args.paper or args.paper_only:
        if not check.ok:
            print("error: manuscript not compiled because of the value errors above")
            return status
        latex_status = compile_paper()
        pdf = paths.PAPER_BUILD_DIR / "paper.pdf"
        print(f"paper: {'ok, ' + str(pdf.relative_to(paths.PROJECT_ROOT)) if latex_status == 0 else 'LaTeX failed'}"
              f" (log in {paths.PAPER_BUILD_DIR.relative_to(paths.PROJECT_ROOT)}/)")
        if latex_status != 0:
            status = EXIT_LATEX
    return status


if __name__ == "__main__":
    sys.exit(main())
