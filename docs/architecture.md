# Architecture of the CG3 pipeline

This document describes how results travel from the analysis scripts to the
manuscript, why it was built that way, and the conventions to follow when
adding an analysis.

## Overview

```
 data/  ──►  producer script  ──►  stdout report  ──►  <script>.txt (archived next to the script)
                    │
                    └──►  ValueStore  ──►  paper/values/<producer>.tex   (\defval lines)
                                                     │
                     paper/values/index.tex  ◄───────┘   (\input of every fragment)
                                │
 paper/paper.tex + sections/ ───┴──►  \val{key}  ──►  output/paper/paper.pdf
```

`python -m cg3` (module `cg3.main`) drives the whole chain:

1. select the producers (registry in `cg3.producers`);
2. run each one in a fresh subprocess (`cg3.runner`);
3. rewrite `paper/values/index.tex`, check that no key is defined twice and
   that every `\val{key}` of the manuscript is defined (`cg3.paper`);
4. with `--paper`, compile with latexmk into `output/paper/`.

## Library modules and producers

The code is split in two kinds of files, kept apart on purpose.

**Library modules** (`src/cg3/`) define functions and classes only. They have
no side effect at import (apart from resolving the project root), take their
inputs as arguments, and each has a test file in `tests/`.

| Module | Role | Tests |
|---|---|---|
| `paths` | every path of the project; the root can be overridden with `CG3_ROOT` | `test_paths.py` |
| `latex_values` | number formatting, `ValueStore`, reading and writing fragments, duplicate detection | `test_latex_values.py` |
| `producers` | `Producer` description, the `PRODUCERS` registry, selection | `test_producers.py` |
| `runner` | runs one producer, archives its report, checks that it wrote its fragment | `test_runner.py` |
| `paper` | keys used by the manuscript, value check, latexmk build | `test_paper.py` |
| `parent_sample` | parent selection, exact membership and census denominators | `test_parent_sample.py` |
| `optical` | distinct companions and common host bootstrap | `test_optical.py` |
| `visual_control` | matching on appearance and resampling linked hosts | `test_visual_control.py` |
| `main` | command line and orchestration of a run | `test_main.py` |

**Producers** are scripts that compute results and persist them. A producer:

* prints a human-readable report on stdout, which the runner archives as
  `<script>.txt` next to the script, so that `git diff` shows any change of
  result;
* records its headline numbers in one `ValueStore` named after the producer,
  which writes `paper/values/<producer>.tex`;
* reads its paths from `cg3.paths`, never from `__file__` or a hard-coded
  directory.

There are two stages. *Data* producers rebuild `data/derived/` or download the
external catalogues; they are off by default (`--include-data`) because they
rewrite inputs and some need the network. *Analysis* producers compute results
and must write their fragment: one that exits cleanly without rewriting it is
reported as failed.

The brainstorm pilots retain their original structure in `brainstorm/*_tests/`.
The registered census uses the offline data producer `analyses/freeze_parent.py`
and the manuscript producer `analyses/parent_census.py`. The two optical producers
use frozen inputs and write their figure coordinates under `paper/figures/`.
An optional data producer retrieves only the SDSS photometry and DR8 field
metadata used by the matched visual control. `python -m cg3 --list` shows them.

## Persistence of results: macros versus Jinja2

Two ways of getting computed numbers into the manuscript were considered.

### Jinja2 template + JSON (CG_Gals)

In CG_Gals, analysis steps append key/value pairs to a JSON file, and
`src/generate_report.py` renders `src/paper_template/paper_template.tex` with
Jinja2 into the final `.tex`.

Advantages:

* full templating logic: loops over a list of results, conditionals, filters,
  tables whose number of rows depends on the data;
* one JSON file of all results, easy to read from other tools.

Drawbacks:

* the source of the manuscript is the template, and the `.tex` is a build
  product. Compiling always needs a Python run, so Overleaf or a co-author
  without the environment cannot compile the paper;
* text edited in the rendered `.tex` (by a co-author, or after a referee
  report) is lost at the next render unless it is carried back by hand;
* Jinja2's `{{ }}` and `{% %}` collide with LaTeX braces and comments, so LaTeX
  templates need custom delimiters, and template errors appear at render time;
  CG_Gals needed a separate `validate_template.py`;
* a shared JSON written by many steps does not say which step wrote a key,
  and a key that is no longer produced can linger in it.

### `\defval` macros (chosen)

Each producer writes its own fragment of `\defval{key}{value}` lines,
`paper/values/index.tex` inputs them all, and the text uses `\val{key}`.

Advantages:

* `paper.tex` is an ordinary LaTeX source, compiled and edited as is. The
  fragments are versioned, so the paper compiles on a fresh clone, on Overleaf
  or at the journal without Python;
* errors are loud: `\val` of an undefined key and `\defval` of an existing key
  stop compilation (see `paper/cgvalues.sty`), and `python -m cg3` checks both
  before calling LaTeX, with clearer messages;
* traceability: each fragment names its producer and source script, and each
  line keeps the unrounded value and a note in a comment;
* review: after a rerun, `git diff paper/values/` lists exactly the numbers
  that changed, producer by producer;
* formatting (rounding, explicit signs, thin-space thousands, intervals, math
  mode) is done once in Python and unit-tested;
* no dependency beyond a 30-line style file.

Drawbacks:

* no loops or conditionals: tables are written by hand, one `\val` per cell.
  A producer that must generate a whole table can write it as a separate
  `.tex` file next to its fragment;
* a number can be stale if a script changes and nobody reruns it. The archived
  `.txt` reports and `git diff` make this visible, and the runner fails any
  analysis producer that did not rewrite its fragment.

A plain `macros.tex` of `\newcommand{\value_name}{value}` lines is not valid
LaTeX as soon as a name contains a digit or an underscore, because TeX command
names are made of letters only. `\defval` keeps the idea but stores each value
under `\csname cgval@<key>\endcsname`, which accepts any key.

If a JSON view of all results is ever needed, `cg3.latex_values.read_fragments`
already parses the fragments back into a dictionary.

## Value keys

* Keys are lowercase snake_case, `[a-z][a-z0-9_]*`, and **global**: two
  producers must never write the same key. Duplicates within one store raise
  at once; duplicates between producers are reported by `python -m cg3` and
  by LaTeX.
* Names describe the quantity, from general to specific:
  `hi_alfalfa_both_slope`, `power_dr1_n90_d05`, `iso_frozen_parent`.
* `add_estimate(key, est, lo, hi)` writes five keys: `key`, `key_lo`, `key_hi`,
  `key_ci` (the bracketed interval, `[-0.146,\,+0.032]`) and `key_pm` (estimate
  and interval as offsets, `-0.057\pm0.089` or `+6.11^{+7.73}_{-5.16}`). The text
  prints `\val{key_pm}`; the offsets are differences of the rounded values, so
  they reproduce exactly the bounds `key_lo` and `key_hi`. If a percentile
  interval excludes its estimate, `key_pm` falls back to `estimate~[lo,\,hi]`.
* Differences of fractions are stored in points (`scale=100`) and say so in
  the note; fractions meant to read as percentages use `add_percent`.
* Integer counts use `add_count`, which refuses a non-integral value.
* Non-finite values (NaN, inf) are refused. A producer that can meet one
  (an empty bin, a failed fit) must decide explicitly to skip the key.

## Adding a producer

1. Write the script. Build the store and call `write()` in `main()`:

   ```python
   from cg3 import paths
   from cg3.latex_values import ValueStore

   def main() -> None:
       values = ValueStore("claude_new_analysis", source=__file__)
       table = load_table(paths.PARENT_GALAXIES)      # functions do the work
       slope, low, high = fit_slope(table)
       print(f"slope = {slope:+.3f} [{low:+.3f}, {high:+.3f}]")
       values.add_estimate("new_analysis_slope", slope, low, high, 3)
       values.write()

   if __name__ == "__main__":
       main()
   ```

   Keep the computations in functions that take arguments and return results,
   and record values only in `main()`. A script that another script imports
   must not create or write its store at import time.
2. Register it in `cg3.producers.PRODUCERS`, with its inputs, so that a missing
   file is reported before the run.
3. Add unit tests for its functions. When functions are reused by several
   producers, move them into a library module under `src/cg3/`.
4. Run `python -m cg3 --only claude_new_analysis --paper`, then use the keys
   in the manuscript with `\val{...}`.
5. For Paper III analyses, register the analysis in `docs/registre_analyses.md`
   before the first run (rule 4).

## Brainstorm scripts

The pilot scripts were written by three LLMs during the brainstorm and were
only lightly changed when the project was set up: paths now come from
`cg3.paths`, and each analysis script records its headline numbers. Their
logic and printed reports are unchanged; the archived reports were compared
before and after the change (only RuntimeWarning lines, which contained local
paths, and timing lines differ).

Two details follow from their structure:

* scripts imported by other scripts (`tour2_controle_positif`,
  `analyse_wp0_complete`, `verif_donnees_gemini`, `pilote_orientation_jouet`)
  create their store inside `main()`; the others use a module-level `VALUES`
  and write it at the end of the run;
* some Gemini contrast tables contain empty rows; those scripts record values
  through a small `record()` helper that skips non-finite estimates.

## Runs, logs and exit status

* stdout and stderr of each producer go to `output/logs/<name>.stdout.txt` and
  `.stderr.txt`; on success stdout is also copied to the archived `.txt`; on
  failure the archive is left untouched.
* `python -m cg3` returns 0 on success, 1 if a producer or a value check
  failed, and 2 if LaTeX failed.
* LaTeX build files go to `output/paper/` (not versioned).

## Tests

```bash
.venv/bin/python -m pytest              # all tests
.venv/bin/python -m pytest -m "not latex"   # without TeX
```

Tests marked `latex` compile small documents, and the real manuscript, with
latexmk; they need a TeX installation. The suite does not run the producers
themselves: their outputs are checked by the archived reports and by the
value checks of `python -m cg3`.
