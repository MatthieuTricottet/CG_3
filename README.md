# CG3: compact groups of galaxies, Paper III

Code, data and manuscript for the third paper of the series on compact groups
(CGs) of galaxies in SDSS (Tricottet, Mamon et al.; Paper I: Tricottet et al. 2025,
A&A 699, A329). Working title: *How special can compact groups be? Calibrated
limits on excess interactions in group cores*.

The scientific plan comes from a structured brainstorm between the authors and
three language models (Claude, Codex, Gemini), held from 30 November to
4 December 2026: see [`brainstorm/brainstorm.md`](brainstorm/brainstorm.md) and the
plan of action [`brainstorm/plan_action.md`](brainstorm/plan_action.md).

Paper IV (DESI, GAMA) has its own repository, [CG_4](https://github.com/MatthieuTricottet/CG_4), a sibling of this one, since
11 December 2026: its pre-registration draft, analysis registry and design scripts
are there. CG_4 imports the `cg3` library and the frozen SDSS tables from this
checkout; nothing for Paper IV is added here.

## Layout

```
CG_3/
├── src/cg3/            library (functions only, unit-tested) and pipeline entry point
├── analyses/           registered Paper III data and analysis producers
├── tests/              pytest suite, one file per library module
├── brainstorm/         brainstorm notes and the pilot scripts of the three LLMs
│   ├── claude_tests/   each script.py prints a report, archived as script.txt
│   ├── codex_tests/
│   └── gemini_tests/
├── data/               input tables (see data/README.md for provenance)
├── paper/              A&A manuscript: paper.tex, sections/, references.bib
│   └── values/         numbers written by the pipeline (\defval fragments, versioned)
├── docs/               architecture, analysis registry, scientific audit
├── references/         articles used during the brainstorm (PDFs not versioned)
└── output/             logs and compiled PDF (not versioned)
```

## Quick start

```bash
python3.13 -m venv .venv
.venv/bin/pip install -e ".[test]"          # or: pip install -r requirements.lock
.venv/bin/python -m cg3 --list              # the producers and what they compute
.venv/bin/python -m cg3 --paper             # run the fast producers, check values, build the PDF
.venv/bin/python -m pytest                  # unit tests (the LaTeX test needs latexmk)
```

`python -m cg3` runs every fast analysis producer (a few minutes), rewrites
`paper/values/`, checks the manuscript against them, and with `--paper` compiles
`output/paper/paper.pdf`. Other options:

| Option | Effect |
|---|---|
| `--all` | also run the slow toy models (about 8 min more) |
| `--only NAME ...` | run only these producers |
| `--author claude\|codex\|gemini` | run only one author's producers |
| `--include-data` | also rebuild `data/derived/` and re-fetch the external catalogues (needs the network) |
| `--paper-only` | no producer run: check the values and compile |

The manuscript does **not** need Python: `paper/values/` is versioned, so
`cd paper && latexmk -pdf paper.tex` (or Overleaf) works on a fresh clone.

## How numbers reach the manuscript

No number computed by the code is typed into the manuscript. A *producer* (a
script that computes results) records its headline numbers in a
`cg3.latex_values.ValueStore`:

```python
values = ValueStore("codex_audit_plan", source=__file__)
values.add_estimate("parent_delta", delta, low, high, 2, scale=100,
                    note="points, GZ DESI 1 - MNo, CG4 - Control4C")
values.write()          # -> paper/values/codex_audit_plan.tex
```

which writes plain LaTeX lines (also `parent_delta_lo` and `parent_delta_hi`):

```latex
\defval{parent_delta}{\ensuremath{-0.76}}% raw=-0.764198 ; points, GZ DESI 1 - MNo, CG4 - Control4C
\defval{parent_delta_ci}{\ensuremath{[-4.27,\,+2.78]}}%
\defval{parent_delta_pm}{\ensuremath{-0.76^{+3.54}_{-3.51}}}%
```

and the text prints them with `\val{parent_delta_pm}` (estimate with its 95% interval
as offsets) or `\val{parent_delta}` (macros in
[`paper/cgvalues.sty`](paper/cgvalues.sty)). LaTeX stops on an undefined or
duplicated key, and the pipeline checks both before compiling.

### Why `\defval` macros rather than Jinja2 + JSON

The previous project (CG_Gals) wrote every result to a JSON file and rendered
the manuscript from a Jinja2 template. Both approaches were compared before
choosing; the full comparison is in [`docs/architecture.md`](docs/architecture.md#persistence-of-results-macros-versus-jinja2).

| | Jinja2 template + JSON | `\defval` macros (chosen) |
|---|---|---|
| Manuscript source | a template; the `.tex` is a build product | an ordinary `.tex`, edited and compiled as is |
| Compiling without Python (Overleaf, co-authors, journal) | no | yes |
| Editing the text | in the template only; edits to the rendered `.tex` are lost | anywhere, one source |
| Missing or duplicated value | template error at render time | LaTeX error, plus a check before compiling |
| Tracing a number to its script | shared JSON, one file for all steps | one fragment per producer, raw value in a comment |
| Reviewing a change of result | diff of the JSON or of the rendered `.tex` | `git diff paper/values/` |
| Loops, conditionals, generated tables | yes | no: tables are written by hand, one `\val` per cell |
| Extra dependency | Jinja2, custom delimiters to avoid LaTeX braces | none (a 30-line `.sty`) |

The only loss is templating logic, which a paper with hand-written tables does
not need. If a large generated table is ever needed, a producer can write that
table as its own `.tex` file next to its fragment.

The idea of a `macros.tex` made of `\newcommand{\value_name}{value}` lines is
kept, with one change: TeX command names cannot contain digits or underscores,
so `\newcommand{\hi_slope_2}` is not valid LaTeX. Values are therefore stored
with `\defval{hi_slope_2}{...}` and printed with `\val{hi_slope_2}`, which also
gives the duplicate and undefined-key errors for free.

## Library and producers

* **Library** (`src/cg3/`): `paths` (every path), `latex_values` (number
  formatting and value fragments), `producers` (registry of the scripts),
  `runner` (runs a producer in a subprocess and archives its report), `paper`
  (manuscript/value checks, LaTeX build), and `main` (the `python -m cg3`
  orchestration). These modules only define functions and classes; they are
  covered by `tests/`.
* **Producers**: scripts that compute results, print a report and write their
  value fragment. The brainstorm scripts live under `brainstorm/`; the registered Paper III
  census producers live under `analyses/`.

See [`docs/architecture.md`](docs/architecture.md) for conventions (value keys,
adding a producer, checks and exit codes).

## Rules of the project

The brainstorm adopted four rules (see `brainstorm/plan_action.md`):

1. define the parent sample before the CG label;
2. pair every null result with a positive control measured in the same data;
3. declare each contrast confirmatory or exploratory, with its number of variants;
4. register every new analysis in [`docs/registre_analyses.md`](docs/registre_analyses.md)
   **before** running it. No new exploratory analysis on SDSS outside the plan.

All results of the brainstorm scripts are exploratory.

## Status

The SDSS census (R-2026-04) freezes 764 parent cores and 2,292 satellites.
Of the 245 cores in the common window, 38 match historical CG4 quartets
exactly, 205 match Control4C, and two have partial membership overlap. The
paper includes the membership map, attrition and isolation counts.

The optical analyses (R-2026-05 and R-2026-06) count distinct spectroscopic
neighbours and compare the disturbance score in two velocity ranges, both
against an isolated reference and against matched projected neighbours.
Only two slow and one faster configuration have visual matches. The paper
reports the measured contrasts. The radio mass calibration remains open.

Rebuild the census, both optical analyses, figures and PDF offline:

```bash
.venv/bin/python -m cg3 --only codex_freeze_parent codex_parent_census codex_optical_pairs codex_visual_control --paper
```

See [the catalogue description](data/README.md#registered-paper-iii-parent-census)
for the schema and hashes. The resulting manuscript is `output/paper/paper.pdf`.
