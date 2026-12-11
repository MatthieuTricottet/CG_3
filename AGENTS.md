# Instructions for AI agents working in CG_3

Read by Codex and Antigravity directly and by Claude Code through `CLAUDE.md`.

- **Scope: Paper III only** (SDSS, z ≈ 0, frozen parent of 764 cores). Paper IV
  (DESI, GAMA, pre-registration) lives in the sibling repository [CG_4](https://github.com/MatthieuTricottet/CG_4) since
  11 December 2026. Put nothing for Paper IV here: no script, value fragment,
  registry entry or document. CG_4 imports the `cg3` library and the frozen SDSS
  tables from this checkout, so keep `cg3` backward compatible and tested.
- **Read first:** [`README.md`](README.md) (layout, pipeline, how numbers reach the
  manuscript) and [`docs/architecture.md`](docs/architecture.md).
- **Rules** ([`brainstorm/plan_action.md`](brainstorm/plan_action.md), § 2): define the
  parent before the CG label; pair every null with a positive control; declare
  confirmatory or exploratory; register every analysis in
  [`docs/registre_analyses.md`](docs/registre_analyses.md) before running it (series
  `R-AAAA-NN`; no SDSS fishing outside registered tasks).
- **Numbers** reach the manuscript only through producers and `\val{key}`; intervals
  are 95 % and printed $x^{+a}_{-b}$ with `\val{key_pm}`. "cupcake" marks an
  unverified estimate.
- **Commits:** registration and results together, then a "Record commit <hash> for
  R-AAAA-NN" commit that writes the hash into the registry. Commit or push only when
  Matthieu asks.
- Several agents (Claude, Codex, Antigravity) edit this repository: re-read a file
  just before editing it and never overwrite another agent's changes.
