# Input data

All paths are defined in `src/cg3/paths.py`; no script builds them by hand.
Files here are inputs: only the data producers (`python -m cg3 --include-data`)
rewrite anything under `data/`.

Third-party catalogues stay under the terms of their providers; cite the
original papers when using them.

## `paper2/`: tables of Papers I and II

Copied into this project on 4 December 2026 from the CG_Gals repository
(`data/`), as used for Paper II.

| File | Content |
|---|---|
| `SDSS(L) galaxy.dat`, `SDSS(L) group.dat` | SDSS DR7 group catalogue of Lim et al. (2017); the galaxy file is 64 MB |
| `PC_Gals.csv`, `PC_Groups.csv` | parent cores: BGG and its three closest projected companions, all hosts |
| `CG4_*.csv` | the CG4 compact groups of Paper I |
| `Control4C_*.csv`, `Control4B_*.csv`, `RG4_*.csv` | control samples of Paper II |
| `CG_Bozzio.csv` | CG members with morphological probabilities (VizieR cross-match), used to compare with M. Bozzio's results |
| `processed_sample.pkl` | processed galaxy sample of Paper II (pandas pickle) |
| `galspecindx_dr12.csv`, `galspecline_dr16.csv`, `sdss_spectral_provenance_dr12.csv` | SDSS MPA-JHU spectral indices and lines |
| `simard2011_subset.csv` | bulge-disc decompositions of Simard et al. (2011) |
| `sdss_size_columns.csv` | SDSS Petrosian radii in r (R50, R90) and PSF width |
| `Spearman_Dom_vs_NonDom.csv` | Spearman correlations in dominated and non-dominated control groups (CG_Gals exploration) |
| `attic/` | retired files, kept for provenance only (see `attic/README.md`) |

## `paper2_freeze/`: frozen state of Paper II

Freeze of 20 November 2026, before the rewrite of Paper II. `SUMMARY_FREEZE.md`
summarises it; `provenance.json` gives the CG_Gals commit, the software
versions and the SHA-256 of every input. `tables/01_frozen_galaxy_labels.csv`
holds the frozen morphological labels used by the parent-first analyses, and
`median_separation/tables/` the quartet geometry and compactness-matched pairs.

## `external/`: external catalogues

* `cg_gals_audit/`: the Domínguez Sánchez et al. (2018) morphological catalogue
  (`ds18/`, VizieR ReadMe and table) and an SDSS DR7 to DR8 identifier map
  (`photoobjdr7_map.csv`), from the cache of the CG_Gals statistical audit,
  copied on 4 December 2026.
* `wp0_fetched/`: extracts downloaded on 30 November 2026 by
  `brainstorm/gemini_tests/fetch_wp0_catalogs.py` and
  `fetch_tour2_tractor_fashi.py`: Simard et al. (2011) B/T, Galaxy Zoo DESI
  (Walmsley et al. 2023), AllWISE, ALFALFA α.100 (Haynes et al. 2018), FASHI
  DR1 (Zhang et al. 2024) and its sky density, SDSS photometric shapes and
  `galSpecIndx`, MaNGA DRPall, and Legacy Surveys DR9 Tractor shapes.
  `gal_coord_key.tsv` and `quartet_coord_key.tsv` are the coordinate lists sent
  to the services.

Re-fetching (`python -m cg3 --include-data`) may give slightly different
extracts if a service has changed; the committed files are the ones used for
the archived reports.

## `derived/`: tables built from the inputs

`wp0_galaxies_master.csv` (3124 galaxies) and `wp0_quartets_master.csv`
(781 quartets: 62 CG4, 16 splits and 703 Control4C), built by
`brainstorm/gemini_tests/prepare_crossmatch_wp0.py`.
