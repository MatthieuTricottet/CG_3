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
* `morphology_match/`: 3″ VizieR (CfA mirror) cones around the 3 857 distinct
  galaxies of the four frozen Paper II samples, downloaded on 4 December 2026
  by `analyses/fetch_morphology_matches.py` for R-2026-07: Meert et al. (2015,
  J/MNRAS/446/3943/catalog, the parent sample of DS18, with its DR7 objID) and
  Nair & Abraham (2010, J/ApJS/186/427/table2, visual T-types). `sources.json`
  records the request and the SHA-256 of each extract.
* `redshift_completion/`: cones of radius min(3θ_G, 60′) around the 764 frozen
  parent cores, downloaded on 4 and 5 December 2026 for R-2026-11 and assembled
  by `analyses/fetch_redshift_completion.py`. SDSS DR17 galaxies with r < 17.77
  (Petrosian r and r50, SpecObj redshift); Legacy Surveys DR9 positions and
  r-band quality flags only, without Tractor shapes or fluxes (rule 5); DESI DR1
  positions and redshifts at z < 0.05; LAMOST DR5 galaxy spectra; NED redshifts
  of the galaxies absent from Lim that none of these surveys measured.
  `sources.json` records the queries and the SHA-256 of each file.

Re-fetching (`python -m cg3 --include-data`) may give slightly different
extracts if a service has changed; the committed files are the ones used for
the archived reports.

## `derived/`: tables built from the inputs

`wp0_galaxies_master.csv` (3124 galaxies) and `wp0_quartets_master.csv`
(781 quartets: 62 CG4, 16 splits and 703 Control4C), built by
`brainstorm/gemini_tests/prepare_crossmatch_wp0.py`.

### Registered Paper III parent census

The four tables in `derived/parent_freeze/` implement registry entry R-2026-04
using the local Paper II and 30 November WP0 snapshots. Regenerate them, the
sky figure data and the manuscript without a catalogue download:

    .venv/bin/python -m cg3 --only codex_freeze_parent codex_parent_census --paper

- `cores.csv` has one row per physical Lim host (`Group`). The four SDSS
  identifiers give the roster, starting with the BGG and then the three
  nearest eligible companions. Read all object, spectrum and radio identifiers
  as strings. `rij` is the median projected pair separation in proper kpc at
  the mean CMB redshift `zq`. The enclosing-circle centre is in degrees, its
  radius in arcsec. `logM180` is the inherited Lim host mass on the PC scale.
  `sample` is the historical quartet reproduced by the four IDs, or
  `unmatched`. `exact_uid` links to the WP0 archive. `overlap_n` and
  `overlap_uids` also identify the strongest partial overlap and any ties.
  That archive retains all 62 non-split CG4 and 16 split systems.
- `internal` and `external` record at least one qualifying fifth galaxy in
  the search disc in the same or another Lim host. The `_spec` versions use
  spectroscopic neighbours. `theta_ratio_dv` is the distance to the nearest
  eligible velocity-concordant neighbour divided by the enclosing radius
  (infinity for an empty pilot search region). `n_elig` includes the BGG.
  `n_es` counts satellites with a decisive E/S label.
- `satellites.csv` links by `Group`. `core_rank` runs from 2 to 4, while
  `rank_dist` retains the position among *all* host members. RA and Dec are in
  degrees, `M_r` is an absolute magnitude, `z` is in the CMB frame and
  `zobs` is heliocentric. The Lim row ID from PC selects the original row for
  `z_src` (spectroscopic codes 0, 1, 2, 5, 6). `log_mass` uses the finite,
  positive PC MPA–JHU log stellar mass. `es_label` uses the per-object frozen
  class and the historical GZ1 vote fallback for objects outside the freeze.
  Only E and S enter the isolation morphology denominator.
- `coord_target` is membership in the archived coordinate list for GZ DESI
  and the two radio cone searches. `disturbance` is 1 − MNo for the nearest
  GZ DESI counterpart within 3 arcsec. `primary_complete` requires a
  spectroscopic redshift, mass and score. Exact quartet identity determines
  subsequent eligibility for the two-arm comparison. `tractor_target` follows
  the distinct DR9 request list (all historical CG4 and splits, controls with
  `rij <= 219`). `tractor_shape` requires SER/DEV/EXP, a positive scale
  radius and finite ellipticity modulus below one.
- `n_coord_target` in the core table counts archived member positions out of
  four. The radio ID columns list the distinct candidates in ALFALFA α.100 or
  FASHI DR1 (separated by |). `*_ambiguous_ids` identify sources consistent
  with multiple members of the same core. `n_alfalfa` and `n_fashi` count
  distinct sources found in the extract. For an incompletely targeted core
  a positive count is a lower limit and an empty search is recorded as
  missing. A zero for a fully targeted core means zero catalogue candidates.
  Footprint masks, local sensitivities and flux upper limits are separate inputs.
- `attrition.csv` gives marginal and joint counts by exact status, for all
  hosts and the inclusive 94–219 kpc window. Optical availability counts
  satellites. Radio targeting includes the BGG, and candidate-core counts
  describe the archived cones before any footprint restriction.
  `isolation.csv` counts the four neighbour configurations in the wider
  `rij <= 450`, `n_elig >= 5` domain, before and after the E/S requirement.
  `sha256.json` fingerprints the source and output tables and the environment
  lock. The tables and the figure can be regenerated offline with the command above.

### Registered optical comparisons

`codex_optical_pairs` (R-2026-05) reads the parent census and the full Lim
catalogue and saves the velocity classes, neighbour IDs and separations in
`output/optical/satellite_pairs.csv`. The two entries for object
1237657591393157322 in Lim 3103 resolve to its PC row. Dropping every self-ID
prevents an artificial P30 companion.

`external/visual_control/` contains the 4 December 2026 inputs of R-2026-06.
They comprise SDSS DR16 PhotoObjAll Petrosian r magnitudes and angular radii,
and the median r-band PSF in each target's Legacy Imaging Surveys DR8 brick.
The northern region uses BASS/MzLS and the southern region DECaLS.
The archived query, survey URLs and hashes of the three original brick
tables are in `sources.json`. To refetch just these public measurements use
`python -m cg3 --only codex_fetch_visual_inputs`. The regular reproduction
command uses the two small local extracts. Brick PSF sizes describe the
field around the target. Individual seeing estimates for the resolved
galaxies were not used. [DR8 field definitions](https://www.legacysurvey.org/dr8/files/)

`codex_visual_control` matches pairs separately in the two velocity classes.
`output/optical/visual_matches.csv` lists both optical and neighbouring object
IDs, Lim host IDs, the four matching measurements and the scores. Components
for uncertainty resampling link pairs that share any of those hosts. The
article figure plots each matched score difference directly.

`external/visual_control/dr8_brick_psf_parent.csv` (and `sources_parent.json`,
produced by `gemini_fetch_visual_psf_parent`) extends the DR8 brick-level
$r$-band PSF seeing lookup to all 2,292 frozen parent satellites for R-2026-12.
`gemini_optical_completed` combines `Lim+17` with the R-2026-11 redshift
completion tables (`external/redshift_completion/`) to re-evaluate the window
P30 contrast against fibre-collision incompleteness and to run the exact
R-2026-06 appearance-matched visual control across all 764 parent hosts,
writing `output/optical/completed_pairs_parent.csv`,
`output/optical/visual_matches_parent.csv`, and
`paper/figures/optical_completed.dat`.

### Registered H I and structural isolation inputs (R-2026-08, R-2026-09, and R-2026-10)

`external/hi_catalogs/` stores the full public ALFALFA $\alpha.100$ table
(`alfalfa_a100.csv`, 31,502 sources, Haynes et al. 2018) and the earlier FASHI
DR1 Table 2 snapshot (`fashi_dr1.csv`, 41,741 sources, Zhang et al. 2024),
together with their download URLs and SHA-256 hashes in `sources.json`
(`gemini_fetch_hi_catalogs`). Following amendment R-2026-10, `gemini_hi_cores`
uses ALFALFA $\alpha.100$ together with the full **FASHI DR2** Table 2 stored
in `FASHI DR2/Table2_FASHI_DR2_Extragalactic_Hi_Source_Catalog.csv` (156,411
sources, Zhang et al. 2026) strictly separately, evaluating footprint
membership, annulus local rms, heliocentric galaxy-anchored associations,
offset-position beam confusion, and left-censored Tobit models, and writing
`output/hi/parent_cores_hi.csv` and the figure tables in `paper/figures/`.
`gemini_hi_validation` (R-2026-13) cross-calibrates observed masses and local
censoring limits across the 483 shared-footprint cores (writing
`output/hi/cross_survey_overlap.csv`) and evaluates the pre-specified Tobit
sensitivity suite ($W_{50}\in\{150,300\}\,\mathrm{km\,s^{-1}}$, halo mass
$M_{180}$, unambiguous detections, and `Control4C`-only slopes).

`external/structure_control/` stores Legacy Surveys DR9 Tractor shapes
(`ls_dr9_tractor_parent.csv`, 2,290/2,292 matched SDSS parent satellites at
$z \le 0.0452$; `sources.json` records the TAP query and SHA-256 hash),
produced by `gemini_fetch_tractor_parent`. `gemini_structure_isolation`
(R-2026-09) evaluates the exploratory ellipticity and Sérsic isolation
diagnostic across all 764 frozen parent cores and writes
`output/structure/satellites_structure.csv` and
`paper/figures/structure_isolation.dat`.

## Running the R-2026-19 Millennium comparison

The [public light cones](https://doi.org/10.7910/DVN/WGOPCO) provide aligned galaxy
positions, observed and cosmological redshifts, absolute magnitudes, stellar masses
and snapshot identifiers. The published file specification does not include host IDs
or redshift-space compact-group memberships. The authors describe derived data as
available on request in their [assembly paper](https://doi.org/10.1093/mnras/stab535).
The SDSS analysis runs offline with `python -m cg3 --only codex_all_core_pairs`.

Once membership assignments are available for the same cone, run
`python analyses/millennium_core_pairs.py --galaxies galaxies.csv --cg-members cg_members.csv --h H`
with the native simulation value of H0/100. The two CSV files have the following fields.

- `galaxies.csv` contains one row per galaxy in the full apparent-magnitude-limited
  population, including ordinary hosts. Use a unique cone-row identifier `objid` and
  a cone-host identifier `Group` (distinguish periodic replicas). Include the native
  columns `ra,dec,z_obs,z_cosmo,sdss_r_obs,abs_r,stellarMass,x,y,z`, with sky angles
  in degrees, `abs_r` in M−5 log h, stellar mass in solar masses/h, and Cartesian
  light-cone coordinates in comoving Mpc/h. A snapshot galaxy identifier alone need
  not uniquely identify a replica. Keep all members of eligible hosts before applying
  the brightest-galaxy redshift cut.
- `cg_members.csv` contains `uid,objid` for every member of each published
  redshift-space compact group in that same cone, including chance alignments.
  Supply the original group memberships before selecting multiplicity four or
  requiring a common host. Encode both identifiers consistently across the files.

The script selects the two populations in observed coordinates, applies the SDSS
distance convention for projected cuts, and prints the host-bootstrap differences
for projected P30 and for P30 also within 60 physical kpc in 3D. The real-space
positions enter only the second measurement.
