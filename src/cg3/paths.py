"""Single source of truth for every path used by the CG3 project.

Everything (the ``cg3`` library, the pipeline entry point and the archived
brainstorm scripts) imports its paths from this module instead of building
them from ``__file__``. Moving a directory therefore means editing one line.

The project root is the first ancestor of this file that contains both
``pyproject.toml`` and ``src/cg3``. It can be overridden with the ``CG3_ROOT``
environment variable, which is validated at import time so that a run can
never silently read data from, or write results into, another checkout.
"""

from __future__ import annotations

import os
from collections.abc import Mapping
from pathlib import Path

ROOT_ENV_VAR = "CG3_ROOT"


def is_project_root(candidate: Path) -> bool:
    """Return True if *candidate* looks like a CG3 checkout."""
    return (candidate / "pyproject.toml").is_file() and (candidate / "src" / "cg3").is_dir()


def find_project_root(start: Path) -> Path:
    """Return the first directory, from *start* upwards, that is a CG3 checkout.

    Raises
    ------
    RuntimeError
        If no ancestor qualifies (for instance when ``cg3`` was installed
        non-editably into site-packages).
    """
    start = start.resolve()
    for candidate in (start, *start.parents):
        if is_project_root(candidate):
            return candidate
    raise RuntimeError(
        f"No CG3 checkout found above {start}. Install the package in editable "
        f"mode (`pip install -e .`) or set {ROOT_ENV_VAR} to the checkout path."
    )


def resolve_project_root(environ: Mapping[str, str] = os.environ) -> Path:
    """Return the project root, honouring and validating ``CG3_ROOT``."""
    override = environ.get(ROOT_ENV_VAR)
    if override:
        root = Path(override).expanduser().resolve()
        if not is_project_root(root):
            raise RuntimeError(f"{ROOT_ENV_VAR}={override!r} is not a CG3 checkout "
                               "(expected pyproject.toml and src/cg3 inside).")
        return root
    return find_project_root(Path(__file__).parent)


PROJECT_ROOT = resolve_project_root()

# --------------------------------------------------------------------------- inputs
DATA_DIR = PROJECT_ROOT / "data"

# Frozen Paper II inputs (copy of CG_Gals/data used for Papers I-II).
PAPER2_DATA = DATA_DIR / "paper2"
LIM_GALAXIES = PAPER2_DATA / "SDSS(L) galaxy.dat"      # Lim et al. (2017) galaxy catalogue
LIM_GROUPS = PAPER2_DATA / "SDSS(L) group.dat"         # Lim et al. (2017) group catalogue
PARENT_GALAXIES = PAPER2_DATA / "PC_Gals.csv"          # members of the 764 parent hosts
PROCESSED_SAMPLE = PAPER2_DATA / "processed_sample.pkl"

# Tables frozen for the Paper II referee round (CG_Gals/results/referee_freeze_20261120).
PAPER2_FREEZE = DATA_DIR / "paper2_freeze"
FROZEN_GALAXY_LABELS = PAPER2_FREEZE / "tables" / "01_frozen_galaxy_labels.csv"
FROZEN_GEOMETRY_TABLES = PAPER2_FREEZE / "median_separation" / "tables"

# External catalogues fetched once and frozen (see data/README.md for dates and sources).
EXTERNAL_DATA = DATA_DIR / "external"
WP0_FETCHED = EXTERNAL_DATA / "wp0_fetched"            # VizieR / IRSA / SkyServer / Data Lab extracts
VISUAL_INPUTS = EXTERNAL_DATA / "visual_control"
VISUAL_PHOTOMETRY = VISUAL_INPUTS / "sdss_petrosian.csv"
VISUAL_PSF = VISUAL_INPUTS / "dr8_brick_psf.csv"
VISUAL_PSF_PARENT = VISUAL_INPUTS / "dr8_brick_psf_parent.csv"
CG_GALS_AUDIT_CACHE = EXTERNAL_DATA / "cg_gals_audit"  # DS18 catalogue and DR7-DR8 identifier map
MORPHOLOGY_MATCH = EXTERNAL_DATA / "morphology_match"  # R-2026-07 cones on Meert+15 and Nair & Abraham 2010
MEERT_CONES = MORPHOLOGY_MATCH / "meert2015_cone3.tsv"
NAIR_CONES = MORPHOLOGY_MATCH / "nair2010_cone3.tsv"
HI_CATALOGS = EXTERNAL_DATA / "hi_catalogs"            # R-2026-08 full ALFALFA a.100 and FASHI DR1 tables
ALFALFA_FULL = HI_CATALOGS / "alfalfa_a100.csv"
FASHI_DR1_FULL = HI_CATALOGS / "fashi_dr1.csv"
FASHI_DR2_FULL = DATA_DIR / "FASHI DR2" / "Table2_FASHI_DR2_Extragalactic_Hi_Source_Catalog.csv"
STRUCTURE_INPUTS = EXTERNAL_DATA / "structure_control" # R-2026-09 full parent DR9 Tractor shapes
TRACTOR_PARENT = STRUCTURE_INPUTS / "ls_dr9_tractor_parent.csv"
REDSHIFT_COMPLETION = EXTERNAL_DATA / "redshift_completion"  # R-2026-11 cones around the parent cores
ZC_SDSS = REDSHIFT_COMPLETION / "sdss_dr17_cones.csv"        # r < 17.77 galaxies, Petrosian r50, SpecObj z
ZC_LEGACY = REDSHIFT_COMPLETION / "ls_dr9_quality.csv"       # positions and r-band quality flags only
ZC_DESI = REDSHIFT_COMPLETION / "desi_dr1_redshifts.csv"     # z < 0.05, positions and redshifts only
ZC_LAMOST = REDSHIFT_COMPLETION / "lamost_dr5_redshifts.csv"
ZC_NED = REDSHIFT_COMPLETION / "ned_redshifts.csv"

# Tables derived from the inputs above by brainstorm/gemini_tests/prepare_crossmatch_wp0.py.
DERIVED_DATA = DATA_DIR / "derived"
WP0_GALAXIES_MASTER = DERIVED_DATA / "wp0_galaxies_master.csv"
WP0_QUARTETS_MASTER = DERIVED_DATA / "wp0_quartets_master.csv"
PARENT_FREEZE = DERIVED_DATA / "parent_freeze"
PARENT_CORES = PARENT_FREEZE / "cores.csv"
PARENT_SATELLITES = PARENT_FREEZE / "satellites.csv"
PARENT_ATTRITION = PARENT_FREEZE / "attrition.csv"
PARENT_ISOLATION = PARENT_FREEZE / "isolation.csv"

# ---------------------------------------------------------------------------- code
SOURCE_DIR = PROJECT_ROOT / "src"
BRAINSTORM_DIR = PROJECT_ROOT / "brainstorm"
ANALYSES_DIR = PROJECT_ROOT / "analyses"

# --------------------------------------------------------------------------- outputs
PAPER_DIR = PROJECT_ROOT / "paper"
PAPER_MAIN_TEX = PAPER_DIR / "paper.tex"
MEMBERSHIP_FIG_DATA = PAPER_DIR / "figures" / "partial_members.dat"
OPTICAL_FIG_DATA = PAPER_DIR / "figures" / "optical_effects.dat"
VISUAL_FIG_DATA = PAPER_DIR / "figures" / "visual_matches.dat"
OPTICAL_COMPLETED_FIG_DATA = PAPER_DIR / "figures" / "optical_completed.dat"
HI_FIG_DATA = PAPER_DIR / "figures" / "hi_cores.dat"
HI_CONTRAST_FIG_DATA = PAPER_DIR / "figures" / "hi_contrasts.dat"
HI_VALIDATION_FIG_DATA = PAPER_DIR / "figures" / "hi_validation.dat"
STRUCTURE_FIG_DATA = PAPER_DIR / "figures" / "structure_isolation.dat"
VALUES_DIR = PAPER_DIR / "values"                      # generated \defval fragments (versioned)
VALUES_INDEX = VALUES_DIR / "index.tex"

OUTPUT_DIR = PROJECT_ROOT / "output"                   # not versioned
LOG_DIR = OUTPUT_DIR / "logs"
PAPER_BUILD_DIR = OUTPUT_DIR / "paper"
OPTICAL_ROSTER = OUTPUT_DIR / "optical" / "satellite_pairs.csv"
OPTICAL_COMPLETED_ROSTER = OUTPUT_DIR / "optical" / "completed_pairs_parent.csv"
P30_FOLLOWUP = OUTPUT_DIR / "optical" / "p30_redshift_targets.csv"
P30_POINTINGS = OUTPUT_DIR / "optical" / "p30_priority_pointings.csv"
P30_ARCHIVE = REDSHIFT_COMPLETION / "p30_followup"
HI_ROSTER = OUTPUT_DIR / "hi" / "parent_cores_hi.csv"
HI_VALIDATION_ROSTER = OUTPUT_DIR / "hi" / "cross_survey_overlap.csv"
STRUCTURE_ROSTER = OUTPUT_DIR / "structure" / "satellites_structure.csv"
SIZE_SHAPE_ROSTER = OUTPUT_DIR / "structure" / "satellites_size_shape.csv"  # R-2026-24
SHAPE_DISTANCE_ROSTER = OUTPUT_DIR / "structure" / "satellites_shape_distance.csv"  # R-2026-25
SSFR_RELATIONS_ROSTER = OUTPUT_DIR / "structure" / "satellites_ssfr_relations.csv"  # R-2026-26
ZC_CORE_CHANGES = OUTPUT_DIR / "zcompletion" / "core_changes.csv"
