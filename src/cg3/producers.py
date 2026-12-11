"""Registry of the *producers*: the scripts that compute results for the paper.

A producer is a standalone script. When run, it prints a human-readable report
on stdout (archived next to the script as ``<name>.txt``, as in the brainstorm)
and, for analysis producers, records its headline numbers in a
:class:`cg3.latex_values.ValueStore` named after the producer, which writes
``paper/values/<producer name>.tex``.

The registry lists them in execution order: first the *data* stage (scripts
that rebuild or fetch input tables; off by default because they rewrite
``data/`` and some need the network), then the *analysis* stage, in the
chronological order of the brainstorm rounds.

This module only describes producers; :mod:`cg3.runner` executes them and
:mod:`cg3.main` orchestrates a run.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from cg3 import paths

STAGES = ("data", "analysis")
AUTHORS = ("claude", "codex", "gemini")

CLAUDE_DIR = paths.BRAINSTORM_DIR / "claude_tests"
CODEX_DIR = paths.BRAINSTORM_DIR / "codex_tests"
GEMINI_DIR = paths.BRAINSTORM_DIR / "gemini_tests"

# Input sets shared by several producers.
WP0_TABLES = (paths.WP0_GALAXIES_MASTER, paths.WP0_QUARTETS_MASTER, paths.WP0_FETCHED)


@dataclass(frozen=True)
class Producer:
    """Static description of one producer script.

    Attributes
    ----------
    name
        Unique identifier; also the name of its ValueStore and value fragment.
    author
        LLM that wrote the script during the brainstorm.
    script
        Path of the script, run as ``python <script>`` from the project root.
    stage
        ``"data"`` (rebuilds inputs) or ``"analysis"`` (computes results).
    output
        File receiving the script's stdout; ``None`` keeps it in output/logs only.
    inputs
        Files or directories that must exist for the script to run.
    slow
        True for runs longer than about a minute (toy-model simulations).
    network
        True if the script downloads data.
    description
        One-line summary shown by ``python -m cg3 --list``.
    """

    name: str
    author: str
    script: Path
    stage: str = "analysis"
    output: Path | None = None
    inputs: tuple[Path, ...] = field(default_factory=tuple)
    slow: bool = False
    network: bool = False
    description: str = ""

    def __post_init__(self) -> None:
        if self.stage not in STAGES:
            raise ValueError(f"{self.name}: unknown stage {self.stage!r}.")
        if self.author not in AUTHORS:
            raise ValueError(f"{self.name}: unknown author {self.author!r}.")

    @property
    def records_values(self) -> bool:
        """Analysis producers record values for the paper; data producers do not."""
        return self.stage == "analysis"

    @property
    def values_path(self) -> Path:
        """Value fragment written by this producer."""
        return paths.VALUES_DIR / f"{self.name}.tex"


def _txt(script: Path) -> Path:
    """Conventional stdout archive: the script name with a .txt suffix."""
    return script.with_suffix(".txt")


PRODUCERS: tuple[Producer, ...] = (
    # ------------------------------------------------------------------ data stage
    Producer("gemini_prepare_crossmatch_wp0", "gemini", GEMINI_DIR / "prepare_crossmatch_wp0.py",
             stage="data", inputs=(paths.PAPER2_DATA, paths.LIM_GALAXIES, paths.PROCESSED_SAMPLE),
             description="Rebuild the WP0 master tables (3124 galaxies, 781 quartets) in data/derived."),
    Producer("gemini_fetch_wp0_catalogs", "gemini", GEMINI_DIR / "fetch_wp0_catalogs.py",
             stage="data", network=True, inputs=(paths.WP0_GALAXIES_MASTER, paths.WP0_QUARTETS_MASTER),
             description="Fetch Simard, GZ DESI, AllWISE, ALFALFA, FASHI, SDSS and MaNGA extracts."),
    Producer("gemini_fetch_tour2_tractor_fashi", "gemini", GEMINI_DIR / "fetch_tour2_tractor_fashi.py",
             stage="data", network=True, inputs=(paths.WP0_GALAXIES_MASTER, paths.WP0_QUARTETS_MASTER),
             description="Fetch Legacy Surveys DR9 Tractor shapes and the FASHI sky density."),
    Producer("codex_freeze_parent", "codex", paths.ANALYSES_DIR / "freeze_parent.py", stage="data",
             inputs=(*WP0_TABLES, paths.PARENT_GALAXIES, paths.LIM_GALAXIES, paths.FROZEN_GALAXY_LABELS,
                     paths.PROCESSED_SAMPLE), description="Rebuild the registered SDSS parent census offline."),
    Producer("codex_fetch_visual_inputs", "codex", paths.ANALYSES_DIR / "fetch_visual_inputs.py", stage="data",
             network=True, inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.LIM_GALAXIES,
                                   paths.PARENT_GALAXIES),
             description="Fetch SDSS Petrosian photometry and DR8 brick seeing for the projection control."),
    Producer("claude_fetch_morphology_matches", "claude", paths.ANALYSES_DIR / "fetch_morphology_matches.py",
             stage="data", network=True, inputs=(paths.PAPER2_DATA, paths.FROZEN_GALAXY_LABELS),
             description="Fetch Meert+15 and Nair & Abraham 2010 cones for the R-2026-07 DS18 rescue."),
    Producer("gemini_fetch_hi_catalogs", "gemini", paths.ANALYSES_DIR / "fetch_hi_catalogs.py",
             stage="data", network=True,
             description="Fetch full public ALFALFA alpha.100 and FASHI DR1 HI catalogues for R-2026-08."),
    Producer("gemini_fetch_tractor_parent", "gemini", paths.ANALYSES_DIR / "fetch_tractor_parent.py",
             stage="data", network=True, inputs=(paths.PARENT_SATELLITES,),
             description="Fetch Legacy Surveys DR9 Tractor shapes for all 2,292 SDSS parent satellites (R-2026-09)."),
    Producer("claude_fetch_redshift_completion", "claude", paths.ANALYSES_DIR / "fetch_redshift_completion.py",
             stage="data", network=True, inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.LIM_GALAXIES),
             description="Fetch SDSS DR17, LS DR9 flags, DESI DR1, LAMOST DR5 and NED redshifts around the parent "
                         "cores (R-2026-11)."),
    Producer("gemini_fetch_visual_psf_parent", "gemini", paths.ANALYSES_DIR / "fetch_visual_psf_parent.py",
             stage="data", network=True, inputs=(paths.PARENT_SATELLITES,),
             description="Fetch Legacy Surveys DR8 brick-level r-band seeing for all 2,292 parent satellites (R-2026-12)."),
    # ------------------------------------------------------------------ round 1 (30 Nov 2026)
    Producer("codex_pilote_morphologie", "codex", CODEX_DIR / "pilote_morphologie.py",
             output=_txt(CODEX_DIR / "pilote_morphologie.py"),
             inputs=(paths.FROZEN_GALAXY_LABELS, paths.FROZEN_GEOMETRY_TABLES, paths.CG_GALS_AUDIT_CACHE,
                     paths.PAPER2_DATA / "Control4C_Gals.csv"),
             description="DS18 E/S0/late contrasts on matched pairs and E/S0 gradient in Control4C."),
    Producer("claude_chiffres_cadrage", "claude", CLAUDE_DIR / "chiffres_cadrage.py",
             output=_txt(CLAUDE_DIR / "chiffres_cadrage.py"),
             description="NFW overdensity radii, DESI BGS depth and volume, statistical power wall."),
    Producer("claude_pilote_orientation_jouet", "claude", CLAUDE_DIR / "pilote_orientation_jouet.py",
             output=CLAUDE_DIR / "resultats_orientation.txt", slow=True,
             description="Toy model of the orientation bias of the HMCG selection (~5 min)."),
    Producer("claude_analyse_orientation_split", "claude", CLAUDE_DIR / "analyse_orientation_split.py",
             output=_txt(CLAUDE_DIR / "analyse_orientation_split.py"), slow=True,
             description="Toy model: poor versus rich hosts and the R_ij-sigma_v correlation (~1 min)."),
    Producer("claude_purete_compagnon", "claude", CLAUDE_DIR / "purete_compagnon.py",
             output=_txt(CLAUDE_DIR / "purete_compagnon.py"),
             description="Purity of a projected close companion, with and without a velocity cut."),
    Producer("claude_verif_donnees_reelles", "claude", CLAUDE_DIR / "verif_donnees_reelles.py",
             output=_txt(CLAUDE_DIR / "verif_donnees_reelles.py"), inputs=(paths.PAPER2_DATA,),
             description="R_ij-sigma_v in Control4C, CG4 hosts versus Control4C, close satellite pairs."),
    Producer("gemini_test_concentration_jouet", "gemini", GEMINI_DIR / "test_concentration_jouet.py",
             output=_txt(GEMINI_DIR / "test_concentration_jouet.py"), slow=True,
             description="Toy model with halo-concentration scatter and assembly bias (~1 min)."),
    Producer("gemini_verif_donnees_gemini", "gemini", GEMINI_DIR / "verif_donnees_gemini.py",
             output=_txt(GEMINI_DIR / "verif_donnees_gemini.py"),
             inputs=(paths.PAPER2_DATA, paths.LIM_GALAXIES),
             description="Hosts, continuous isolation, Simard structure, stellar clocks, the 16 splits."),
    Producer("gemini_analyse_wp0_complete", "gemini", GEMINI_DIR / "analyse_wp0_complete.py",
             output=_txt(GEMINI_DIR / "analyse_wp0_complete.py"), inputs=WP0_TABLES,
             description="WP0 multi-wavelength contrasts: structure, GZ DESI, AllWISE, HI, clocks."),
    # ------------------------------------------------------------------ round 2 (30 Nov 2026)
    Producer("codex_tour2", "codex", CODEX_DIR / "tour2.py", output=_txt(CODEX_DIR / "tour2.py"),
             inputs=(*WP0_TABLES, paths.FROZEN_GALAXY_LABELS, paths.FROZEN_GEOMETRY_TABLES,
                     paths.PARENT_GALAXIES, paths.LIM_GALAXIES, paths.PROCESSED_SAMPLE),
             description="Ellipticity x activity interaction; parent-first isolation and the 4-cell table."),
    Producer("claude_tour2_controle_positif", "claude", CLAUDE_DIR / "tour2_controle_positif.py",
             output=_txt(CLAUDE_DIR / "tour2_controle_positif.py"), inputs=(*WP0_TABLES, paths.LIM_GALAXIES),
             description="Positive control of the GZ DESI null with close physical pairs; f_max bound."),
    Producer("claude_tour2_effectifs_gama_desi", "claude", CLAUDE_DIR / "tour2_effectifs_gama_desi.py",
             output=_txt(CLAUDE_DIR / "tour2_effectifs_gama_desi.py"),
             description="Expected 'external-neighbour-only' cores in GAMA and DESI."),
    Producer("gemini_tour2_tests_decisifs", "gemini", GEMINI_DIR / "tour2_tests_decisifs.py",
             output=_txt(GEMINI_DIR / "tour2_tests_decisifs.py"),
             inputs=(*WP0_TABLES, paths.LIM_GALAXIES, paths.LIM_GROUPS, paths.PROCESSED_SAMPLE),
             description="Tractor shapes, positive controls of WP0 nulls, galaxy-anchored HI, 22 cores."),
    # ------------------------------------------------------------------ last pass (30 Nov 2026)
    Producer("codex_audit_plan", "codex", CODEX_DIR / "audit_plan.py", output=_txt(CODEX_DIR / "audit_plan.py"),
             inputs=(*WP0_TABLES, paths.LIM_GALAXIES, paths.PARENT_GALAXIES),
             description="Calibrated optical bound Delta_Y/A, exact parent cores, HI in heliocentric velocity."),
    Producer("claude_tour3_derniere_passe", "claude", CLAUDE_DIR / "tour3_derniere_passe.py",
             output=_txt(CLAUDE_DIR / "tour3_derniere_passe.py"),
             inputs=(*WP0_TABLES, paths.LIM_GALAXIES, paths.PARENT_GALAXIES),
             description="HI detection slope at fixed composition; ellipticity gradient in Control4C."),
    # ------------------------------------------------------------------ round 4 (4 Dec 2026)
    Producer("claude_tour4_callen_desi", "claude", CLAUDE_DIR / "tour4_callen_desi.py",
             output=_txt(CLAUDE_DIR / "tour4_callen_desi.py"),
             inputs=(paths.WP0_GALAXIES_MASTER, paths.WP0_FETCHED / "ls_dr9_tractor.csv"),
             description="DESI DR1 (Callen et al.): expected quartets, power, sequential design, resolution."),
    Producer("claude_tour4_preenregistrement_plan", "claude", CLAUDE_DIR / "tour4_preenregistrement_plan.py",
             output=_txt(CLAUDE_DIR / "tour4_preenregistrement_plan.py"), inputs=(paths.WP0_GALAXIES_MASTER,),
             description="Design numbers of the Paper IV pre-registration (boundaries, power, Holm weights)."),
    Producer("codex_parent_census", "codex", paths.ANALYSES_DIR / "parent_census.py",
             inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.PARENT_ATTRITION, paths.PARENT_ISOLATION,
                     paths.WP0_QUARTETS_MASTER, paths.WP0_GALAXIES_MASTER),
             description="Tabulate registered membership, attrition and isolation counts for Paper III."),
    Producer("codex_optical_pairs", "codex", paths.ANALYSES_DIR / "optical_pairs.py",
             inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.LIM_GALAXIES, paths.PARENT_GALAXIES),
             description="Recompute P30 and the velocity-sliced optical calibration with distinct galaxies."),
    Producer("codex_visual_control", "codex", paths.ANALYSES_DIR / "visual_control.py",
             inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.LIM_GALAXIES, paths.PARENT_GALAXIES,
                     paths.VISUAL_PHOTOMETRY, paths.VISUAL_PSF),
             description="Match spectroscopic pairs to velocity-discordant optical neighbours."),
    Producer("claude_satellite_morphology_radius", "claude", paths.ANALYSES_DIR / "satellite_morphology_radius.py",
             output=_txt(paths.ANALYSES_DIR / "satellite_morphology_radius.py"),
             inputs=(paths.FROZEN_GALAXY_LABELS, paths.FROZEN_GEOMETRY_TABLES, paths.CG_GALS_AUDIT_CACHE,
                     paths.MEERT_CONES, paths.NAIR_CONES, paths.LIM_GALAXIES, paths.PAPER2_DATA),
             description="R-2026-07: E/S0/late satellites versus distance to the BGG, four samples, mass bins."),
    Producer("gemini_hi_cores", "gemini", paths.ANALYSES_DIR / "hi_cores.py",
             inputs=(paths.PARENT_CORES, paths.PARENT_GALAXIES, paths.ALFALFA_FULL, paths.FASHI_DR2_FULL),
             description="R-2026-08/10: Censored HI deficiency (ALFALFA a.100 & FASHI DR2), local rms, and offset confusion."),
    Producer("gemini_structure_isolation", "gemini", paths.ANALYSES_DIR / "structure_isolation.py",
             inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.PARENT_GALAXIES,
                     paths.TRACTOR_PARENT, paths.PAPER2_DATA / "galspecindx_dr12.csv"),
             description="R-2026-09: Exploratory Tractor ellipticity and Sersic vs core isolation across 764 parent cores."),
    Producer("claude_redshift_completion_census", "claude", paths.ANALYSES_DIR / "redshift_completion_census.py",
             output=_txt(paths.ANALYSES_DIR / "redshift_completion_census.py"),
             inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.LIM_GALAXIES, paths.ZC_SDSS, paths.ZC_LEGACY,
                     paths.ZC_DESI, paths.ZC_LAMOST, paths.ZC_NED, paths.OPTICAL_ROSTER),
             description="R-2026-11: galaxies missing from Lim around the parent cores and the redshifts recovered."),
    Producer("gemini_optical_completed", "gemini", paths.ANALYSES_DIR / "optical_completed.py",
             inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.PARENT_GALAXIES, paths.LIM_GALAXIES,
                     paths.ZC_SDSS, paths.ZC_LEGACY, paths.ZC_DESI, paths.ZC_LAMOST, paths.ZC_NED,
                     paths.VISUAL_PSF_PARENT),
             description="R-2026-12: Completed-redshift optical pairs and full-parent appearance-matched visual control."),
    Producer("gemini_hi_validation", "gemini", paths.ANALYSES_DIR / "hi_validation.py",
             inputs=(paths.PARENT_CORES, paths.PARENT_GALAXIES, paths.HI_ROSTER),
             description="R-2026-13: ALFALFA vs FASHI DR2 cross-survey validation and Tobit sensitivity audit."),
    Producer("claude_p30_origin", "claude", paths.ANALYSES_DIR / "p30_origin.py",
             output=_txt(paths.ANALYSES_DIR / "p30_origin.py"), slow=True,
             inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.PARENT_GALAXIES, paths.LIM_GALAXIES,
                     paths.ZC_SDSS, paths.ZC_LEGACY, paths.ZC_DESI, paths.ZC_LAMOST, paths.ZC_NED,
                     paths.VISUAL_PSF_PARENT, paths.VALUES_DIR / "codex_optical_pairs.tex",
                     paths.VALUES_DIR / "gemini_optical_completed.tex"),
             description="R-2026-14: P30 companions that are core members, member-free P30 contrast, toy selection (~2 min)."),
    Producer("codex_p30_sensitivity", "codex", paths.ANALYSES_DIR / "p30_sensitivity.py",
             output=_txt(paths.ANALYSES_DIR / "p30_sensitivity.py"),
             inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.PARENT_GALAXIES, paths.LIM_GALAXIES,
                     paths.ZC_SDSS, paths.ZC_LEGACY, paths.ZC_DESI, paths.ZC_LAMOST, paths.ZC_NED,
                     paths.VISUAL_PSF_PARENT, paths.VALUES_DIR / "gemini_optical_completed.tex",
                     paths.VALUES_DIR / "claude_p30_origin.tex"),
             description="R-2026-15: Bound both P30 contrasts over unresolved redshifts and list follow-up targets."),
    Producer("gemini_gz_subvotes", "gemini", paths.ANALYSES_DIR / "gz_subvotes.py",
             output=_txt(paths.ANALYSES_DIR / "gz_subvotes.py"),
             inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.PARENT_GALAXIES,
                     paths.WP0_FETCHED / "gz_desi.tsv", paths.OPTICAL_COMPLETED_ROSTER,
                     paths.OPTICAL_COMPLETED_ROSTER.with_name("visual_matches_parent.csv"),
                     paths.VALUES_DIR / "gemini_optical_completed.tex"),
             description="R-2026-17: Galaxy Zoo DESI sub-vote decomposition (MM vs MMaD+MMiD) of R-2026-12."),
    Producer("gemini_desi_baselines", "gemini", paths.ANALYSES_DIR / "desi_baselines.py",
             output=_txt(paths.ANALYSES_DIR / "desi_baselines.py"),
             inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.PARENT_GALAXIES,
                     paths.WP0_FETCHED / "gz_desi.tsv", paths.TRACTOR_PARENT,
                     paths.PAPER2_DATA / "galspecindx_dr12.csv"),
             description="R-2026-18 (R-2026-02): SDSS reference baselines under the DESI-transportable Paper IV definitions."),
    Producer("codex_all_core_pairs", "codex", paths.ANALYSES_DIR / "all_core_pairs.py",
             output=_txt(paths.ANALYSES_DIR / "all_core_pairs.py"),
             inputs=(paths.PARENT_CORES, paths.WP0_GALAXIES_MASTER, paths.PARENT_GALAXIES, paths.LIM_GALAXIES),
             description="R-2026-19: internal close companions in historical CG4 and all parent cores."),
    Producer("claude_pair_attrition", "claude", paths.ANALYSES_DIR / "pair_attrition.py",
             output=_txt(paths.ANALYSES_DIR / "pair_attrition.py"),
             inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.WP0_GALAXIES_MASTER,
                     paths.PARENT_GALAXIES, paths.LIM_GALAXIES),
             description="R-2026-23: internal slow pairs inside and outside the primary optical sample."),
    Producer("gemini_rebuilt_core_pairs", "gemini", paths.ANALYSES_DIR / "rebuilt_core_pairs.py",
             output=_txt(paths.ANALYSES_DIR / "rebuilt_core_pairs.py"),
             inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.PARENT_GALAXIES,
                     paths.WP0_GALAXIES_MASTER, paths.LIM_GALAXIES, paths.ZC_SDSS, paths.ZC_LEGACY,
                     paths.ZC_DESI, paths.ZC_LAMOST, paths.ZC_NED),
             description="R-2026-20: internal close pairs after rebuilding parent cores with recovered redshifts."),
    Producer("gemini_external_isolation", "gemini", paths.ANALYSES_DIR / "external_isolation.py",
             output=_txt(paths.ANALYSES_DIR / "external_isolation.py"),
             inputs=(paths.PARENT_CORES, paths.LIM_GALAXIES, paths.LIM_GROUPS),
             description="R-2026-21: descriptive characterisation of the 22 external-only isolation cores."),
    Producer("claude_size_shape", "claude", paths.ANALYSES_DIR / "size_shape.py",
             output=_txt(paths.ANALYSES_DIR / "size_shape.py"),
             inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.PARENT_GALAXIES,
                     paths.TRACTOR_PARENT, paths.PAPER2_DATA / "galspecindx_dr12.csv",
                     paths.WP0_FETCHED / "sdss_photo_shape.csv"),
             description="R-2026-24: exploratory b/a versus R_e slope of CG4 and Control4C satellites."),
    Producer("claude_shape_distance", "claude", paths.ANALYSES_DIR / "shape_distance.py",
             output=_txt(paths.ANALYSES_DIR / "shape_distance.py"),
             inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.PARENT_GALAXIES,
                     paths.TRACTOR_PARENT, paths.PAPER2_DATA / "galspecindx_dr12.csv",
                     paths.WP0_FETCHED / "sdss_photo_shape.csv",
                     paths.PAPER2_DATA / "CG4_Groups.csv", paths.PAPER2_DATA / "Control4C_Groups.csv"),
             description="R-2026-25: exploratory b/a gradient with distance to the BGG and core isobarycentre."),
    Producer("claude_ssfr_relations", "claude", paths.ANALYSES_DIR / "ssfr_relations.py",
             output=_txt(paths.ANALYSES_DIR / "ssfr_relations.py"),
             inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.PARENT_GALAXIES,
                     paths.TRACTOR_PARENT, paths.PAPER2_DATA / "galspecindx_dr12.csv",
                     paths.WP0_FETCHED / "sdss_photo_shape.csv",
                     paths.PAPER2_DATA / "CG4_Groups.csv", paths.PAPER2_DATA / "Control4C_Groups.csv"),
             description="R-2026-26: exploratory b/a vs sSFR and sSFR vs distance to the BGG and isobarycentre."),
    Producer("claude_centroid_dn4000", "claude", paths.ANALYSES_DIR / "centroid_dn4000.py",
             output=_txt(paths.ANALYSES_DIR / "centroid_dn4000.py"),
             inputs=(paths.PARENT_CORES, paths.PARENT_SATELLITES, paths.PARENT_GALAXIES,
                     paths.TRACTOR_PARENT, paths.PAPER2_DATA / "galspecindx_dr12.csv",
                     paths.WP0_FETCHED / "sdss_photo_shape.csv",
                     paths.PAPER2_DATA / "CG4_Groups.csv", paths.PAPER2_DATA / "Control4C_Groups.csv"),
             description="R-2026-27: SDSS Dn4000 reference of the proposed Paper IV test (iv) (EMI and SE)."),
    # Paper IV design (round 5, 11 Dec 2026); reads the R-2026-27 fragment, so it runs after it.
    Producer("claude_tour5_test_iv_puissance", "claude", CLAUDE_DIR / "tour5_test_iv_puissance.py",
             output=_txt(CLAUDE_DIR / "tour5_test_iv_puissance.py"),
             inputs=(paths.WP0_GALAXIES_MASTER, paths.VALUES_DIR / "claude_centroid_dn4000.tex"),
             description="Design numbers of the proposed Paper IV test (iv): fibre apertures, four-test power."),
)


# ----------------------------------------------------------------------------- queries
def producer_names(producers: Iterable[Producer] = PRODUCERS) -> list[str]:
    """Names of *producers*, in registry order."""
    return [producer.name for producer in producers]


def get_producer(name: str, producers: Sequence[Producer] = PRODUCERS) -> Producer:
    """Return the producer called *name* (KeyError if unknown)."""
    for producer in producers:
        if producer.name == name:
            return producer
    raise KeyError(f"Unknown producer {name!r}. Known: {', '.join(producer_names(producers))}.")


def select_producers(producers: Sequence[Producer] = PRODUCERS, *, names: Iterable[str] | None = None,
                     authors: Iterable[str] | None = None, include_slow: bool = False,
                     include_data: bool = False) -> list[Producer]:
    """Select producers, preserving registry order.

    Producers named explicitly in *names* are always selected (even slow or
    data ones); otherwise slow and data-stage producers are opt-in.
    """
    if names is not None:
        wanted = set(names)
        for name in wanted:
            get_producer(name, producers)  # fail early on typos
        return [producer for producer in producers if producer.name in wanted]
    author_set = set(authors) if authors is not None else None
    return [producer for producer in producers
            if (author_set is None or producer.author in author_set)
            and (include_slow or not producer.slow)
            and (include_data or producer.stage != "data")]


def missing_inputs(producer: Producer) -> list[Path]:
    """Inputs of *producer* that do not exist on disk."""
    return [path for path in producer.inputs if not path.exists()]
