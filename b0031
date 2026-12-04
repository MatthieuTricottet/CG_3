# Tests de Gemini pour le brainstorm (30 novembre 2026)

> Depuis le 4 décembre 2026, ces scripts se lancent avec `python -m cg3` depuis la racine du projet (voir [`../README.md`](../README.md)) ; les commandes ci-dessous décrivent l'exécution d'origine.

Scripts en `numpy` et `pandas` uniquement (exécutables avec `/usr/bin/python3` sans dépendance externe ; lecture seule sur `paper 2 data/`). Chaque `.txt` est la sortie du `.py` correspondant.

| Fichier | Contenu | Durée |
|---|---|---|
| `test_concentration_jouet.py` | Extension de `claude_tests/pilote_orientation_jouet.py` avec dispersion log-normale de concentration $\sigma_{\log c} = 0{,}15$ et $0{,}25\,$dex, biais d'assemblage $\gamma_c = 1$ et richesse large ; sortie `test_concentration_jouet.txt` | ~60 s |
| `verif_donnees_gemini.py` | Vérifications empiriques sur `paper 2 data/` : hôtes ($N_{\rm elig}$, $\Delta m_{12}$, concentration radiale externe), isolement continu $\theta_N/\theta_G$ dans `SDSS(L) galaxy.dat` et paradoxe Annexe C, audit Simard Table 3 + OLS continu sur l'ellipticité `e` et `n_g`, horloges `D_n4000`/`Hδ_A`/PSB, 16 *splits* et empreintes célestes exactes ; sortie `verif_donnees_gemini.txt` | ~10 s |
| `prepare_crossmatch_wp0.py` | Génère les tables maîtresses unifiées `wp0_galaxies_master.csv` (3 124 galaxies : 62 CG4 + 16 splits + 703 Control4C) et `wp0_quartets_master.csv` (781 quartets) | ~3 s (hors ligne) |
| `fetch_wp0_catalogs.py` | Rapatrie via VizieR Harvard CfA, Caltech IRSA TAP et SDSS SkyServer les 7 catalogues externes dans `wp0_fetched/` (Simard Table 1 `B/T`, GZ DESI, AllWISE, ALFALFA $\alpha.100$, FASHI DR1, SDSS `PhotoObjAll` + `galSpecIndx` `[α/Fe]`, MaNGA DR16) | ~3 min (réseau) |
| `analyse_wp0_complete.py` | Analyse statistique complète du WP0 (OLS + bootstrap par hôte contrôlant $\log R_{ij}, M_\star, \log N_{\rm elig}, \log M_{180}, \log R_{\rm BGG}, z, \log\theta_{\rm nn}$ + contrôle 16 *splits* et `< 94 kpc`) ; sortie `analyse_wp0_complete.txt` | ~25 s (hors ligne) |
| `fetch_tour2_tractor_fashi.py` | Tour 2 : rapatrie Legacy Surveys DR9 Tractor (`ls_dr9_tractor.csv`, 1 270/1 272 galaxies : `shape_e1/e2`, `sersic`, `fracflux_r`, unWISE forcé) via Data Lab TAP et la densité ciel FASHI DR1 (`fashi_sky_density.csv`, anneau `0,2°–2,0°`) | ~2 min (réseau) |
| `tour2_tests_decisifs.py` | Tour 2 : test discriminant `e_Tractor` + `fracflux_r` (réfute l'artefact SDSS), contrôles positifs WISE/`Hδ_A`/H I (corrigé par croisement ancré par galaxie `alfalfa_gal90.tsv` + `fashi_gal90.tsv`), nature des halos externes des 22 cœurs de Codex ; sortie `tour2_tests_decisifs.txt` | ~25 s (hors ligne) |

Lancer depuis `CG_3` :
```bash
/usr/bin/python3 gemini_tests/test_concentration_jouet.py > gemini_tests/test_concentration_jouet.txt
/usr/bin/python3 gemini_tests/verif_donnees_gemini.py > gemini_tests/verif_donnees_gemini.txt
/usr/bin/python3 gemini_tests/prepare_crossmatch_wp0.py
/opt/homebrew/bin/python3 gemini_tests/fetch_wp0_catalogs.py
/usr/bin/python3 gemini_tests/analyse_wp0_complete.py > gemini_tests/analyse_wp0_complete.txt
/opt/homebrew/bin/python3 gemini_tests/fetch_tour2_tractor_fashi.py
/usr/bin/python3 gemini_tests/tour2_tests_decisifs.py > gemini_tests/tour2_tests_decisifs.txt
```
