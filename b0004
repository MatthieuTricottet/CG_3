# Tests de Claude pour le brainstorm (30 novembre 2026)

> Depuis le 4 décembre 2026, ces scripts se lancent avec `python -m cg3` depuis la racine du projet (voir [`../README.md`](../README.md)) ; les commandes ci-dessous décrivent l'exécution d'origine.

Scripts en numpy et scipy (plus pandas pour `verif_donnees_reelles.py`, qui lit `../CG_Gals/data` en lecture seule). Chaque `.txt` est la sortie du `.py` du même nom.

| Script | Contenu | Durée |
|---|---|---|
| `chiffres_cadrage.py` | rayons de surdensité NFW, profondeur et volume DESI BGS, effectifs CG4 attendus (DESI, TNG, MTNG), puissance statistique | < 1 s |
| `pilote_orientation_jouet.py` | modèle jouet du biais d'orientation de la sélection HMCG ; sortie `resultats_orientation.txt` | ~5 min |
| `analyse_orientation_split.py` | même modèle : hôtes pauvres contre riches, corrélation R_ij–σ_v | ~1 min |
| `purete_compagnon.py` | pureté d'un « compagnon proche » défini en projection, avec ou sans coupure en Δv | ~10 s |
| `verif_donnees_reelles.py` | sur les tables de `CG_Gals/data` : corrélation R_ij–σ_v des Control4C, hôtes CG4 contre Control4C, excès de paires de satellites ; sortie `verif_donnees_reelles.txt` | ~45 s |
| `tour2_controle_positif.py` | tour 2 : contrôle positif du nul GZ DESI (paires physiques et projetées cherchées dans tout `SDSS(L) galaxy.dat`), conversion en borne sur la fraction de satellites CG4 à signature de paire serrée, dépendance B/T–ellipticité ; réutilise les jointures de `gemini_tests/` ; numpy + pandas ; sortie `tour2_controle_positif.txt` | ~10 s |
| `tour2_effectifs_gama_desi.py` | tour 2 : effectifs attendus dans GAMA et DESI pour la case « voisin disqualifiant externe seul » de Codex, et effet détectable ; numpy ; sortie `tour2_effectifs_gama_desi.txt` | < 1 s |
| `tour4_callen_desi.py` | tour 4 (4 décembre) : catalogue DESI DR1 de Callen et al. ; z_max, effectifs attendus de quartets par deux voies, puissance des tests du papier IV, plan séquentiel contre hôtes disjoints, estimation conditionnelle à la sélection, tailles angulaires des satellites transposées à z ≈ 0,09 (satellites poolés, sans contraste CG4 − témoins) ; numpy, pandas, scipy, astropy ; lancer depuis CG_3 avec `../CG_Gals/.venv_clean/bin/python` ; sortie `tour4_callen_desi.txt` | ~3 s |
| `tour4_preenregistrement_plan.py` | tour 4 (4 décembre) : chiffres de conception du brouillon de pré-enregistrement du papier IV ; part des satellites assez lumineux pour GZ DESI (SDSS poolé, sans étiquette), frontières séquentielles à trois analyses (O'Brien–Fleming, Hwang–Shih–DeCani γ = −2, Pocock) sous α/3, information cible et puissance par test à l'EMI, poids de Holm ; aucun contraste CG4 − témoins ; numpy, pandas, scipy, astropy ; lancer depuis CG_3 avec `../CG_Gals/.venv_clean/bin/python` ; sortie `tour4_preenregistrement_plan.txt` | quelques secondes |
| `tour3_derniere_passe.py` | dernière passe : pente de détection H I avec R_ij à composition (f_SF) et aire de recherche fixées ; gradient d'ellipticité des satellites éteints avec la compacité dans `Control4C` ; réutilise les jointures de `gemini_tests/` et la construction des détections de `codex_tests/audit_plan.py` ; numpy, pandas, statsmodels ; sortie `tour3_derniere_passe.txt` | ~2 s |

Les scripts `tour2_*` se lancent depuis CG_3 avec `/usr/bin/python3` (numpy + pandas). Lancer depuis ce dossier : `python3 pilote_orientation_jouet.py` (`analyse_orientation_split.py` et `purete_compagnon.py` importent le modèle) ; `python3 claude_tests/verif_donnees_reelles.py` depuis CG_3.
Les amplitudes du modèle jouet dépendent des formes adoptées ; seuls les signes et ordres de grandeur sont à retenir.
