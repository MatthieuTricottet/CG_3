# Registre des analyses

Règle 4 du plan d'action ([`../brainstorm/plan_action.md`](../brainstorm/plan_action.md)) :
toute nouvelle analyse est inscrite ici (question, spécification, auteur, date)
**avant** d'être lancée. Hors des tâches inscrites dans le plan, plus aucune
piste exploratoire sur le SDSS. Le registre est versionné : la date d'une
inscription est celle du commit qui l'ajoute.

Une entrée inscrite ne se modifie plus. Un changement de spécification fait
l'objet d'une nouvelle entrée qui renvoie à l'ancienne et en donne la raison.

## Modèle d'entrée

```markdown
### R-AAAA-NN : titre court

- **Inscrite le :** AAAA-MM-JJ, par <auteur> (commit <hash>)
- **Statut :** confirmatoire | exploratoire ; nombre de variantes prévues : <n>
- **Question :** <une phrase>
- **Échantillon :** <parent, coupes, fenêtre, nombre attendu>
- **Mesure :** <variable de sortie, définition exacte, source>
- **Contraste et covariables :** <estimateur, ajustements, appariement>
- **Inférence :** <bootstrap par hôte, test, niveau, unilatéral ou non>
- **Contrôle positif :** <comment la sensibilité de la mesure est démontrée>
- **Règle de décision :** <ce que l'on conclut selon le résultat>
- **Producteur :** <nom dans cg3.producers> ; clés : <préfixe des \val>
- **Exécutée le :** AAAA-MM-JJ (commit <hash>) ; résultat : <clés ou résumé>
```

## Entrées

### R-2026-04 — Gel descriptif du parent SDSS (papier III, semaine 1)

- **Inscrite le 4 décembre 2026 par Codex.** Le commit d'inscription précède la construction des tables. Un seul recensement descriptif, sans test de contraste.
- **Question.** Quels cœurs du parent et quels satellites alimentent chaque mesure du papier III ?
- **Construction.** Dans PC, exclure Lim 3688. Par hôte, retenir la BGG et les trois premiers satellites par distance projetée parmi les membres à trois magnitudes au plus de la BGG. Conserver les quatre identifiants sous forme de chaînes. Seulement ensuite, comparer leur ensemble aux quartets historiques CG4, split et Control4C. Conserver explicitement les cœurs sans identité exacte. Documenter Lim 2050 et 3073 par leurs membres, leur taille et leur recouvrement historique.
- **Domaines.** Tous les hôtes et fenêtre inclusive 94–219 kpc sur la médiane des six séparations projetées à la distance angulaire du redshift moyen (convention WP0). Pour l'isolement seulement, médiane ≤ 450 kpc et au moins cinq membres éligibles. Compter dans les quatre cases tous les cœurs puis ceux avec au moins une étiquette E/S selon le pilote d'isolement. Utiliser les voisins Lim dans trois rayons du cercle englobant, à trois magnitudes au plus et à 1 000 km/s au plus.
- **Disponibilité.** Décompter par statut exact les satellites, les redshifts spectroscopiques (provenance Lim), les masses stellaires exploitables, le score GZ DESI et la forme Tractor libre (SER/DEV/EXP). Donner les intersections pour le score primaire. Pour H I, séparer ALFALFA α.100 et FASHI DR1 et distinguer membres ciblés, cœurs ciblés en entier et sources candidates (90″, 300 km/s par rapport à cz_obs, identifiant radio distinct par cœur). Une cible absente de l'extrait et une contrepartie absente ont des statuts distincts. Aucune inférence sur les masses H I.
- **Vérifications et décision.** Une seule BGG et trois satellites par cœur, identité unique des objets, comparaison à la géométrie des quartets connus. Les hôtes de CG4 dont les quatre membres diffèrent du quartet historique restent identifiés séparément. Pas de bootstrap ni de contrôle positif pour ces dénombrements.
- **Producteurs.** `codex_freeze_parent` (tables) et `codex_parent_census` (clés `census_`). Les entrées R-2026-01 à 03 ci-dessous restent des brouillons.

### Brouillons à valider et dater (Matthieu)

Ces trois entrées reprennent les tâches 0.2 et « semaine 3 » du plan d'action.
Elles ne comptent comme inscrites qu'une fois complétées, datées et commitées.

#### R-2026-01 : décompte aveugle des quartets DESI DR1

- **Statut :** préparatoire, autorisé avant le dépôt du pré-enregistrement du papier IV.
- **Question :** combien de CG4 utilisables DESI DR1 apporte-t-il dans la fenêtre commune ?
- **Échantillon :** tables de groupes seules de Callen et al. (2026, `Δm3` et `Δm3-o`)
  et catalogue d'hôtes BGS DR1 ; aucune propriété de galaxie (règle 5).
- **Mesure :** décomptes successifs : N = 4 ; quatre spectres ; coupe BGG harmonisée
  ($M_r - 5\log h \le -20{,}97$) ; $0{,}0452 < z_{\rm BGG} \le 0{,}0969$ ;
  fenêtre 94–219 kpc ; `COV_FLAG = H` ; recouvrement des masques et disque
  d'isolement $3\theta_G$.
- **À compléter :** inférence, producteur, règle de décision.

#### R-2026-02 : amplitude SDSS de référence sous les définitions transportables

- **Statut :** recalcul unique (aucune variante).
- **Question :** que devient l'amplitude de référence du contrôle positif SDSS
  avec les définitions transportables à DESI ?
- **Mesure :** $D_n4000 \ge 1{,}6$, $R_e \ge 1{,}85$ kpc, $M_r \le -19{,}31$.
- **À compléter :** échantillon, contraste, inférence, producteur.

#### R-2026-03 : ellipticité des satellites éteints et isolement (diagnostic unique de la semaine 3)

- **Statut :** exploratoire, un seul diagnostic, puis clôture du SDSS.
- **Question :** l'ellipticité `e_Tractor` (et `sersic`) des satellites éteints
  dépend-elle de l'isolement dans les 764 cœurs parents ?
- **Contraste et covariables :** à $R_{\rm BGG}$ et $R_{ij}$ fixés.
- **À compléter :** définition de l'isolement, inférence, producteur.

## Analyses antérieures au registre

Les scripts du brainstorm (30 novembre – 4 décembre 2026) ont été lancés avant
l'ouverture du registre. Tous leurs résultats sont **exploratoires**, quel que
soit leur usage dans le manuscrit. Leurs chiffres sont dans `paper/values/`.

| Producteur | Auteur | Contenu |
|---|---|---|
| `claude_chiffres_cadrage` | Claude | rayons de surdensité NFW, profondeur DESI BGS, puissance |
| `claude_pilote_orientation_jouet` | Claude | modèle jouet du biais d'orientation de la sélection |
| `claude_analyse_orientation_split` | Claude | modèle jouet : hôtes pauvres et riches, $R_{ij}$–$\sigma_v$ |
| `claude_purete_compagnon` | Claude | pureté d'un compagnon proche défini en projection |
| `claude_verif_donnees_reelles` | Claude | $R_{ij}$–$\sigma_v$ dans `Control4C`, hôtes, paires de satellites |
| `claude_tour2_controle_positif` | Claude | contrôle positif du nul GZ DESI par les paires physiques |
| `claude_tour2_effectifs_gama_desi` | Claude | effectifs de la case « voisin externe seul » dans GAMA et DESI |
| `claude_tour3_derniere_passe` | Claude | pente de détection H I à composition fixée ; gradient d'ellipticité |
| `claude_tour4_callen_desi` | Claude | DESI DR1 : effectifs attendus, puissance, plan séquentiel |
| `claude_tour4_preenregistrement_plan` | Claude | chiffres de conception du pré-enregistrement du papier IV |
| `codex_pilote_morphologie` | Codex | contrastes E/S0/tardif appariés ; gradient E/S0 dans `Control4C` |
| `codex_tour2` | Codex | interaction ellipticité × activité ; isolement parent-first, quatre cases |
| `codex_audit_plan` | Codex | borne optique calibrée $\Delta_Y/A$ ; H I en vitesse héliocentrique |
| `gemini_test_concentration_jouet` | Gemini | modèle jouet avec dispersion de concentration |
| `gemini_verif_donnees_gemini` | Gemini | hôtes, isolement continu, structure Simard, horloges stellaires |
| `gemini_analyse_wp0_complete` | Gemini | contrastes multi-longueurs d'onde du WP0 |
| `gemini_tour2_tests_decisifs` | Gemini | formes Tractor, contrôles positifs, H I ancré par galaxie |

Scripts de données (aucun résultat) : `gemini_prepare_crossmatch_wp0`,
`gemini_fetch_wp0_catalogs`, `gemini_fetch_tour2_tractor_fashi`.

## Journal d'exécution

**R-2026-04, 4 décembre 2026.** Protocole inscrit au commit `d1a3bbb`.
La fenêtre contient 38 identités CG4 exactes, 205 Control4C et deux recouvrements
partiels (Lim 2050 et 3073). Le domaine d'isolement contient 489 cœurs,
dont 485 avec au moins une étiquette E/S. Les tables, les empreintes des
entrées et des sorties et la commande de reproduction sont décrites dans
[`data/README.md`](../data/README.md#registered-paper-iii-parent-census).

### R-2026-05 — Paires spectroscopiques distinctes et calibration en vitesse

- **Inscrite le 4 décembre 2026 par Codex, après le gel R-2026-04.** Le contrôle d'identité du gel a révélé deux lignes Lim au même `objid` pour un satellite de Lim 3103. La recherche angulaire du pilote retirait une seule ligne centrale. Cette inscription documente le défaut connu avant de recalculer les effets.
- **Échantillon et question.** Satellites de la fenêtre 94–219 kpc avec quatre identifiants exactement CG4 ou Control4C, spectre, masse et score GZ DESI. Quels sont l'excès de compagnons P30, le contraste de score et sa réponse dans les deux tranches de vitesse prévues en semaine 2 ?
- **Définition unique.** Identifier la cible par la ligne Lim conservée dans PC. Chercher dans tout SDSS(L) les voisins à moins de 100 kpc à la distance de la cible, à un dex de masse Lim au plus. Écarter toutes les lignes du même objet SDSS. Pour un identifiant répété du catalogue de voisins, prendre la ligne PC lorsqu'elle est identifiée, sinon la première ligne par identifiant de ligne Lim. Conserver les lignes sans véritable identifiant SDSS comme objets individuels. P30 exige deux spectres et un voisin sous 30 kpc à vitesse relative ≤ 300 km/s ; la classe rapide demande un voisin sous 30 kpc dans ]300, 1 000] km/s et aucun P30. Référence commune sans voisin admissible en projection sous 100 kpc, quelle que soit sa vitesse.
- **Modèles.** Reprendre les covariables du pilote (log taille, masse stellaire, log richesse éligible, log masse d'hôte, log distance à la BGG avec plancher 1 kpc, redshift). OLS pour CG4 moins Control4C sur la fréquence P30 et le score. Deux ajustements de calibration distincts, l'un par tranche contre la même référence, avec étiquette CG4 et mêmes covariables. Un tirage commun des hôtes pour tous les ajustements, 3 999 réplications, graine 20261130. Vérifier le rang des modèles et déclarer les tirages non identifiables. Rapporter les IC percentiles bilatéraux à 95 % et les effectifs par bras et par tranche.
- **Interprétation.** Contrastes prévus au plan et informés par les pilotes, sans revendication confirmatoire indépendante. Rapporter la fréquence et le score ; une borne physique sur une fraction exige aussi un contrôle de projection apparié en séparation angulaire, rapport de flux apparent et résolution. Aucune variante supplémentaire.
- **Producteur.** `codex_optical_pairs`, clés `opt_`. L'archive des pilotes conserve les calculs historiques.

### R-2026-06 — Contrôle optique des superpositions (semaine 2)

- **Inscrite le 4 décembre 2026 par Codex, après R-2026-05.** Le contrôle visuel du plan reste à mesurer après le découpage en vitesse. Une spécification d'appariement, fixée avant de construire les témoins ou de calculer leurs contrastes.
- **Population.** Mêmes satellites et voisins majeurs que R-2026-05. Pour chaque classe lente ou rapide, prendre son compagnon le plus proche. Un témoin de superposition exige un voisin spectroscopique sous 30 kpc à |Δv| > 1 000 km/s, sans voisin P30 ni rapide. Prendre le plus proche de ces voisins discordants.
- **Variables d'appariement.** Séparation angulaire ; différence signée des magnitudes r apparentes Petrosian SDSS du compagnon et de la cible (même photométrie pour tous) ; rayon r50 apparent SDSS de la cible divisé par la FWHM médiane de la PSF r de sa brique Legacy DR8 ; même région d'imagerie nord/sud. Utiliser uniquement des valeurs valides. Lire pour la PSF les tables agrégées de briques ; aucune photométrie de galaxies de la coquille spectroscopique DESI indépendante.
- **Appariement et inférence.** Pour chacune des deux classes contre les superpositions, maximiser le nombre de paires sans remise, puis minimiser la somme des distances quadratiques normalisées par les calipers : 0,15 dex en séparation, 0,5 mag en différence de magnitude, 0,20 dex en résolution de la cible et 0,20 arcsec en FWHM. Aucun relâchement des calipers. Moyenne des différences de score par paire. Relier les paires par hôtes Lim partagés et rééchantillonner les composantes 3 999 fois (graine 20261204, IC percentiles à 95 %, pas d'intervalle avec moins de deux composantes). Publier effectifs candidats, complets et appariés ainsi que le support indépendant.
- **Décision.** Interprétation limitée au support apparié. Une calibration physique demande une réponse positive au-delà des superpositions et dans le régime rapide. Si les mesures ou le support sont insuffisants, présenter les observables séparément. Les données manquantes ne constituent pas une différence nulle. Aucune variante.
- **Producteur.** `codex_visual_control`, clés `visual_`.

**Exécution R-2026-05 et R-2026-06, 4 décembre 2026.** Commits de spécification
\`dc34ce2\` et \`3475931\`. Le calcul sur objets distincts retrouve 8/103 et
20/550 satellites P30. Les quatre modèles ont 3 999 tirages identifiables.
Le contrôle visuel donne deux appariements lents et un rapide pour neuf
témoins discordants. Le manuscrit rapporte les observables séparément.
