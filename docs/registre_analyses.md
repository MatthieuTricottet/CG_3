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

### R-2026-15 — Sensibilité des fréquences P30 aux redshifts encore manquants

- **Inscription.** 5 décembre 2026, Codex. Audit de sensibilité de la branche optique (R-2026-12 et R-2026-14). Deux contrastes déjà définis, une seule analyse de sensibilité par contraste.
- **Question.** Quelle plage de différences ajustées CG4 moins Control4C les redshifts encore inconnus autorisent-ils dans le catalogue photométrique gelé ? Quel spectre aurait le plus de poids dans chaque contraste ?
- **Échantillon.** Les 653 satellites des deux bras exacts dans la fenêtre 94–219 kpc. Reprendre les coupes, les six covariables et les deux recherches complétées, avec puis sans les trois autres membres du quartet. Dans chaque recherche, seul un satellite sans compagnon lent confirmé et avec au moins un candidat photométrique éligible sans redshift peut changer de classe. Un candidat est une galaxie distincte absente de Lim, à moins de 30 kpc, sélectionnée en magnitude selon R-2026-12.
- **Calcul.** Le coefficient OLS de l'étiquette est une somme pondérée des indicatrices P30. En laissant chaque indicatrice inconnue prendre 0 ou 1, sommer les contributions négatives pour la borne basse et les positives pour la borne haute. Ce sont des bornes au niveau satellite, éventuellement conservatrices si un même voisin intervient plusieurs fois. Recalculer les poids et les deux extrêmes à chacun des 3 999 tirages par hôte de R-2026-12 (graine 20261205). Rapporter séparément les extrêmes dans l'échantillon et l'enveloppe des percentiles 2,5 % de la borne basse et 97,5 % de la borne haute. Cette enveloppe décrit la sensibilité à l'échantillonnage et aux classifications permises.
- **Vérifications.** Retrouver les contrastes spectroscopiques des deux analyses, ainsi que le scénario « tous les candidats » de R-2026-12. Contrôler les bornes par énumération sur données synthétiques. Le contrôle positif de la détection des configurations lentes est celui de R-2026-12.
- **Décision et suivi.** Distinguer un signe conservé pour toutes les classifications sur l'échantillon d'un signe conservé dans l'enveloppe bootstrap. La portée est limitée aux candidats recensés. Fournir identifiants, coordonnées et influence par satellite et par candidat pour préparer un suivi spectroscopique. L'influence est la variation du coefficient si le satellite bascule vers P30, sans probabilité imputée.
- **Producteur.** `codex_p30_sensitivity` (clés `p30s_`).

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

### R-2026-16 — Recherche de spectres publics pour les trois voisins prioritaires

- **Inscription.** 6 décembre 2026, Codex. Suivi descriptif de R-2026-15. Les trois cibles sont fixées avant consultation par leur influence absolue dans le catalogue gelé (voisins de Lim 1248, 1685 et 3859).
- **Archives.** Chercher par position dans les spectres SDSS (DR19 et archive DR17) et DESI DR1, à moins de 3 secondes d'arc de chaque candidat. Interroger également le satellite de référence comme contrôle de position et de vitesse. Côté DESI le serveur exclut toute la coquille du papier IV, en ne retournant que les galaxies à redshift positif inférieur ou égal à 0,0452 ou supérieur à 0,0969. Collecter seulement position, identifiant, redshift et indicateurs de fiabilité. Une absence dans ce domaine est un résultat de recherche limité à l'archive et aux coupes.
- **Attribution.** Exiger un spectre de galaxie de bonne qualité (SDSS zWarning nul ; DESI primaire, ZWARN nul, DELTACHI2 > 40 et COADD_FIBERSTATUS nul), centré sur le candidat, hors du rayon de 3 secondes d'arc du satellite. Vérifier les autres sources photométriques proches du centre de la fibre et que les mesures fiables multiples concordent sur la classe P30. Une association ambiguë ou un service indisponible ne classe pas la cible. Reconstituer le contrôle SDSS aux positions des satellites avec un écart inférieur à 300 km/s de leur redshift héliocentrique gelé.
- **Décision.** Un redshift fiable classe le voisin selon le seuil de 300 km/s de R-2026-12. Conditionner alors les deux plages dans l'échantillon de R-2026-15 aux classifications obtenues. Si aucune cible n'est classée, garder les bornes précédentes et fournir les paramètres nécessaires au pointage. Archiver les requêtes, leurs réponses et le statut des trois cibles ; aucun nouveau contraste.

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

### R-2026-07 — Type E/S0/tardif des satellites et distance projetée à la BGG

- **Inscrite le 4 décembre 2026 par Claude, à la demande explicite de Matthieu**, avant tout calcul de morphologie en fonction du rayon dans ces échantillons. Seules les distributions de rayon et de masse (covariables) et la couverture DS18 ont été regardées. **Exploratoire.** Cette analyse rouvre, à la demande de Matthieu, la piste close au § 6 du plan d'action (reclassification E/S0/S des 62 CG4) ; la puissance reste bornée par les 62 CG4 et sera chiffrée. L'apport par rapport au papier II est la séparation des S0 et des E, que la classe E de GZ1 confond.
- **Question.** À masse stellaire fixée, les fractions de satellites E, S0 et tardifs varient-elles avec la distance projetée à la BGG ? Les satellites CG4 diffèrent-ils des témoins à rayon, masse et redshift fixés ?
- **Échantillon.** Satellites (rang > 1) des quartets gelés du papier II (`01_frozen_galaxy_labels.csv`) : CG4 (62 quartets), Control4C (703), Control4B (698), RG4 (56). La BGG est le membre de rang 1 du quartet. Satellites retenus : masse stellaire valide et classe morphologique disponible.
- **Morphologie (DS18).** Identification en deux étapes. (i) Pont DR7 du pilote `codex_pilote_morphologie` : carte `photoobjdr7_map.csv`, puis `dr7objid` gelé à ≤ 1,5″ sans collision. (ii) Pour les galaxies restantes, appariement positionnel au catalogue Meert et al. (2015, VizieR J/MNRAS/446/3943), parent de DS18, dans 3″ autour de la position SDSS : retenir le plus proche à ≤ 1,5″, imposer l'unicité dans les deux sens, relier à DS18 par l'objID DR7. Les rescapés entre 1,5 et 3″ sont décomptés, pas utilisés. Classes : E si `TType` ≤ 0 et `PS0` ≤ 0,5 ; S0 si `TType` ≤ 0 et `PS0` > 0,5 ; tardif si `TType` > 0. Couverture rapportée par échantillon, classe de masse et magnitude (DS18 exclut r < 14).
- **Rayon et masse.** $R_{\rm BGG}$ = séparation angulaire satellite–BGG × $D_A$(`quartet_z`), Planck15, en kpc. Masse : `logMstar` de la table gelée. Trois classes de masse aux tertiles de la distribution poolée des satellites distincts à masse valide des quatre échantillons, fixées sans regarder la morphologie.
- **Mesures.** (a) Ségrégation en masse : ρ de Spearman entre log M* et log $R_{\rm BGG}$ par échantillon. (b) Fractions E/S0/tardif par échantillon, classe de masse et anneau de rayon (0–75, 75–150, 150–300, 300–600, > 600 kpc). (c) Gradient radial par échantillon, logit multinomial de la classe sur log₂($R$/150 kpc) et z (brut), puis avec log M* (ajusté en masse), puis séparément dans chaque classe de masse. Effet rapporté : variation moyenne prédite de chaque fraction, en points, quand $R$ est divisé par deux, moyennée sur les satellites de l'échantillon. (d) Contraste CG4 − témoin pour chacun des trois témoins : logit multinomial sur l'union des deux bras restreinte au support radial commun (entre le plus grand des 5ᵉ percentiles et le plus petit des 95ᵉ percentiles des deux bras), avec log₂($R$/150), log M*, z et l'indicateur CG4. Effet : différence standardisée des fractions prédites sur la distribution des covariables des satellites CG4. Secondaire : interaction indicateur × log₂($R$/150). Témoins complets, comme au papier II.
- **Inférence.** Méthode delta avec covariance groupée par hôte physique Lim (un hôte présent dans les deux bras forme un seul groupe) pour (c) et (d). IC bootstrap par hôte physique pour (a) et (b) : 1 999 tirages, graine 20261204, percentiles à 95 %. Effet minimal détectable à 80 % (bilatéral 5 %) : 2,8 × erreur type. Aucune correction de multiplicité ; le nombre de contrastes est rapporté.
- **Contrôle positif.** Le même plan (c) appliqué à la fraction de satellites éteints (`quenched`, indépendante de DS18) doit retrouver un gradient vers la BGG à masse fixée dans les grands témoins ; et la fraction tardive doit décroître avec M* dans chaque échantillon. Sans ces deux signaux, un nul morphologique n'est pas interprété.
- **Variantes déclarées (sensibilité, 4).** Seuil `PS0` à 0,4 et 0,6 ; ajout, pour les satellites sans DS18, des types visuels de Nair & Abraham (2010, J/ApJS/186/427 ; E si TT ≤ −4, S0 si −3 ≤ TT ≤ 0, tardif si 1 ≤ TT ≤ 10 ; codage validé sur les galaxies communes avec DS18) ; rayon normalisé $R/R_{200}$ à partir de la masse de halo Lim ; pour CG4, rayon à la galaxie la plus brillante de l'hôte Lim au lieu du rang 1 du quartet.
- **Règle de décision.** Gradient S0 établi dans un échantillon si l'IC à 95 % de l'effet ajusté en masse exclut zéro et si le signe tient dans les variantes. CG4 diffère si l'IC du contraste exclut zéro pour au moins un témoin avec le même signe pour les trois. Sinon, rapporter l'IC et l'effet minimal détectable.
- **Producteurs.** `claude_fetch_morphology_matches` (données, réseau ; `data/external/morphology_match/`) et `claude_satellite_morphology_radius` (clés `smr_`).

**Exécution R-2026-07, 4 décembre 2026.** Entrée rédigée avant exécution mais
**pas encore commitée** au moment du calcul : la règle 4 n'est donc pas
satisfaite à la lettre, et l'analyse reste exploratoire. Une seule exécution,
aucune variante hors des quatre déclarées. Rapport complet :
[`analyses/satellite_morphology_radius.txt`](../analyses/satellite_morphology_radius.txt).
L'appariement positionnel à Meert+15 confirme les 2 900 identifications du
pont DR7 et n'en ajoute que 6 (2 906/3 857 galaxies) ; les galaxies restantes
sont hors du domaine de DS18 (r < 14 surtout). Contrôles positifs passés : la
fraction d'éteints croît vers la BGG à masse fixée dans les quatre échantillons
(marginal pour CG4) et la fraction tardive décroît avec M*. Résultats :
gradient S0 vers la BGG à masse fixée dans Control4C et Control4B (+3,6 et
+2,6 points par division du rayon par deux), porté par les satellites de
log M* < 10,56 ; aucun gradient S0 dans CG4, où tout le gradient précoce est en
E. À rayon, masse et redshift fixés, CG4 ne diffère pas de Control4C (S0 +1,4
[−6,8 ; +9,7] points, effet minimal détectable 12 points) ; face à Control4B et
RG4, l'excès de types précoces de CG4 est porté surtout par les S0 (+9,8 et
+11,9 points).

### R-2026-08 — Branche H I secondaire sur les 764 cœurs parents gelés (semaines 2–3)

- **Inscrite le :** 2026-12-04, par Gemini (avant tout téléchargement ou calcul sur les catalogues complets).
- **Statut :** secondaire (non bloquante ; si les limites locales `rms` ou le contrôle de confusion invalident l'interprétation en masse, repli sur les taux de détection ajustés sur `f_SF` avec drapeau d'ambiguïté) ; nombre de variantes prévues : 0 variante hors des deux relevés séparés.
- **Question :** À composition optique fixée ($f_{\rm SF}$, $M_\star$), les cœurs compacts (`CG4`) et les cœurs serrés manquent-ils de gaz H I au-delà de ce que montre déjà l'optique ?
- **Échantillon :** Les 764 cœurs parents gelés de R-2026-04 (`cores.csv`, 4 membres par cœur : BGG + 3 satellites, avec leurs vitesses héliocentriques `zobs` de `PC_Gals.csv`, jamais `z_CMB`). Deux relevés traités **strictement séparément** (aucune union) :
  1. **ALFALFA $\alpha.100$** (catalogue complet, 31 502 sources, Haynes et al. 2018) : empreinte définie par la fenêtre céleste Spring/Fall ($0^\circ \le \delta \le 36^\circ$, $\alpha \in [112{,}5^\circ, 247{,}5^\circ]$ ou $\alpha \le 45^\circ$ ou $\alpha \ge 330^\circ$) **et** au moins 5 sources catalogue dans l'anneau $0{,}2^\circ$–$2{,}0^\circ$ autour du centre du cœur.
  2. **FASHI DR1** (catalogue complet, 41 741 sources, Zhang et al. 2024 ; FASHI DR2 n'étant pas encore accessible par téléchargement direct/VizieR au gel) : empreinte définie par $-14^\circ \le \delta \le 66^\circ$ **et** au moins 5 sources catalogue dans l'anneau $0{,}2^\circ$–$2{,}0^\circ$.
  Contraste `CG4` − `Control4C` restreint à la fenêtre commune $94 \le \langle R_{ij}\rangle \le 219\,$kpc sur les identités exactes (38 `CG4`, 205 `Control4C`) dans chaque empreinte. Pente en $\log_{10}\langle R_{ij}\rangle$ mesurée sur tous les cœurs parents dans chaque empreinte.
- **Mesure :**
  - *Appariement ancré par galaxie :* pour chaque membre, recherche de toute source H I à $\le 90''$ et $|v_{\rm HI} - c z_{\rm obs}| \le 300\,$km/s (`Vhelio` pour ALFALFA, `cz` pour FASHI). Déduplication par identifiant radio unique par cœur. Une détection est marquée **ambiguë** si au moins une source radio correspond à $\ge 2$ membres du même cœur.
  - *Masse H I observée :* somme linéaire des masses des sources distinctes du cœur, recalculées dans la cosmologie Planck 2015 commune à partir du flux intégré $S_{\rm int}$ à la distance de luminosité $D_L(z_q)$ : $M_{\rm HI}/M_\odot = 2{,}356\times 10^5 (D_L/\mathrm{Mpc})^2 (S_{\rm int}/\mathrm{Jy\,km\,s}^{-1})/(1+z_q)$.
  - *Masse H I attendue :* somme linéaire sur les 4 membres d'une relation d'échelle optique xGASS (Catinella et al. 2018) fonction de $\log M_\star$ et du statut `sSFR` ($\ge -11$ vs $< -11$ ; membres sans `sSFR` imputés par leur statut BGG/satellite ou exclus du dénominateur de $f_{\rm SF}$ mais inclus avec la médiane de masse si $M_\star$ est présente). Résidu de contenu H I : $\Delta\log M_{\rm HI} = \log_{10}(M_{\rm HI,obs}/M_{\rm HI,exp})$ (négatif = déficience H I).
  - *Limite locale en flux (non-détections) :* `rms` locale = médiane des `rms` des 10 plus proches sources dans l'anneau $0{,}2^\circ$–$2{,}0^\circ$ ; limite de détection pour $W_{50} = 200\,$km/s : $S_{\rm lim} = 5{,}0 \times 10^{-3}\,\mathrm{rms}\,\sqrt{20\,W_{50}}\,$Jy km/s (ALFALFA, $\Delta v = 10\,$km/s, lissage Haynes et al. 2018) et $S_{\rm lim} = 4{,}5 \times 10^{-3}\,\mathrm{rms}\,\sqrt{6{,}4\,W_{50}}\,$Jy km/s (FASHI, $\Delta v = 6{,}4\,$km/s), fournissant une censure à gauche sur $\Delta\log M_{\rm HI}$.
  - *Modèle de confusion dans le faisceau :* pour chaque cœur dans l'empreinte, 8 positions décalées rigides à $0{,}5^\circ$ (angles de position $0^\circ, 45^\circ, \dots, 315^\circ$) conservant exactement la géométrie relative des 4 membres, croisées au même `cz_obs` ($\pm 300\,$km/s, $\le 90''$) afin de mesurer directement le taux de confusion de fond $p_{\rm conf}$ et son éventuelle dépendance en $\langle R_{ij}\rangle$.
- **Contraste et covariables :** (1) Régression normale censurée à gauche (Tobit par maximum de vraisemblance) de $\Delta\log M_{\rm HI}$ sur `is_cg` (fenêtre 94–219 kpc) et sur $\log_{10}\langle R_{ij}\rangle$ (tous cœurs de l'empreinte), en ajustant pour $f_{\rm SF}$, $\log_{10} M_{\star,\rm tot}$, $\log_{10} N_{\rm elig}$, $z_q$ et $\log_{10} A_{\rm union}$ (aire d'union des 4 disques de $90''$). (2) En parallèle (et en repli), régression linéaire de la probabilité de détection binaire sur les mêmes covariables. (3) Courbes de survie de Kaplan–Meier (reverse-KM pour données censurées à gauche) par terciles de $\langle R_{ij}\rangle$ et pour `CG4` dans la fenêtre.
- **Inférence :** Bootstrap conjoint des hôtes physiques Lim (3 999 tirages, graine `20261204`), IC percentiles bilatéraux à 95 %, décompte des tirages non convergés.
- **Contrôle positif :** Dans les mêmes modèles censurés et binaires, la pente avec la fraction de membres formant des étoiles $f_{\rm SF}$ doit être nettement positive.
- **Règle de décision :** Si le contrôle positif passe, que la confusion de fond reste faible et que les modèles censurés convergent de façon stable, publier les bornes sur $\Delta\log M_{\rm HI}$ (et la Figure 2) séparément pour ALFALFA et FASHI ; sinon, s'en tenir aux taux de détection ajustés sur $f_{\rm SF}$ avec drapeaux d'ambiguïté, sans affirmation de déficience en masse.
- **Producteurs :** `gemini_fetch_hi_catalogs` (données, réseau ; `data/external/hi_catalogs/`) et `gemini_hi_cores` (analyse ; clés `hic_`, données de figure `paper/figures/hi_cores_*.dat`).

### R-2026-09 — Ellipticité Tractor et indice de Sérsic des satellites éteints selon l'isolement (semaine 3, finalisant R-2026-03)

- **Inscrite le :** 2026-12-04, par Gemini (finalise le brouillon R-2026-03 du plan d'action avant toute récupération Tractor sur l'échantillon parent complet et avant tout calcul).
- **Statut :** **exploratoire** (diagnostic unique prévu en semaine 3, clôturant l'exploration SDSS ; zéro variante additionnelle hors des vérifications déclarées ci-dessous).
- **Question :** Dans les 764 cœurs parents gelés (et le domaine d'isolement $\langle R_{ij}\rangle \le 450\,$kpc, $N_{\rm elig} \ge 5$), l'ellipticité déblendée `e_Tractor` et l'indice de Sérsic `sersic` des satellites éteints dépendent-ils de l'isolement du cœur à $R_{\rm BGG}$ et $\langle R_{ij}\rangle$ fixés ?
- **Échantillon :** Les 2 292 satellites des 764 cœurs parents gelés (SDSS $z \le 0{,}0452$ uniquement ; aucune galaxie DESI $z > 0{,}0452$, règle 5 strictement respectée). Photométrie et formes Legacy Surveys DR9 Tractor (`ls_dr9.tractor` via NOIRLab Data Lab TAP) récupérées une fois pour toutes les galaxies du parent et gelées localement (`data/external/structure_control/ls_dr9_tractor_parent.csv`). Critère de forme libre identique à R-2026-04 : `type` $\in \{\mathrm{DEV}, \mathrm{EXP}, \mathrm{SER}\}$, `shape_r > 0`, $e = \sqrt{e_1^2 + e_2^2} < 1$ fini ; `sersic` = `4` (DEV), `1` (EXP), ou `sersic` (SER).
- **Mesure et définitions :**
  - Satellites éteints (définition primaire) : $\log_{10}(\mathrm{sSFR}/\mathrm{yr}^{-1}) < -11$.
  - Contrôle de spécificité : satellites formant des étoiles ($\log_{10}\mathrm{sSFR} \ge -11$).
  - Vérification de transportabilité DESI (définition unique du plan d'action) : $D_n4000 \ge 1{,}6$, $R_e \ge 1{,}85\,$kpc, $M_r \le -19{,}31$ ; vérification anti-blending `fracflux_r < 0,05`.
- **Contraste et covariables :** Régression OLS ajustée pour $\log_{10}\langle R_{ij}\rangle$, $\log_{10}\max(R_{\rm BGG}, 1\,\mathrm{kpc})$, $\log_{10} M_\star$, $\log_{10} N_{\rm elig}$, $\log_{10} M_{180}$ et $z$, pour :
  1. Domaine d'isolement ($\langle R_{ij}\rangle \le 450\,$kpc, $N_{\rm elig} \ge 5$) : isolés (`0/0`) moins non-isolés ; matrice à 4 cases (`0/0`, `0/1` externe seul, `1/0` interne seul, `1/1` les deux), en particulier `externe seul − interne seul` et `isolés − interne seul`.
  2. Isolement continu sur tous les 764 cœurs parents (et dans le domaine d'isolement) : pente avec $\log_{10}\min(\theta_{\rm nn}/\theta_G, 10)$.
  3. Mise à jour parent-first dans la fenêtre commune $94$–$219\,$kpc (38 `CG4` exacts vs 205 `Control4C` exacts) : contrastes `CG4 − Control4C` sur `e_Tractor` et `sersic` chez les éteints, les SF et leur interaction `Q:CG4` (ainsi que la référence transportable $D_n4000 \ge 1{,}6, R_e \ge 1{,}85\,$kpc, $M_r \le -19{,}31$).
- **Inférence :** Bootstrap conjoint par hôte physique Lim (3 999 tirages, graine `20261204`), IC percentiles bilatéraux à 95 %.
- **Contrôle positif :** Le gradient radial de `e_Tractor` avec $\log_{10} R_{\rm BGG}$ chez les satellites éteints et la différence d'ellipticité/Sérsic entre satellites éteints et formant des étoiles doivent être retrouvés avec le signe attendu dans les mêmes données.
- **Règle de décision :** Résultat strictement exploratoire destiné à documenter si l'arrondissement apparent des satellites éteints est lié à l'isolement du cœur ou uniquement au sous-échantillon `CG4`, en appui au pré-enregistrement du Papier IV.
- **Producteurs :** `gemini_fetch_tractor_parent` (données, réseau ; `data/external/structure_control/`) et `gemini_structure_isolation` (analyse ; clés `striso_`, données de figure `paper/figures/structure_*.dat`).

**Exécution R-2026-08, 4 décembre 2026.** Catalogues complets gelés dans `data/external/hi_catalogs/` (ALFALFA α.100 : 31 501 sources utilisables ; FASHI DR1 : 41 741 sources utilisables ; FASHI DR2 non téléchargeable directement au gel). Contrôles positifs passés dans les deux relevés (détection sur $f_{\rm SF}$ : $+64{,}7\,[+49{,}6,\,+80{,}3]$ pts dans ALFALFA et $+67{,}8\,[+48{,}2,\,+88{,}2]$ pts dans FASHI DR1) ; confusion de fond par positions décalées $\le 1{,}1\,\%$ ; 0/3 999 tirages non convergés pour tous les ajustements Tobit. Dans la fenêtre commune 94–219 kpc (`CG4` vs `Control4C`), les deux relevés encadrent zéro de part et d'autre en $\Delta\log M_{\rm HI}$ (ALFALFA $-0{,}18\,[-0{,}51,\,+0{,}08]$ dex sur 17 vs 132 cœurs ; FASHI DR1 $+0{,}31\,[-0{,}09,\,+0{,}70]$ dex sur 21 vs 83 cœurs). Sur tous les cœurs d'empreinte, la pente Tobit en $\log\langle R_{ij}\rangle$ est $+0{,}28\,[+0{,}02,\,+0{,}54]$ dex/dex dans ALFALFA et $+0{,}14\,[-0{,}55,\,+0{,}77]$ dex/dex dans FASHI DR1.

**Exécution R-2026-09, 4 décembre 2026.** Formes Legacy Surveys DR9 Tractor gelées pour 2 290/2 292 satellites du parent SDSS (`data/external/structure_control/ls_dr9_tractor_parent.csv`, 2 198 formes libres). Contrôles positifs passés : satellites éteints moins elliptiques ($-0{,}049\,[-0{,}069,\,-0{,}030]$) et plus concentrés ($n_s = +1{,}33\,[+1{,}20,\,+1{,}46]$) que les SF, et gradient radial positif de `e_Tractor` avec $\log R_{\rm BGG}$ ($+0{,}047\,[+0{,}013,\,+0{,}079]$ par dex). Dans le domaine d'isolement ($\langle R_{ij}\rangle \le 450\,$kpc, $N_{\rm elig} \ge 5$, 773 satellites éteints), l'isolement binaire à $R_{\rm BGG}$ et $\langle R_{ij}\rangle$ fixés est nul (`e_Tractor` $-0{,}013\,[-0{,}049,\,+0{,}022]$, `sersic` $+0{,}03\,[-0{,}19,\,+0{,}26]$), de même que la pente continue sur les 764 cœurs ($+0{,}004\,[-0{,}034,\,+0{,}038]$ par dex). Dans la fenêtre commune exacte (38 `CG4` vs 205 `Control4C`), les éteints `CG4` restent plus ronds ($-0{,}061\,[-0{,}107,\,-0{,}016]$, $-0{,}077\,[-0{,}125,\,-0{,}030]$ à `fracflux_r < 0,05`), mais l'interaction s'atténue sous la définition transportable à DESI ($D_n4000 \ge 1{,}6, R_e \ge 1{,}85\,$kpc, $M_r \le -19{,}31$ : $-0{,}025\,[-0{,}106,\,+0{,}056]$). Clôture des diagnostics exploratoires SDSS.

### R-2026-10 — Amendement de R-2026-08 : intégration de FASHI DR2 (156 411 sources, Zhang et al. 2026)

- **Inscrite le :** 2026-12-05, par Gemini (avant tout croisement de FASHI DR2 avec les 764 cœurs parents).
- **Raison de l'amendement :** La Table 2 complète de **FASHI DR2** (`data/FASHI DR2/Table2_FASHI_DR2_Extragalactic_Hi_Source_Catalog.csv`, 156 411 sources sur $\sim 19\,500\,$deg², Zhang et al. 2026) prévue dans le plan d'action initial a été téléchargée localement. Elle remplace FASHI DR1 (41 741 sources) dans la branche H I secondaire de R-2026-08 ; **ALFALFA $\alpha.100$** et **FASHI DR2** restent traités **strictement séparément** (aucun mélange DR1/DR2 ni ALFALFA+FASHI).
- **Spécification exacte (identique à R-2026-08 sauf catalogue et facteur de lissage vérifié sur DR2) :**
  - Colonnes FASHI DR2 utilisées : `fashi_id`, `ra`, `dec`, `v_opt` (vitesse optique héliocentrique $cz_\odot$ en km/s), `W_50`, `S_bf` (en mJy km/s, convertie en Jy km/s), `rms` ($\sigma_{\rm rms}$ en mJy à $6{,}4\,$km/s), `snr`.
  - Empreinte opérationnelle FASHI DR2 : $-14^\circ \le \delta \le 66^\circ$ et $\ge 5$ sources catalogue dans l'anneau $0{,}2^\circ$–$2{,}0^\circ$ ; `rms` locale = médiane des `rms` des 10 plus proches sources de l'anneau.
  - Limite supérieure en flux intégrée (étalonnée sur la définition exacte du `snr` dans DR2, $S_{\rm bf} / (\mathrm{snr}\cdot\sigma_{\rm rms}\sqrt{12{,}8\,W_{50}}) = 1{,}000$) : $S_{\rm lim} = 4{,}5 \times 10^{-3}\,\sigma_{\rm rms}\,\sqrt{12{,}8\,W_{50}}\,$Jy km/s pour $W_{50} = 200\,$km/s.
  - Protocole inchangé pour l'appariement ancré par galaxie ($\le 90''$, $|v_{\rm opt} - cz_{\rm obs}| \le 300\,$km/s), le contrôle de confusion sur 8 positions décalées à $0{,}5^\circ$, la masse attendue xGASS, les modèles Tobit censurés à gauche et OLS de détection, le bootstrap conjoint sur hôtes physiques (3 999 tirages, graine `20261204`) et la règle de décision.
- **Producteur :** `gemini_hi_cores` (clés `hic_`, figures `paper/figures/hi_cores.dat` et `paper/figures/hi_contrasts.dat`).

**Exécution R-2026-10, 5 décembre 2026.** FASHI DR2 couvre **741/764** cœurs parents (458 détections, 61,8 %, 80 ambiguës = 17,5 %, `rms` locale médiane 0,98 mJy, confusion sur positions décalées 1,7 %, 1,3 % en fenêtre) ; 0/3 999 échecs Tobit. Contrôle positif $f_{\rm SF}$ : $+67{,}2\,[+55{,}2,\,+79{,}5]$ pts en détection. L'excès apparent de FASHI DR1 disparaît entièrement avec la couverture uniforme de DR2 : dans la fenêtre 94–219 kpc (37 `CG4` dont 20 détectés = 54,1 %, 195 `Control4C` dont 101 détectés = 51,8 %), le contraste `CG4 − Control4C` vaut **$-0{,}02\,[-0{,}33,\,+0{,}24]$ dex** en Tobit ($-2{,}5\,[-18{,}8,\,+13{,}0]$ pts en détection), en plein accord avec ALFALFA ($-0{,}18\,[-0{,}51,\,+0{,}08]$ dex). Sur tous les cœurs d'empreinte, les deux relevés convergent sur une pente modérée de $\Delta\log M_{\rm HI}$ en $\log\langle R_{ij}\rangle$ à composition optique fixée : **$+0{,}28\,[+0{,}02,\,+0{,}54]$ dex/dex** dans ALFALFA et **$+0{,}32\,[+0{,}02,\,+0{,}60]$ dex/dex** dans FASHI DR2.

### R-2026-11 — Complétion des redshifts autour des cœurs parents gelés (recensement descriptif)

- **Inscrite le 5 décembre 2026 par Claude, à la demande de Matthieu, après coup.** Le recensement a d'abord été calculé les 4 et 5 décembre hors du dépôt, comme étude de faisabilité d'une proposition du brainstorm : compléter l'échantillon SDSS à z < 0,0452 avec DESI DR1, LAMOST, GAMA et NED. La règle 4 n'est donc pas respectée à la lettre, et l'entrée reste descriptive. Aucune variable de résultat (score GZ, morphologie, forme, H I, couleur, masse) n'a été lue. Le seul champ lu par bras est le statut P30 ou référence de R-2026-05, compté comme attrition.
- **Question.** Combien de galaxies SDSS manquent au catalogue Lim autour des cœurs du parent ? Combien de ces trous les relevés plus récents comblent-ils ? Que deviennent alors la composition des cœurs, la case sous 94 kpc et les classes P30 et référence de R-2026-05 ?
- **Échantillon.** Les 764 cœurs de R-2026-04, dans des cônes de rayon min(3θ_G, 60′) autour du centre gelé. Parent photométrique : galaxies SDSS DR17 `PhotoPrimary` de type 3, de magnitude r Petrosian désrougie < 17,77, avec une contrepartie Legacy Surveys DR9 propre à moins de 2″ (`brick_primary`, `fracmasked_r` < 0,4, `fracin_r` > 0,3, `fracflux_r` < 5, `nobs_r` ≥ 1). Cette contrepartie écarte les fragments de grandes galaxies que contient la photométrie SDSS seule. Seuls comptent les cœurs dont la BGG est retrouvée dans son cône.
- **Redshifts.** Une galaxie est présente dans Lim si une entrée du catalogue complet SDSS(L) se trouve à moins de 3″. Une galaxie absente reçoit le premier redshift trouvé à 3″, dans cet ordre : SDSS DR17 (`class` GALAXY, `zWarning` = 0) ; DESI DR1 (`zpix`, `zcat_primary`, GALAXY, `zwarn` = 0, Δχ² > 40, 0,003 < z < 0,05) ; LAMOST DR5 (GALAXY, z > 0,003) ; NED (incertitude < 0,002, sans drapeau photométrique). NED n'est interrogé que pour les galaxies restées sans redshift. Concordance avec un cœur : |Δv| ≤ 1 000 km/s.
- **Dénombrements.**
  (a) Fraction de galaxies absentes de Lim selon la distance au plus proche voisin photométrique (< 30″, 30–55″, 55–90″, > 90″).
  (b) Redshifts retrouvés par source, au total et à z < 0,06. Dans les cônes couverts par DESI, part des trous à z < 0,05 que DESI comble. Doublons possibles : à moins de 6″ et de 0,003 en z d'une entrée Lim.
  (c) Cœurs dont la composition change : une galaxie retrouvée, concordante, à 3 mag au plus de la BGG et plus proche de la BGG que le satellite le plus éloigné. Les trois galaxies les plus proches de la BGG forment le nouveau cœur. R_ij est recalculé selon la convention de R-2026-04. Migrations entre les cases < 94, 94–219, 219–450 et > 450 kpc.
  (d) Pour les cœurs modifiés qui finissent sous 94 kpc, isolement approché θ_N/θ_G ≥ 3 : cercle englobant minimal, voisins à 3 mag au plus de la BGG, concordants ou sans redshift. Pas de critère de brillance de surface.
  (e) Fragments possibles parmi les membres entrants : distance au membre existant le plus proche inférieure à deux fois son rayon r50 SDSS.
  (f) Satellites de la fenêtre présents dans la table de R-2026-05 : compagnon absent de Lim à |Δr| ≤ 2,5 mag, sous 30 kpc (retrouvé à |Δv| ≤ 300 km/s, ou sans redshift) et sous 100 kpc (retrouvé à |Δv| ≤ 1 000 km/s, ou sans redshift).
- **Inférence.** Aucune : dénombrements, sans bootstrap ni contraste entre bras.
- **Vérifications.** Avec l'ancienne composition, le R_ij recalculé doit reproduire le R_ij gelé. Les doublons sont dénombrés.
- **Aveuglement (règle 5).** DESI : positions et redshifts seulement, à z < 0,05. La requête déborde donc sur la coquille 0,0452–0,05, sans aucune mesure de galaxie. Legacy Surveys : le dépôt ne garde que les positions et les indicateurs de qualité en r. L'extraction de faisabilité contenait aussi le type, le flux et le rayon Tractor de toutes les sources des cônes, y compris des galaxies d'arrière-plan de la coquille. Ces colonnes n'ont servi qu'à repérer des fragments parmi les membres entrants (z < 0,05), puis ont été effacées.
- **Règle de décision.** Descriptive. Une réanalyse de R-2026-05 (classes P30 et référence avec les redshifts retrouvés, et exclusion photométrique pour la référence) ferait l'objet d'une entrée distincte, inscrite avant tout calcul de score.
- **Producteurs.** `claude_fetch_redshift_completion` (données, réseau ; `data/external/redshift_completion/`) et `claude_redshift_completion_census` (clés `zc_`).

**Exécution R-2026-11, 5 décembre 2026.** Entrée pas encore commitée au moment du calcul. Une seule exécution dans le pipeline ; rapport complet : [`analyses/redshift_completion_census.txt`](../analyses/redshift_completion_census.txt). La BGG est retrouvée dans 757 cônes sur 764. Lim y manque 12,9 % des 37 047 galaxies. Ce taux atteint 32,9 % à moins de 30″ du plus proche voisin et 27,5 % entre 30 et 55″, contre 8 à 10 % au-delà. 60 % des galaxies absentes ont un redshift dans une source plus récente, mais seulement 794 à z < 0,06 (DESI 376, NED 313, LAMOST 94, SDSS 11) ; les autres redshifts SDSS DR17 sont ceux de galaxies d'arrière-plan (z médian 0,22). Dans les cônes couverts par DESI DR1, DESI fournit 60 % des trous à bas redshift connus. 110 cœurs sur 757 (14,5 %) changent de composition, dont un seul CG4 (Lim 225), et leur R_ij médian baisse de 29 %. Les cœurs sous 94 kpc passent de 46 à 59, dont 11 venus de la fenêtre. Sur les 21 cœurs modifiés qui finissent sous 94 kpc, 4 passent l'isolement approché (Lim 5217, 229, 1743 et 7386), et 3 si l'on compte les voisins sans redshift. Deux des 123 membres entrants sont des fragments possibles. Dans la fenêtre, 11 satellites deviendraient P30 (dont 2 CG4), pour 28 observés, et 15 ont un compagnon sous 30 kpc encore sans redshift. Enfin, 18 des 211 satellites de référence (8,5 %) ont un voisin de luminosité comparable, absent de Lim, à moins de 100 kpc : la définition de la référence aurait dû les exclure.

### R-2026-12 — Réanalyse optique complétée en redshift et contrôle visuel sur l'ensemble du parent (suite de R-2026-05, R-2026-06 et R-2026-11)

- **Inscrite le :** 2026-12-05, par Gemini (avant tout calcul de score `disturbance` ou de contraste sur les classes complétées ; répond directement à la règle de décision de R-2026-11).
- **Statut :** réanalyse de sensibilité et de calibration enregistrée sur l'échantillon SDSS gelé (non confirmatoire au sens du Papier IV ; deux volets fixés ci-dessous, aucune variante additionnelle).
- **Questions :**
  1. *(Volet A — fenêtre commune 94–219 kpc)* L'excès `CG4 − Control4C` de compagnons lents P30 et la calibration de $Y = 1 - p_{\rm MNo}$ de R-2026-05 survivent-ils lorsqu'on ajoute les compagnons spectroscopiques manqués par collision de fibres SDSS (retrouvés dans R-2026-11) et qu'on purifie photométriquement la référence isolée ($> 100\,$kpc) ?
  2. *(Volet B — calibration sur tous les 764 hôtes parents)* Étendre la calibration en vitesse ($A_{\rm slow}$, $A_{\rm fast}$) et le contrôle visuel apparié en apparence de R-2026-06 (mêmes quatre calipers stricts, sans relâchement) à l'ensemble des 2 067 satellites `primary_complete` des 764 hôtes parents — en incluant les voisins spectroscopiques discordants en vitesse ($|\Delta v| > 1000\,$km/s) des catalogues gelés de R-2026-11 (SDSS DR17, LAMOST, NED, Lim, DESI $z < 0{,}05$) — permet-il de séparer perturbation physique et superposition visuelle dans les régimes lent ($\le 300\,$km/s) et rapide ($300$–$1000\,$km/s) ?
- **Échantillon et données :**
  - Satellites gelés de R-2026-04 (`satellites.csv`, `primary_complete`, $z \le 0{,}0452$) : 653 satellites exacts (`CG4`/`Control4C`) dans la fenêtre 94–219 kpc (Volet A) et 2 067 satellites sur les 764 hôtes parents (Volet B).
  - Catalogue unifié de voisins : union des galaxies Lim+17 canoniques de R-2026-05 ($|\Delta\log M_\star| \le 1$) et des galaxies propres absentes de Lim gelées dans R-2026-11 (`sdss_dr17_cones.csv` filtrées par `ls_dr9_quality.csv`, $|\Delta r_0| \le 2{,}5\,$mag, séparation $\ge 1''$, doublons Lim $< 6''$ et $|\Delta z| < 0{,}003$ écartés). Aucune propriété de galaxie DESI dans $0{,}0452 < z \le 0{,}0969$ (règle 5 strictement respectée).
  - Seeing PSF $r$ par brique Legacy Surveys DR8 (`survey-bricks.fits.gz`, `survey-bricks-dr8-north/south.fits.gz` — tables de briques uniquement, aucune propriété de galaxie) extrait pour les 2 292 satellites parents et gelé dans `data/external/visual_control/legacy_dr8_psf_parent.csv` ; photométrie `r0` et `r50` uniforme SDSS DR17 déjà gelée dans `sdss_dr17_cones.csv`.
- **Définitions exactes des classes :**
  - *Lente (`p30_comp`)* : voisin spectroscopique (Lim `zsrc` $\in \{0,1,2,5,6\}$ ou redshift retrouvé R-2026-11) à $r_p < 30\,$kpc et $|\Delta v| \le 300\,$km/s (repère CMB pour Lim, héliocentrique `zobs` pour les sources retrouvées).
  - *Rapide (`fast_comp`)* : voisin spectroscopique à $r_p < 30\,$kpc, $300 < |\Delta v| \le 1000\,$km/s, et aucun voisin `p30_comp`.
  - *Contrôle projeté discordant (`proj_comp`)* : voisin propre à $r_p < 30\,$kpc, $|\Delta r_0| \le 2{,}5\,$mag (ou Lim $|\Delta\log M_\star| \le 1$), spectre valide à $|\Delta v| > 1000\,$km/s, et aucun voisin `p30_comp` ni `fast_comp`.
  - *Référence isolée purifiée (`ref_clean`)* : satellite couvert jusqu'à $100\,$kpc dans son cône (`cov100`), sans voisin Lim $|\Delta\log M_\star| \le 1$ ni voisin photométrique propre SDSS+LS DR9 $|\Delta r_0| \le 2{,}5\,$mag (avec ou sans redshift) dans $r_p < 100\,$kpc.
- **Modèles et inférence :**
  - *Volet A (fenêtre 94–219 kpc, 653 satellites) :* mêmes régressions OLS et covariables que R-2026-05 (`log_rij`, `log_mass`, `log_nelig`, `logM180`, `log_rbgg`, `z`) avec bootstrap conjoint des hôtes physiques (3 999 tirages, graine `20261205`) pour : fréquence `p30_comp` (`CG4 − Control4C`), score $100\Delta_Y$, $A_{\rm slow}$ et $A_{\rm fast}$ contre `ref_clean`. Borne de sensibilité sur la fréquence `p30_comp` en incluant/excluant les 15 voisins $< 30\,$kpc encore sans redshift (cas extrême tous `CG4` vs tous `Control4C` ou comptage photométrique complet `< 30 kpc`).
  - *Volet B (764 hôtes parents, 2 067 satellites) :* (1) $A_{\rm slow}$, $A_{\rm fast}$, et $A_{\rm proj}$ contre `ref_clean` (mêmes 6 covariables + `is_cg`, bootstrap 3 999 hôtes) ; (2) appariement exact de R-2026-06 sans remise et sans relâchement des calipers (`0,15` dex en $\log_{10}\theta$, `0,5` mag en $\Delta r_0$ signé, `0,20` dex en $\log_{10}(r_{50}/\mathrm{FWHM})$, `0,20''` en FWHM, même région nord/sud) des cohortes `slow` et `fast` contre `proj_comp`, avec bootstrap par composantes connexes d'hôtes (3 999 tirages, graine `20261205`).
- **Contrôle positif :** $A_{\rm slow}$ contre `ref_clean` doit rester fortement positif dans les deux volets.
- **Règle de décision :** Rapporter le Volet A comme vérification de robustesse de R-2026-05 face aux collisions de fibres. Pour le Volet B, si l'appariement visuel sur le parent complet atteint $\ge 10$ composantes indépendantes et que l'IC à 95 % de $Y_{\rm phys} - Y_{\rm proj}$ exclut zéro dans le régime lent et/ou rapide, rapporter la séparation empirique entre perturbation physique et superposition visuelle ; si le régime rapide reste compatible avec zéro au-delà des superpositions visuelles, conclure que la non-inversibilité en fraction d'interactions rapides est une limite physique/instrumentale mesurée et non un simple manque de témoins projetés.
- **Producteurs :** `gemini_fetch_visual_psf_parent` (données, réseau : briques DR8 uniquement) et `gemini_optical_completed` (analyse ; clés `optc_`, données de figure `paper/figures/optical_completed.dat`).

**Exécution R-2026-12, 5 décembre 2026.** Seeing DR8 par brique gelé pour 2 292/2 292 satellites parents (`data/external/visual_control/dr8_brick_psf_parent.csv`). *Volet A (fenêtre 94–219 kpc, 653 satellites, 242 hôtes, 0 tirage singulier) :* l'ajout des 10 paires P30 retrouvées (`28 -> 38`) et la purification photométrique de la référence isolée (`211 -> 194`) **renforcent** l'excès `CG4 − Control4C` de compagnons P30 de $+6{,}11$ à **$+7{,}11\,[+0{,}95,\,+13{,}84]$ points** ($+7{,}70\,[+0{,}97,\,+14{,}85]$ pts en incluant les 15 voisins $< 30\,$kpc encore sans redshift), tandis que $\Delta_Y$ demeure $-0{,}76\,[-4{,}21,\,+2{,}99]$ pts ; $A_{\rm slow} = +14{,}64\,[+6{,}18,\,+22{,}56]$ pts et $A_{\rm fast} = +9{,}54\,[-3{,}34,\,+24{,}40]$ pts contre la référence purifiée. *Volet B (764 hôtes parents, 2 067 satellites, 79 lents, 31 rapides, 36 projetés discordants $|\Delta v| > 1000\,$km/s, 905 références purifiées) :* contre la référence purifiée, $Y$ croît de $+16{,}72\,[+10{,}94,\,+22{,}59]$ pts (lents), $+9{,}28\,[+2{,}27,\,+17{,}06]$ pts (rapides), et déjà $+6{,}06\,[+1{,}01,\,+11{,}71]$ pts pour les simples superpositions discordantes. À apparence strictement appariée (mêmes 4 calipers que R-2026-06 sans relâchement), l'écart physique moins superposition visuelle est nul dans les deux régimes : **$-0{,}73\,[-12{,}18,\,+11{,}00]$ pts** sur 15 paires lentes (13 composantes indépendantes ; moyennes $33{,}5$ vs $34{,}2$ pts) et **$+1{,}45\,[-10{,}73,\,+13{,}45]$ pts** sur 11 paires rapides (11 composantes ; $31{,}9$ vs $30{,}5$ pts), pour des témoins discordants situés à $|\Delta v| = 1\,700$–$34\,500\,$km/s. Résultat décisif : dans les cœurs de groupes, le score `1 - p_MNo` réagit presque à l'identique à la proximité visuelle d'un voisin d'arrière-plan qu'à une paire spectroscopique appariée, empêchant l'inversion directe $\Delta_Y/A$ en fraction d'interactions physiques.

### R-2026-13 — Validation inter-relevés ALFALFA–FASHI DR2 et audit de robustesse de la branche H I (suite de R-2026-08/10)

- **Inscrite le :** 2026-12-05, par Gemini (avant tout calcul de validation croisée ou de sensibilité sur les masses et limites H I).
- **Statut :** audit de validation et de sensibilité enregistré de la branche H I secondaire (`R-2026-08/10`), sur les catalogues déjà gelés (zéro téléchargement).
- **Questions :**
  1. Sur les 483 cœurs parents situés dans le recouvrement commun ALFALFA $\alpha.100 \cap$ FASHI DR2, les masses totales de quartet $M_{\rm HI,obs}$ concordent-elles entre Arecibo et FAST (260 détections communes), et nos limites supérieures censurées ALFALFA $M_{\rm HI,lim}$ (estimées depuis le `rms` local et $W_{50}=200\,$km/s) encadrent-elles empiriquement les 38 non-détections ALFALFA détectées plus profondément par FASHI DR2 ?
  2. Les deux conclusions H I de R-2026-10 (pente de compacité $\log\langle R_{ij}\rangle$ à composition fixée et contraste nul `CG4 − Control4C` en fenêtre commune) résistent-elles aux variantes de sensibilité déclarées : largeur de raie fiducielle $W_{50} \in \{150, 300\}\,$km/s pour les non-détections, ajout de la masse de halo $\log_{10} M_{180}$, restriction aux détections non ambiguës + non-détections, et pente de compacité mesurée dans `Control4C` seul ?
- **Échantillon et données :** Table gelée `output/hi/parent_cores_hi.csv` et catalogues complets ALFALFA $\alpha.100$ et FASHI DR2 déjà gelés dans R-2026-08/10 (764 cœurs parents, 483 dans le recouvrement commun).
- **Mesures et inférence :**
  1. *Validation inter-télescopes (recouvrement commun) :* sur les 260 détections communes, médiane, dispersion robuste ($1{,}4826\times\mathrm{MAD}$) et corrélation de Spearman de $\log_{10} M_{\rm HI,obs}^{\rm FASHI} - \log_{10} M_{\rm HI,obs}^{\rm ALFALFA}$ (tous et non ambigus dans les deux relevés) ; sur les 38 cœurs non détectés dans ALFALFA mais détectés dans FASHI DR2, fraction vérifiant $M_{\rm HI,obs}^{\rm FASHI} \le M_{\rm HI,lim}^{\rm ALFALFA}$ et médiane de $\log_{10}(M_{\rm HI,obs}^{\rm FASHI} / M_{\rm HI,lim}^{\rm ALFALFA})$.
  2. *Audit de sensibilité Tobit (4 variantes pré-spécifiées, séparément dans ALFALFA et FASHI DR2, bootstrap 3 999 hôtes physiques graine `20261205`) :* (i) $W_{50} = 150\,$km/s ; (ii) $W_{50} = 300\,$km/s ; (iii) ajout de $\log_{10} M_{180}$ aux covariables ; (iv) exclusion des détections ambiguës intra-quartet ; (v) pente en $\log_{10}\langle R_{ij}\rangle$ restreinte aux cœurs `Control4C` seuls.
- **Contrôle positif :** Concordance étroite des masses détectées entre Arecibo et FAST (décalage médian $< 0{,}1\,$dex, $\rho > 0{,}85$) et majorité des nouvelles détections FASHI DR2 situées sous ou près de $M_{\rm HI,lim}^{\rm ALFALFA}$.
- **Règle de décision :** Documenter la calibration inter-télescopes et la stabilité des bornes Tobit dans la Sect. 4 ; si une variante change matériellement le signe ou l'amplitude de la pente de compacité ou du contraste `CG4 − Control4C`, le rapporter explicitement comme incertitude systématique.
- **Producteur :** `gemini_hi_validation` (analyse ; clés `hiv_`).

**Exécution R-2026-13, 5 décembre 2026.** Validation inter-télescopes sur les 483 cœurs du recouvrement commun ALFALFA $\alpha.100 \cap$ FASHI DR2 : sur les 260 détections communes (193 non ambiguës dans les deux relevés), le décalage médian $\log M_{\rm HI}^{\rm FASHI} - \log M_{\rm HI}^{\rm ALFALFA}$ vaut **$-0{,}036\,$dex** ($\sigma_{\rm MAD} = 0{,}184\,$dex, $\rho = 0{,}872$ ; identique à $-0{,}036\,$dex et $\rho = 0{,}878$ sur les non ambiguës). Sur les 38 non-détections ALFALFA détectées plus profondément par FASHI DR2, **23/38 (60,5 %)** vérifient $M_{\rm HI,obs}^{\rm FASHI} \le M_{\rm HI,lim}^{\rm ALFALFA}$ et **29/38 (76,3 %)** sont à $\le +0{,}15\,$dex, avec une médiane à **$-0{,}05\,$dex** (IQR $[-0{,}19,\,+0{,}11]$), validant empiriquement nos limites locales de censure. Audit de sensibilité Tobit (0/3 999 échecs sur les 18 modèles) : (i) $W_{50} \in \{150, 300\}\,$km/s déplace le contraste `CG4 − Control4C` de $\le 0{,}02\,$dex (FASHI DR2 : $-0{,}03\,[-0{,}34,\,+0{,}25]$ et $-0{,}02\,[-0{,}29,\,+0{,}23]$ dex ; ALFALFA : $-0{,}20$ et $-0{,}16\,$dex) et laisse inchangée la pente en $\log\langle R_{ij}\rangle$ ($+0{,}33$/$+0{,}30$ FASHI, $+0{,}29$/$+0{,}26$ ALFALFA) ; (ii) exclure les détections ambiguës conserve le contraste nul (`CG4 − Control4C` : $-0{,}16\,[-0{,}74,\,+0{,}14]$ ALFALFA, $+0{,}12\,[-0{,}22,\,+0{,}42]$ FASHI) ; (iii) la pente en $\log\langle R_{ij}\rangle$ persiste dans `Control4C` seul ($+0{,}29\,[+0{,}01,\,+0{,}57]$ ALFALFA ; $+0{,}41\,[+0{,}09,\,+0{,}73]$ FASHI) ; (iv) **résultat critique** : l'ajout de la masse de halo $\log_{10} M_{180}$ conserve intact le contraste nul `CG4 − Control4C` ($-0{,}08\,[-0{,}35,\,+0{,}18]$ FASHI, $-0{,}20\,[-0{,}52,\,+0{,}04]$ ALFALFA) mais **atténue d'environ 40 % la pente de compacité** ($+0{,}19\,[-0{,}08,\,+0{,}46]$ ALFALFA, $+0{,}18\,[-0{,}14,\,+0{,}50]$ FASHI, les deux IC englobant zéro), indiquant qu'une fraction substantielle de la tendance brute en $\langle R_{ij}\rangle$ reflète l'effet de la masse de halo hôte.

### R-2026-14 — Origine de l'excès de compagnons P30 : membres du cœur et référence de sélection (suite de R-2026-05 et R-2026-12)

- **Inscrite le :** 2026-12-05, par Claude, à la demande de Matthieu (« réfléchis aux directions dans lesquelles on pourrait aller, et commence le travail »), **avant tout calcul**. Aucun croisement entre les compagnons des rosters gelés (`output/optical/satellite_pairs.csv`, `completed_pairs_parent.csv`) et les membres des cœurs n'a été fait.
- **Statut :** exploratoire (interprétation du seul excès positif rapporté par le papier III) ; trois volets fixés ci-dessous, deux variantes de contraste au total, aucune autre.
- **Question :** R-2026-05 et R-2026-12 cherchent les compagnons dans tout le catalogue de voisins, y compris la BGG et les deux autres satellites du cœur. À séparation médiane $\langle R_{ij}\rangle$ fixée, les critères de Hickson (compacité sur le cercle englobant, population, isolement) peuvent retenir plus souvent des quartets contenant une paire serrée. L'excès `CG4 − Control4C` de compagnons P30 ($+6{,}11$ puis $+7{,}11$ points) traduit-il des compagnons supplémentaires autour des satellites ou seulement la géométrie interne des quartets que l'étiquette sélectionne ?
- **Échantillon :** satellites de la fenêtre 94–219 kpc des deux rosters gelés (R-2026-05 : 103 CG4 et 550 Control4C, Lim seul ; R-2026-12 volet A : 653 satellites, classes complétées). Membres du cœur pris dans `cores.csv` du gel R-2026-04 (`bgg_objid`, `sat1_objid` à `sat3_objid`).
- **Volet A (descriptif) :** pour chaque satellite P30, classer son compagnon lent le plus proche en (i) membre du même cœur (BGG ou autre satellite), (ii) autre galaxie du même hôte Lim, (iii) autre galaxie. Dénombrer par bras et par roster, et compter les satellites P30 qui ont aussi au moins un compagnon lent non membre.
- **Volet B (contraste, 2 variantes) :** redéfinir P30 en retirant les trois autres membres du cœur des voisins candidats, toutes les autres définitions inchangées. Recalculer la fréquence ajustée `CG4 − Control4C` avec l'OLS, les six covariables, les graines et les 3 999 tirages d'hôtes de R-2026-05 (roster Lim seul) et de R-2026-12 volet A (roster complété). La référence isolée et le score $Y$ ne changent pas ; aucun contraste de score n'est recalculé.
- **Volet C (sélection seule, modèle jouet) :** dans le scénario triaxial de `claude_pilote_orientation_jouet` (mêmes paramètres et graine, aucune interaction, aucune paire liée), calculer pour chaque vue la fraction des trois satellites du cœur ayant un autre membre du cœur à $r_p < 30\,$kpc, $|\Delta v| \le 300\,$km/s et $|\Delta \log L| \le 1$ (équivalent du dex de masse) ; puis la même fraction avec n'importe quelle galaxie éligible de l'hôte. Contraste « CG-like − tous les cœurs » à $\langle R_{ij}\rangle$ et $\log M$ appariés par la repondération de `matched_contrast` (bootstrap de 1 000 hôtes, IC percentiles à 95 %).
- **Contrôle positif :** le modèle jouet doit reproduire à un facteur deux près le niveau observé de P30 intra-cœur dans Control4C (volet A) ; sinon son contraste n'est pas utilisé. Pour le volet B, la fréquence P30 non membre doit rester mesurable (au moins dix satellites P30 non membres dans le roster complété).
- **Règle de décision :** (1) si les compagnons membres du cœur portent l'essentiel de l'excès (volet A), si l'IC à 95 % du contraste sans membres contient zéro dans les deux rosters (volet B) et si le modèle jouet produit par la seule sélection au moins la moitié de l'excès intra-cœur observé (volet C), le manuscrit attribue l'excès P30 à la géométrie des quartets sélectionnés à $\langle R_{ij}\rangle$ fixé et réécrit le résumé et les conclusions en conséquence ; (2) si le contraste sans membres reste positif (IC excluant zéro) dans le roster complété, l'interprétation actuelle (compagnons supplémentaires) est conservée et la décomposition est rapportée ; (3) entre les deux, rapporter les trois volets sans trancher.
- **Producteur :** `claude_p30_origin` (`analyses/p30_origin.py`) ; clés `p30o_`.
