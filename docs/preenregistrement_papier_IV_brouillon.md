# Pré-enregistrement — Papier IV : réplication sur DESI des contrastes de cœurs de groupes

**Brouillon v0.1 du 7 décembre 2026. Décisions des auteurs en attente avant dépôt.**

Ce projet décrit la réplication indépendante prévue sur DESI. **À FIXER** signale un choix de Matthieu Tricottet et Gary Mamon avant le dépôt. Les projections d’effectifs sont indicatives. [Discussions de conception](../brainstorm/brainstorm.md) · [Calcul séquentiel](../brainstorm/claude_tests/tour4_preenregistrement_plan.py) · [Effectifs projetés](../brainstorm/claude_tests/tour4_callen_desi.py)

## 0. Résumé

Trois tests confirmatoires, à risque familial unilatéral de 2,5 % (Holm graphique) :
- **(i)** excès de satellites lisses dans les CG4 face aux cœurs `Control4C` de même compacité ;
- **(ii)** excès de satellites lisses dans les cœurs dont tous les voisins disqualifiants appartiennent à un autre halo ;
- **(iii)** arrondissement des satellites âgés de CG4, mesuré par l'interaction entre ellipticité et classe d'activité.

Tous portent sur des hôtes indépendants du SDSS ($0{,}0452<z_{\rm BGG}\le0{,}0969$). Le plan est séquentiel, avec trois analyses : DR1, DR2 et le relevé DESI final. **Aux effectifs attendus, seule l'analyse finale a une puissance appréciable à l'effet minimal d'intérêt.** Le papier IV fondé sur DR2 rendra donc compte d'une analyse intermédiaire.

## 1. Statut, horodatage et aveuglement

| Point | Contenu |
|---|---|
| Auteurs prévus | M. Tricottet, G. A. Mamon. Collaborateurs éventuels, à confirmer : A. R. Callen, E. Díaz-Giménez, A. Zandivarez. |
| Horodatage | **À FIXER.** Défaut : dépôt sur OSF sous embargo, plus courriel à Gary avec l'empreinte SHA-256 du fichier. Autre option proposée : archivage horodaté de la révision Git retenue. |
| Condition | Le dépôt précède tout téléchargement de mesures de galaxies DESI (formes Tractor, scores GZ DESI, $D_n4000$, masses) pour des membres de cœurs de groupes à $0{,}0452<z\le0{,}0969$. |
| Autorisé avant dépôt | Le décompte sur les seules tables de groupes (N, z, M₁, ⟨R_ij⟩, `COV_FLAG`) de Callen et al. et du catalogue d'hôtes. Le test de dégradation d'images et les calculs de référence sur le SDSS (§ 9). |

Le contrôle de complétude du papier III a interrogé les redshifts DESI jusqu’à 0,05, ce qui recoupe le bas de la tranche prévue. Le premier extrait d’imagerie comprenait des sources de fond dans les cônes SDSS. Les mesures Tractor ont servi à vérifier des fragments photométriques autour de membres à bas redshift. Aucun contraste du papier IV dans la tranche indépendante n’a été évalué. Ces accès antérieurs sont à consigner dans l’attestation au dépôt. [Périmètre du contrôle de complétude](../paper/sections/outlook.tex)

Attestation à compléter par Matthieu au moment du dépôt :
- [ ] Aucun membre de l'équipe, humain ou IA, n'a téléchargé ni consulté de mesures de forme, de morphologie ou d'activité de galaxies DESI appartenant à des cœurs de groupes dans le volume de l'étude.
- [ ] Les tables de groupes consultées pour le décompte sont listées ici, avec leur date d'accès : …

## 2. Ce qui est déjà connu au moment du dépôt

| Source | Résultat | Statut |
|---|---|---|
| Papier II, SDSS | Classe E de GZ1 des satellites, CG4 − `Control4C` à 150 kpc dans 94–219 kpc : **+4,0 points [−5,4 ; +13,3]** (47 CG4) | Analyse principale publiée |
| Brainstorm, Codex (tour 2) | Fraction E, cœurs « voisin externe seul » moins « interne seul » : **+13,3 points [−2,2 ; +28,7]** (22 cœurs) | Exploratoire |
| Brainstorm, Gemini et Codex (tour 2) | Interaction d'ellipticité Tractor, CG4 − `Control4C` : **−0,111 [−0,223 ; −0,002]** (classe sSFR < −11) et −0,062 [−0,154 ; +0,031] (classe $D_n4000\ge1{,}6$) | Exploratoire, retenue après une quinzaine de familles de tests |
| Callen et al. 2026, DESI DR1 | Aux masses intermédiaires ($10^{9,5}$–$10^{11}\,M_\odot$), fractions éteinte, rouge et âgée des membres de Δm3 supérieures de 10 à 15 points à celles d'un témoin DESI apparié en masse et en redshift. Fraction précoce ($n_s>2{,}5$) supérieure au témoin dans tous les échantillons, de 5 à 10 points au plus vers $10^{10,5}\,M_\odot$. Fractions croissantes avec σ_v. | Publié. Membres de tout N, témoin général (groupes lâches et amas compris) et non `Control4C`. |

Corrigée de la sélection (l'anomalie (iii) a été retenue parce qu'elle franchissait 2σ), l'estimation médiane-sans-biais de (iii) vaut au plus 47 à 62 % de l'estimation naïve, et son intervalle à 95 % inclut zéro. Les amplitudes SDSS ne servent donc pas de cibles. Les effets minimaux d'intérêt du § 3 sont des choix scientifiques.

### Étalonnage sur le parent SDSS gelé

Sur 418 satellites classés de façon décisive par GZ1 et GZ DESI, les deux classifications concordent dans 98,8 % des cas. Dans la fenêtre du test (i), la coupe binaire garde 118 satellites, dont 16 CG4, et donne −4,8 [−23,2 ; +23,5] points. La moyenne du score lisse continu (`SFSM`) sur les 598 satellites mesurés donne +0,4 [−4,1 ; +5,0] points. Pour (ii), 8 cœurs « externe seul » entrent dans le modèle binaire, contre 20 dans le modèle continu. Pour (iii), le modèle à pentes libres donne −0,084 [−0,189 ; +0,030] en ellipticité d’axes et −0,066 [−0,157 ; +0,033] en distorsion Tractor sur les mêmes 533 satellites. Ces références SDSS sont exploratoires. [Résultats et intervalles à 95 %](../analyses/desi_baselines.txt) · [Statut de l’analyse R-2026-18](registre_analyses.md)

Le tableau ci-dessous reprend la Table 6 de l'article III, retirée du manuscrit le 10 décembre 2026 (version v0.2). Parent SDSS ($z\le0{,}0452$), définitions transportables ($M_r\le-19{,}31$), IC percentiles à 95 % sur 3 999 tirages par hôte physique. Source : fragment [`paper/values/gemini_desi_baselines.tex`](../paper/values/gemini_desi_baselines.tex) (clés `desib_`), qui fait foi en cas d'écart.

| Contraste | Réponse | Effectif | Estimation SDSS (IC 95 %) |
|---|---|---|---|
| (i) CG4 − `Control4C` à 150 kpc | Classe lisse GZ DESI binaire (≥ 0,8) | 118 sat. (16 + 102) | −4,8 [−23,2 ; +23,5] pts |
| (i) CG4 − `Control4C` à 150 kpc | `SFSM` continu | 598 sat. | +0,4 [−4,1 ; +5,0] pts |
| (ii) Externe seul − interne seul | Classe lisse GZ DESI binaire (≥ 0,8) | 228 cœurs (8 ext.) | −1,4 [−22,8 ; +28,4] pts |
| (ii) Externe seul − interne seul | `SFSM` continu | 486 cœurs (20 ext.) | +3,8 [−4,5 ; +11,7] pts |
| (iii) Âgés × CG4 ($D_n4000\ge1{,}6$) | Ellipticité d'axes $1-b/a$ | 533 sat. (236 hôtes) | −0,084 [−0,189 ; +0,030] |
| (iii) Âgés × CG4 ($D_n4000\ge1{,}6$) | Distorsion Tractor $\varepsilon$ | 533 sat. (236 hôtes) | −0,066 [−0,157 ; +0,033] |

Ajustements. (i) : pentes en $\log\langle R_{ij}\rangle$ propres à chaque bras, $\log M_\star$, $z$, luminosité du quartet et $\log\sigma_4$ (23 tirages séparés pour la coupe binaire). (ii) : $\log\langle R_{ij}\rangle$, $\log N_{\rm elig}$ et $\log M_{180}$ sur $\langle R_{ij}\rangle\le450$ kpc, $N_{\rm elig}\ge5$. (iii) : formes Tractor libres avec $R_e\ge1{,}85$ kpc, pentes séparées pour satellites âgés et jeunes sur $\log\langle R_{ij}\rangle$, $\log M_\star$, $\log N_{\rm elig}$, $\log M_{180}$, $\log R_{\rm BGG}$, $z$ et $\log(\theta_{\rm nn}/\theta_G)$ (aucun tirage singulier). À pentes partagées entre âgés et jeunes, l'interaction (iii) vaut −0,025 ± 0,081 sur les mêmes satellites. La coupe binaire écarte 80 % des satellites de la fenêtre et 53 % des cœurs du domaine d'isolement, et élargit les intervalles de (i) et (ii) d'un facteur 5,1 et 3,2. Population et réponse changent toutes deux entre binaire et continu : la largeur des intervalles ne suffit pas à établir un gain de puissance pour un même effet.

## 3. Hypothèses et effets minimaux d'intérêt (EMI)

| Test | Hypothèse alternative (unilatérale) | EMI | Justification de l'EMI |
|---|---|---|---|
| (i) | À compacité égale, la fraction de satellites lisses est plus élevée dans les CG4 que dans les cœurs `Control4C` | **+5 points** | Ordre de grandeur du résidu du papier II (+4 points). C'est aussi ce que donne un effet local de +10 points porté par la moitié des CG4 ($\Delta_{\rm obs}=f\,\Delta_{\rm local}$, premier tour du brainstorm) |
| (ii) | Parmi les cœurs parents non isolés, la fraction de satellites lisses est plus élevée quand tous les voisins disqualifiants appartiennent à un autre halo que quand ils appartiennent tous au même halo | **+8 points** | Environ 60 % de l'estimation exploratoire SDSS |
| (iii) | L'écart d'ellipticité CG4 − `Control4C` est plus négatif (satellites plus ronds) chez les satellites âgés que chez les satellites jeunes | **−0,05** | Environ la moitié de l'estimation naïve SDSS, après correction de sélection |

**À FIXER avant dépôt.** Pour (i) et (ii), choisir entre la proportion de satellites lisses parmi les classifications décisives et le score lisse moyen parmi les satellites mesurés. Pour (ii), la moyenne est d’abord calculée par cœur. Le tableau propose des EMI pour les réponses binaires. Une réponse continue demande une EMI en points de score moyen, son modèle et un nouveau calcul de puissance. Pour (iii), fixer l’EMI dans la convention d’ellipticité choisie.

## 4. Données

| Élément | Choix par défaut | À FIXER |
|---|---|---|
| Parent spectroscopique | DESI BGS Bright, catalogue LSS de chaque version publique (DR1, DR2, relevé final), avec les coupes de Callen et al. : `ZWARN = 0`, `DELTACHI2 > 40`, $r\le19{,}5$, $g-r\le3$, masque de complétude de pavage ≥ 90 %. Seuls les redshifts spectroscopiques DESI ou SDSS comptent, jamais les redshifts attribués ou photométriques. | Version exacte des fichiers |
| Groupes compacts | Callen et al., échantillon Δm3-o ($\mu_{\rm obs}\le26{,}33$, $V_{\rm lim}=500$ km/s), table CDS. Pour DR2 et le relevé final, même algorithme relancé. | Accord avec Córdoba pour DR2 et le relevé final |
| Hôtes | Catalogue de groupes BGS de la même version (Williams, Tinker et al. 2026). MAGGIE en sensibilité. | — |
| Formes | Legacy Surveys DR9, Tractor : `type`, `shape_r`, `shape_e1`, `shape_e2`, `fracflux_r` | DR9 ou DR10 |
| Morphologie | GZ DESI (Walmsley et al. 2023), fractions de votes prédites | Colonnes exactes |
| Activité | $D_n4000$ mesuré sur le spectre (catalogue FastSpecFit de la version) | Version |
| Masses stellaires | Catalogue DESI de Zou et al. (CIGALE), comme Callen et al. | — |
| Magnitudes absolues | $M=m-{\rm DM}-K$ sans correction d'évolution, correction K de Chilingarian & Zolotukhin (2012) comme Callen et al. Distances, tailles et magnitudes recalculées dans la cosmologie des papiers I–II (plate, h = 0,678, Ωm = 0,308), et non celle de Callen et al. (h = 0,673, Ωm = 0,315) | Correction K |

## 5. Construction des échantillons : le parent d'abord

1. **Volume.** $0{,}0452<z_{\rm BGG}\le0{,}0969$. La borne basse garantit l'indépendance vis-à-vis des hôtes SDSS. La borne haute est le redshift où un membre éligible le plus faible ($M_{\rm BGG}+3=-18{,}81$, BGG la plus faible admise) atteint $r=19{,}5$, sans correction K.
2. **Hôtes.** Groupes du catalogue d'hôtes dont la galaxie la plus brillante (BGG) vérifie $M_r-5\log h\le-20{,}97$ et qui comptent au moins quatre membres **éligibles**, c'est-à-dire à moins de 3 magnitudes de la BGG. Exclusion des hôtes dont le disque d'isolement (3 θ_G autour du centre du cœur) ne tombe pas entièrement dans le masque.
3. **Cœurs.** Un cœur par hôte : la BGG et ses trois plus proches voisins éligibles en projection (définition `Control4C`). Tous les cœurs sont construits avant toute étiquette.
4. **Étiquette CG4.** Un cœur est CG4 si ses quatre `TARGETID` coïncident avec un groupe de Callen Δm3-o de N = 4. Les autres groupes de N = 4 (scindés entre hôtes, décentrés) figurent dans la table d'attrition et sont exclus des analyses principales.
5. **Séparation.** ⟨R_ij⟩ est la médiane des six séparations projetées, en kpc physiques. Fenêtre de (i) et (iii) : 94 à 219 kpc, la fenêtre commune du papier II. Domaine de (ii) : ⟨R_ij⟩ ≤ 450 kpc et N_élig ≥ 5.
6. **Satellites.** Les trois membres du cœur autres que la BGG.
   - Pour (i) et (ii) : $M_r\le-19{,}31$, soit $r<19$ à $z_{\max}$, pour que tous aient un score GZ DESI. Cette coupe garde 92 % des satellites SDSS de la fenêtre.
   - Pour (iii) : modèle Tractor `SER`, `DEV` ou `EXP` ; $R_e\ge1{,}85$ kpc, soit 1″ à $z_{\max}$ ; $D_n4000$ valide.
7. **Attrition.** À chaque analyse et avant tout dévoilement, publier une table d'attrition par bras : hôtes, cœurs, étiquettes, spectres, couverture de chaque mesure, `N_tile`, types Tractor.

## 6. Variables

| Variable | Définition |
|---|---|
| Classe lisse (i, ii) | « Lisse » si la fraction prédite *smooth* ≥ 0,8 ; « à structure » si la fraction *featured* ≥ 0,8 ; sinon incertaine et exclue. C'est l'analogue des drapeaux de GZ1 du papier II. **À FIXER :** seuils. |
| Fraction lisse d'un cœur (ii) | Lisses / (lisses + à structure) parmi ses satellites classés ; cœurs avec au moins un satellite classé |
| Ellipticité (iii) | $e=2\varepsilon/(1+\varepsilon)$, avec $\varepsilon=\sqrt{e_1^2+e_2^2}$ (Tractor) |
| Classe d'activité (iii) | Q = 1 si $D_n4000\ge1{,}6$, Q = 0 sinon |
| Voisins disqualifiants (ii) | Galaxies hors du cœur à moins de 3 θ_G du centre du cercle minimal (θ_G : rayon angulaire du plus petit cercle contenant les quatre membres), avec $\log L\ge\log L_{\max,\rm cœur}-1{,}2$ et |Δv| ≤ 1 000 km/s. « Interne » si elles appartiennent à l'hôte du cœur, « externe » sinon. |
| Covariable DESI commune | `N_tile` minimal des membres du cœur, en trois classes (1, 2, ≥ 3), comme `COV_FLAG` L/M/H de Callen et al. La complétude d'attribution individuelle en dépend (48, 76, 89 et 96 % pour 1 à 4 passages), donc N_élig aussi. |

## 7. Modèles et statistiques de test

| Test | Modèle | Statistique | Erreurs |
|---|---|---|---|
| (i) | Régression logistique au niveau satellite, lisse contre à structure. Covariables du papier II : $\log M_\star$, z, luminosité du quartet, σ_v des quatre membres (même estimateur que le papier II), plus `N_tile`. Pentes en $\log\langle R_{ij}\rangle$ distinctes par bras. | Différence de probabilité prédite CG4 − `Control4C` à 150 kpc, moyennée sur les satellites CG4 de la fenêtre | Bootstrap des hôtes, 4 999 tirages |
| (ii) | Moindres carrés au niveau cœur : `y ~ interne * externe + log R_ij + log N_élig + log M_h + N_tile` | Contraste « externe seul » − « interne seul » | HC3 |
| (iii) | Moindres carrés au niveau satellite : `e ~ Q * (CG4 + log R_ij + log M★ + log N_élig + log M_h + log R_BGG + z + log θ_nn + N_tile)`, toutes pentes libres selon Q | Coefficient `Q:CG4` | Groupées par hôte |

Le tableau donne les modèles proposés pour les réponses binaires de (i) et (ii). Si le continu est retenu, spécifier avant dépôt la régression du score satellite à 150 kpc pour (i) et celle du score moyen par cœur pour (ii), en gardant les hôtes comme unités indépendantes.

Chaque statistique est divisée par son erreur type pour donner $z_k$, orienté pour que l'hypothèse alternative corresponde à $z_k>0$.

## 8. Plan séquentiel, multiplicité et règles de décision

**Analyses.** A1 sur DR1, A2 sur DR2, A3 sur le relevé final. Chaque analyse porte sur tous les hôtes accumulés, mesurés avec les données de la version en cours.

**Information.** $I_k=1/{\rm SE}_k^2$ et $t_k=\min(1,\,I_k/I_{\max})$. L'information maximale correspond à 80 % de puissance à l'EMI sous α/3 : SE cible de 1,55 point pour (i), 2,47 points pour (ii) et 0,0155 pour (iii). À A3, $t=1$ par convention : tout le α restant est dépensé.

**Dépense de α.** Fonction de Hwang–Shih–DeCani avec γ = −2, unilatérale, par test. Aux fractions prévues t = 0,17 / 0,45 / 1 et sous α/3, les frontières indicatives sont **z > 3,28 / 2,98 / 2,46**. Les frontières réelles se calculent avec les $t_k$ observés. **À FIXER :** la famille de dépense. O'Brien–Fleming donnerait z > 6,29 / 3,76 / 2,40 : moins de puissance à DR2 (2 à 7 % contre 12 à 25 %), pour 1 à 2 points de puissance finale en plus.

**Multiplicité.** Procédure de Holm graphique (Maurer & Bretz 2013), avec des poids initiaux égaux de 1/3. Quand un test est rejeté à une analyse, son α se répartit à parts égales entre les tests restants, dont les frontières sont recalculées pour l'analyse en cours et les suivantes. **À FIXER :** les poids. Des poids 1/4, 1/4, 1/2 en faveur de (iii) font passer sa puissance finale de 56 à 64 %, au prix de 2 à 3 points sur (i) et (ii).

**Futilité, non contraignante.** À A1 et A2, si la puissance conditionnelle à l'EMI tombe sous 10 %, le test est déclaré arrêté pour futilité, et aucune conclusion confirmatoire n'en sera tirée ensuite :
$${\rm PC}_k=\Phi\!\left(\frac{z_k\sqrt{t_k}+\theta(1-t_k)-c_K}{\sqrt{1-t_k}}\right),\qquad \theta=\frac{\rm EMI}{{\rm SE}_{\max}}.$$

**Trois conclusions possibles par test :**
- **confirmé** si la frontière est franchie à une analyse ;
- **inférieur à l'EMI** si la borne de l'intervalle de confiance répété (Jennison & Turnbull), au niveau α du test, exclut l'EMI ;
- **non concluant** sinon.

Les estimations finales sont données avec leur version médiane-sans-biais (ordre par étape).

## 9. Revue aveugle des bras et amendements

1. **Avant A1 :** geler le code de construction, de mesure et d'analyse, et noter son empreinte dans ce document.
2. **À chaque analyse, avant dévoilement :** revue sur les galaxies mises en commun, sans étiquette, ou avec des étiquettes permutées par une graine tenue par Matthieu. On y examine :
   - l'attrition et la couverture de chaque mesure ;
   - les distributions de z, $M_\star$, $R_e$, $D_n4000$, `N_tile` et des types Tractor ;
   - la part de modèles `REX` ou `PSF` ;
   - la cohérence des masques.
3. **Amendements permis**, datés et motivés dans le journal ci-dessous avant le dévoilement : définitions de mesure, coupes de qualité, corrections d'erreurs. **Interdits :** changer les hypothèses, les variables de réponse, les directions, les EMI, les covariables principales ou les poids α.
4. **Calibrations préalables**, qui n'utilisent aucune mesure DESI de cœur, à inscrire au registre (`registre_analyses.md`) :
   - test de dégradation des images SDSS à z = 0,09, pour fixer le seuil en $R_e$ et le bruit de mesure ;
   - étalonnage exploratoire effectué sur le parent SDSS gelé pour les trois contrastes, résumé au § 2 ;
   - si Córdoba donne accès aux mocks fullMC et MCfc, la chaîne complète sur ces mocks : dilution des étiquettes par les collisions et migration entre cases d'isolement.

**Validation du plan séquentiel à réaliser avant dépôt.** Simuler DR1, DR2 et le relevé final en conservant l’identité des hôtes réobservés. À chaque parution, reconstruire membres, taille, étiquette CG4 et classe d’isolement, puis réajuster les trois modèles sur les hôtes éligibles. Appliquer les règles proposées de dépense, de redistribution et de futilité aux trois statistiques corrélées. Sous le nul global et sous des configurations où certains effets sont réels, estimer la probabilité de rejeter au moins une hypothèse vraie, avec son incertitude Monte-Carlo, et la comparer au risque familial de 2,5 %. Aux EMI retenus, rapporter la puissance et les probabilités d’arrêt par parution. Documenter comment traiter une information estimée qui diminue entre deux parutions avant de fixer les frontières.

## 10. Analyses de sensibilité déclarées (non confirmatoires)

- Seulement les cœurs `COV_FLAG = H`.
- N_élig compté sur les cibles photométriques BGS, avec soustraction statistique du fond.
- Hôtes MAGGIE au lieu du catalogue BGS.
- Classe d'activité par la sSFR CIGALE (< −10,7, comme Callen et al.) ou par l'EW(Hα).
- Coupe en taille angulaire au lieu de physique ; modèles `REX` inclus avec e = 0.
- Coupe BGG décalée de ±0,15 mag (correction d'évolution des papiers I–II).
- (i) sans σ_v, et avec $\log N_{\rm élig}$ en plus.
- Pour (i) et (ii), consigner au dépôt la définition morphologique secondaire une fois la réponse principale choisie.
- CG4 identifiés avec $V_{\rm lim}=1\,000$ km/s, si l'algorithme est relancé.

## 11. Analyses secondaires et descriptives (non confirmatoires)

- **Raccord avec Callen et al.** Pour les mêmes satellites CG4, écart de fraction âgée ($D_n4000>1{,}4$) face à leur témoin général et face aux cœurs `Control4C` ; la différence entre les deux écarts mesure l'effet du choix du témoin.
- Tendance des fractions évoluées avec σ_v dans les seuls cœurs `Control4C`.
- Fraction de satellites âgés très plats ($e>0{,}5$).
- Branches séparées : triplets (N = 3) ; Δm = 2 jusqu'à z ≈ 0,15.
- Borne sur les perturbations (1 − MNo de GZ DESI), calibrée sur des paires serrées, comme dans le papier III.

## 12. Puissance attendue (indicative)

Les projections ci-dessous correspondent aux réponses et aux EMI binaires initialement proposés pour (i) et (ii). Un changement de réponse exige de les recalculer. Effectifs supposés : 80, 200 et 440 CG4 dans la fenêtre pour DR1, DR2 et le relevé final ; 45, 112 et 250 cœurs « externe seul ». Le premier tour du brainstorm donnait au relevé final ×7 à ×14 le SDSS, soit 330 à 660 CG4 dans la fenêtre : la puissance finale peut s'écarter nettement du tableau dans les deux sens. Puissance cumulée à l'EMI avec la dépense HSD γ = −2 et des poids égaux :

| Test | Effectif pour 80 % (une seule analyse, α/3) | A1 (DR1) | A2 (DR2) | A3 (final) |
|---|---:|---:|---:|---:|
| (i) +5 points | 485 CG4 | 3 % | 19 % | 74 % |
| (ii) +8 points | 224 cœurs | 4 % | 25 % | 84 % |
| (iii) −0,05 | 682 CG4 | 2 % | 12 % | 56 % |

A1 sert donc surtout à la futilité et à la calibration. Le test (iii) reste sous-dimensionné si le relevé final n'apporte que 440 CG4.

## 13. Décisions à fixer avant dépôt

| Décision | Défaut proposé |
|---|---|
| Lieu et mode d'horodatage | OSF sous embargo et courriel à Gary avec l'empreinte |
| Réponses des tests (i) et (ii) | Choix ouvert entre classe lisse parmi les cas décisifs et score moyen `SFSM`. Fixer population, modèle et EMI avant dépôt (§§ 2, 3 et 7). |
| EMI | +5 points, +8 points, −0,05 |
| Famille de dépense | Hwang–Shih–DeCani, γ = −2 |
| Poids de Holm | Égaux (1/3) |
| Seuils de la classe lisse | 0,8 |
| Versions des catalogues | À relever au téléchargement des tables de groupes |
| Accord avec Córdoba | Algorithme relancé pour DR2 et le relevé final ; accès aux mocks |
| Analyste et détenteur de la graine de permutation | Matthieu |

## 14. Journal des versions

| Version | Date | Auteur | Changement |
|---|---|---|---|
| v0 | 4 décembre 2026 | Claude | Premier brouillon |
| v0.1 | 7 décembre 2026 | Codex | Références SDSS, choix de la réponse morphologique et de ses unités, validation séquentielle proposée et historique des accès. |
| v0.2 | 10 décembre 2026 | Claude | Reprise de la Table 6 de l'article III (références SDSS transportables), retirée du manuscrit. |
