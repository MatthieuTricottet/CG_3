# Pré-enregistrement du papier IV — CG4 et cœurs Control4C dans DESI et GAMA

**Brouillon v0.6 du 11 décembre 2026. Décisions des auteurs en attente avant dépôt.**

À séparation projetée égale, les satellites des quartets compacts (CG4) diffèrent-ils de ceux des cœurs de groupes ordinaires (Control4C) ? DESI fournit le test principal. GAMA fournit une comparaison sur un parent spectroscopique très complet jusque dans les paires serrées. Les simulations de Córdoba doivent établir si les deux sélections distinguent aussi des environnements différents en trois dimensions. **À FIXER** signale un choix de Matthieu Tricottet et Gary Mamon avant le dépôt. [Discussions de conception](../brainstorm/brainstorm.md) · [Calcul séquentiel](../brainstorm/claude_tests/tour4_preenregistrement_plan.py) · [Effectifs DESI projetés](../brainstorm/claude_tests/tour4_callen_desi.py) · [Calcul de puissance du test (iv)](../brainstorm/claude_tests/tour5_test_iv_puissance.txt)

## 0. Résumé

Le plan confirmatoire DESI prévoit trois tests et un quatrième proposé, à risque familial unilatéral de 2,5 % (Holm graphique).
- **(i)** excès de satellites lisses dans les CG4 face aux cœurs `Control4C` de même compacité ;
- **(ii)** parmi les cœurs parents qui échouent au critère d’isolement, excès de satellites lisses quand tous les voisins disqualifiants sont externes à l’hôte, par rapport aux cœurs où ils sont tous internes ;
- **(iii)** arrondissement des satellites âgés de CG4, mesuré par l'interaction entre ellipticité et classe d'activité ;
- **(iv)** vieillissement des satellites vers l'isobarycentre du cœur, plus marqué dans les CG4 que dans les cœurs `Control4C`. **Retenu par Matthieu le 11 décembre 2026, après lecture de R-2026-27 ; accord de Gary attendu.** Ajouté après une estimation exploratoire du SDSS (§ 2), il est le seul test inspiré par un indice et porte un poids initial réduit (§ 8).

Les hôtes des deux relevés occupent la même tranche au-delà du SDSS des papiers I–III ($0{,}0452<z_{\rm BGG}\le0{,}0969$). Les tests (i), (iii) et (iv) comparent CG4 et Control4C dans la fenêtre commune de 94 à 219 kpc. Le test (ii) utilise le parent complet des cœurs éligibles (§ 5). Control4B et RG4 restent des comparaisons historiques du papier II. Les analyses DESI se succèdent à DR1, DR2 et au relevé final. Les mesures GAMA et les simulations étalonnent l’interprétation du contraste (§ 9) et se lisent séparément de cette séquence. Aux effectifs DESI attendus, seule l’analyse finale a une puissance appréciable à l’effet minimal d’intérêt.

## 1. Statut, horodatage et aveuglement

| Point | Contenu |
|---|---|
| Auteurs prévus | M. Tricottet, G. A. Mamon. Collaborateurs éventuels, à confirmer : A. R. Callen, E. Díaz-Giménez, A. Zandivarez. |
| Horodatage | **À FIXER.** Défaut : dépôt sur OSF sous embargo, plus courriel à Gary avec l'empreinte SHA-256 du fichier. Autre option proposée : archivage horodaté de la révision Git retenue. |
| Condition | Le dépôt précède tout téléchargement ou consultation des formes Tractor, scores GZ DESI, $D_n4000$, sSFR, masses stellaires et classes d’activité des galaxies des cœurs DESI ou GAMA dans la tranche étudiée. L’aveuglement couvre aussi les hôtes communs aux deux relevés. |
| Autorisé avant dépôt | Construire les hôtes et compter les cœurs avec les identifiants, positions, redshifts et leur provenance, magnitudes, appartenances, géométrie et masques. Lire ces seules colonnes dans les catalogues publiés. Les calculs sur le SDSS de référence et sur les simulations sont décrits au § 9. |

Le contrôle de complétude du papier III a interrogé les redshifts DESI jusqu’à 0,05, ce qui recoupe le bas de la tranche prévue. Le premier extrait d’imagerie comprenait des sources de fond dans les cônes SDSS. Les mesures Tractor ont servi à vérifier des fragments photométriques autour de membres à bas redshift. Aucun contraste du papier IV dans la tranche indépendante n’a été évalué. Ces accès antérieurs sont à consigner dans l’attestation au dépôt. [Périmètre du contrôle de complétude](../paper/sections/outlook.tex)

Attestation à compléter par Matthieu au moment du dépôt :
- [ ] Aucun membre de l’équipe, humain ou IA, n’a téléchargé ni consulté de mesures de forme, de morphologie ou d’activité pour les cœurs DESI ou GAMA dans le volume de l’étude, sous réserve des accès antérieurs consignés ci-dessus.
- [ ] Les tables de groupes consultées pour le décompte sont listées ici, avec leur date d'accès : …

## 2. Ce qui est déjà connu au moment du dépôt

| Source | Résultat | Statut |
|---|---|---|
| Papier II, SDSS | Classe E de GZ1 des satellites, CG4 − `Control4C` à 150 kpc dans 94–219 kpc : **+4,0 points [−5,4 ; +13,3]** (47 CG4) | Analyse principale publiée |
| Brainstorm, Codex (tour 2) | Fraction E, cœurs « voisin externe seul » moins « interne seul » : **+13,3 points [−2,2 ; +28,7]** (22 cœurs) | Exploratoire |
| Brainstorm, Gemini et Codex (tour 2) | Interaction d'ellipticité Tractor, CG4 − `Control4C` : **−0,111 [−0,223 ; −0,002]** (classe sSFR < −11) et −0,062 [−0,154 ; +0,031] (classe $D_n4000\ge1{,}6$) | Exploratoire, retenue après une quinzaine de familles de tests |
| Registre, Claude (R-2026-26) | Pente de log sSFR (MPA–JHU) des satellites en $\log R_{\rm cen}$, distance à l'isobarycentre du cœur, CG4 − `Control4C` : **+0,51 [−0,10 ; +1,08] dex/dex** (38 CG4, 108 satellites). Pentes par bras : CG4 +0,66 [+0,10 ; +1,19], `Control4C` +0,15 [−0,08 ; +0,38]. Vers la BGG, les deux bras ont un gradient (+0,68 et +0,51) et leur écart vaut +0,17 [−0,23 ; +0,66]. | Exploratoire, la plus forte de 8 estimations non corrigées. Le test (iv) a été ajouté après l'avoir vue. |
| Registre, Claude (R-2026-27) | Même contraste en $D_n4000$ MPA–JHU (fibre) : **−0,092 [−0,260 ; +0,093] par dex** (38 CG4, 108 satellites), du signe de l'indice ($D_n4000$ plus élevé vers l'isobarycentre). Pentes : CG4 −0,152 [−0,307 ; +0,021], `Control4C` −0,059 [−0,132 ; +0,006]. Gradient commun vers la BGG : −0,147 [−0,197 ; −0,097] par dex. | Étalonnage de conception inscrit. Mêmes galaxies que R-2026-26, donc pas une réplication. Rapport à l'écart-type 1,0, contre 1,7 en sSFR. |
| Callen et al. 2026, DESI DR1 | Aux masses intermédiaires ($10^{9,5}$–$10^{11}\,M_\odot$), fractions éteinte, rouge et âgée des membres de Δm3 supérieures de 10 à 15 points à celles d'un témoin DESI apparié en masse et en redshift. Fraction précoce ($n_s>2{,}5$) supérieure au témoin dans tous les échantillons, de 5 à 10 points au plus vers $10^{10,5}\,M_\odot$. Fractions croissantes avec σ_v. | Publié. Membres de tout N, témoin général (groupes lâches et amas compris) et non `Control4C`. |

Corrigée de la sélection (l'anomalie (iii) a été retenue parce qu'elle franchissait 2σ), l'estimation médiane-sans-biais de (iii) vaut au plus 47 à 62 % de l'estimation naïve, et son intervalle à 95 % inclut zéro. Les amplitudes SDSS ne servent donc pas de cibles. Les effets minimaux d'intérêt du § 3 sont des choix scientifiques. Il en va de même pour (iv) : son indice SDSS est le maximum de huit estimations, et son intervalle inclut zéro. L'EMI de (iv) est donc ancré sur le gradient commun vers la BGG, bien mesuré dans les deux bras, et non sur l'indice.

### Effectif GAMA avant attribution des hôtes

Le 11 décembre 2026, le décompte sur m3V5, sans consultation des réponses, donne **438 groupes, dont 62 quartets**. Parmi ces quartets, 19 ont leur BGG dans la tranche du § 5, puis 12 passent la coupe de luminosité de la BGG et environ 7 la fenêtre de séparation. On a utilisé la magnitude absolue publiée, le redshift CMB du membre le plus brillant en magnitude apparente et les six distances projetées recalculées au redshift CMB moyen. Les positions des membres sont arrondies à 0,001°. Le dernier nombre précède la vérification des identités, du masque d’isolement, des hôtes MAGGIE-L et de la couverture GZ DESI. L’étalonnage des pertes de voisins peut utiliser tous les cœurs éligibles de la zone commune (§ 9). [Tables A.1 et A.2](https://doi.org/10.26093/cds/vizier.36910006)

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
| (iv) | À séparation ⟨R_ij⟩ égale, l'activité des satellites baisse vers l'isobarycentre du cœur plus fortement dans les CG4 que dans les cœurs `Control4C` | **La moitié du gradient commun vers la BGG**, mesuré dans la fenêtre du SDSS dans la réponse retenue ([R-2026-27](registre_analyses.md), § 9). En $D_n4000$ : **0,074 par dex** (gradient commun de −0,147) | Un surcroît moitié moindre que le gradient établi des satellites vers la BGG aurait un sens physique. Ce choix ne dépend pas de l'amplitude de l'indice. |

**À FIXER avant dépôt.** Pour (i) et (ii), choisir entre la proportion de satellites lisses parmi les classifications décisives et le score lisse moyen parmi les satellites mesurés. Pour (ii), la moyenne est d’abord calculée par cœur. Le tableau propose des EMI pour les réponses binaires. Une réponse continue demande une EMI en points de score moyen, son modèle et un nouveau calcul de puissance. Pour (iii), fixer l’EMI dans la convention d’ellipticité choisie. Pour (iv), retenu avec la réponse $D_n4000$ (journal, v0.6), l'EMI vaut 0,074 par dex (R-2026-27).

## 4. Données

| Source | DESI | GAMA |
|---|---|---|
| Parent spectroscopique | BGS Bright, catalogue LSS de chaque version. Coupes de Callen et al. (`ZWARN = 0`, `DELTACHI2 > 40`, $r\le19{,}5$, $g-r\le3$, complétude de pavage ≥ 90 %). Pour les membres et les voisins, conserver les redshifts mesurés et tracer l’origine DESI ou SDSS. | Parent de Zandivarez et al. dans G09, G12 et G15 (180 deg²), complété par les spectres SDSS brillants. Limite native $r=19{,}7$, complétude en redshift supérieure à 98 %. |
| Catalogue compact | Callen et al. (2026), Δm3-o. Même algorithme à relancer pour DR2 et le relevé final. | Zandivarez et al. (2024), m3V5, tables A.1 et A.2 corrigées le 28 avril 2026. |
| Hôtes principaux | MAGGIE-L sur le parent DESI. | MAGGIE-L sur le parent GAMA. |
| Vérification des hôtes | Catalogue BGS de Williams, Tinker et al. (2026) sur son empreinte commune avec Callen. | Groupes ordinaires et appartenances des tables A.3 et A.4 de **Zandivarez et al. (2024)**, obtenus sur ce parent GAMA avec la méthode de Rodríguez & Merchán (2020). |

Les sélections Δm3-o et m3V5 imposent toutes deux trois magnitudes d’écart maximal à la galaxie la plus brillante (BGG), une brillance de surface observée $\mu_r\le26{,}33$ mag arcsec$^{-2}$ et un écart maximal de 500 km/s à la vitesse médiane. Elles incluent des triplets. Le § 5 définit le sous-échantillon de quartets. [Callen et al., table 2](https://arxiv.org/html/2612.04297v1#S3) · [Zandivarez et al., §§ 2–3](https://arxiv.org/html/2408.07031v1) · [Tables GAMA corrigées](https://doi.org/10.26093/cds/vizier.36910006)

**Mesures communes.** Galaxy Zoo DESI fournit, pour les deux relevés, les fractions de votes prédites sur l’imagerie Legacy Surveys DR8 ($r<19$). Le score *smooth* mesure l’apparence lisse, compatible avec une elliptique ou une lenticulaire dont le disque est peu visible. La définition de la réponse (continue ou binaire) sera fixée une seule fois pour les deux relevés (§ 3). Les magnitudes absolues suivent $M=m-{\rm DM}-K$, sans correction d’évolution. Recalculer distances, luminosités et séparations dans la cosmologie des papiers I–II ($h=0{,}678$, $\Omega_m=0{,}308$, géométrie plate). **À FIXER** avant dépôt, la correction K (par défaut Chilingarian & Zolotukhin), les versions des fichiers, les colonnes et le raccord photométrique entre relevés. [Walmsley et al.](https://arxiv.org/abs/2309.11425)

**Mesures complémentaires DESI.** Formes Tractor de Legacy Surveys (`type`, `shape_r`, `shape_e1`, `shape_e2`, `fracflux_r`, DR9 ou DR10 à fixer), $D_n4000$ FastSpecFit et masses stellaires CIGALE de Zou et al. La fibre DESI de 1,5″ couvre 1,4 à 2,8 kpc de diamètre dans la tranche retenue, à comparer aux 1,6 à 2,7 kpc couverts par la fibre SDSS de 3″ pour 80 % des satellites de référence. GAMA fournit ici les appartenances, la géométrie et la comparaison morphologique. Le modèle d’activité du § 7 est celui de DESI.

### Construction et vérification des hôtes

Gary appliquera la variante en luminosité de MAGGIE aux deux parents spectroscopiques. Le modèle estime l’appartenance dans l’espace des phases projeté et la masse du halo par appariement en abondance de la luminosité de groupe. Employer la même version, les mêmes paramètres physiques, la même définition de masse et la même règle d’attribution (hôte de probabilité maximale parmi les hôtes admis). Documenter les limites en luminosité, les masques et la complétude propres à chaque relevé. Conserver les probabilités pour le § 10 et identifier les galaxies sans hôte attribué. [Duarte & Mamon](https://academic.oup.com/mnras/article/453/4/3848/2593658)

Dans chaque relevé, reconstruire les cœurs avec le catalogue d’hôtes publié (§ 10). Le catalogue Williams utilise la classe d’activité tirée de $D_n4000$ et de la couleur dans l’attribution des satellites et des masses de halo. Il traite aussi des redshifts manquants par attribution. Restreindre les membres et les voisins aux redshifts mesurés (drapeau `Z_ASSIGNED_FLAG` égal à 0 ou −1) laisse subsister l’influence des valeurs attribuées sur les groupes publiés. Cette dépendance importe surtout pour (iii) et (iv). [Williams, Tinker et al.](https://arxiv.org/abs/2610.20919) · [Drapeaux du catalogue](https://data.desi.lbl.gov/doc/releases/dr1/vac/bgs-groups/)

**Calibration SDSS.** Sur le parent SDSS gelé, comparer MAGGIE-L aux hôtes de Lim et al. pour les appartenances, les cœurs gagnés ou perdus dans la fenêtre et les classes d’isolement de (ii). Consigner ce calcul au registre.

## 5. Construction des échantillons : le parent d'abord

1. **Volume.** $0{,}0452<z_{\rm BGG}\le0{,}0969$. La borne basse garantit l'indépendance vis-à-vis des hôtes SDSS. La borne haute est le redshift où un membre éligible le plus faible ($M_{\rm BGG}+3=-18{,}81$, BGG la plus faible admise) atteint $r=19{,}5$, sans correction K.
2. **Hôtes.** Groupes du catalogue d'hôtes dont la galaxie la plus brillante (BGG) vérifie $M_r-5\log h\le-20{,}97$ et qui comptent au moins quatre membres **éligibles**, c'est-à-dire à moins de 3 magnitudes de la BGG. Exclusion des hôtes dont le disque d'isolement (3 θ_G autour du centre du cœur) ne tombe pas entièrement dans le masque.
3. **Cœurs.** Un cœur par hôte : la BGG et ses trois plus proches voisins éligibles en projection (définition `Control4C`). Tous les cœurs sont construits avant toute étiquette.
4. **Étiquettes CG4 et Control4C.** Dans chaque relevé, joindre après construction les listes de membres des quartets compacts (Δm3-o ou m3V5). Utiliser les identifiants DESI ou, pour GAMA, une correspondance univoque avec le parent établie sur les positions et les redshifts. Un cœur reçoit l’étiquette CG4 si l’ensemble de ses quatre membres coïncide exactement avec celui d’un quartet compact. Le témoin Control4C est un cœur dont aucun membre n’appartient à un quartet du catalogue compact, y compris les quartets scindés entre plusieurs hôtes. Recenser les recouvrements partiels, les quartets décentrés ou scindés et les correspondances ambiguës. Les cœurs à identité partiellement commune restent dans le parent du test (ii). [Règle des papiers II–III](../paper/sections/data.tex)
5. **Séparation.** Calculer la médiane des six séparations projetées ⟨R_ij⟩ en kpc physiques à la distance de diamètre angulaire au redshift CMB moyen des quatre membres. Pour (i), (iii) et (iv), retenir 94 ≤ ⟨R_ij⟩ ≤ 219 kpc. Pour (ii), retenir tous les cœurs parents avec ⟨R_ij⟩ ≤ 450 kpc et N_élig ≥ 5, puis classer leurs voisins selon le § 6.
6. **Satellites.** Les trois membres du cœur autres que la BGG.
   - Pour (i) et (ii), appliquer $M_r\le-19{,}31$ aux satellites après construction du cœur. Cette coupe vise la limite $r<19$ de GZ DESI et garde 92 % des satellites SDSS de la fenêtre. Vérifier la couverture effective et les associations ambiguës, notamment en paire serrée, dans chaque bras et chaque relevé.
   - Pour (iii) : modèle Tractor `SER`, `DEV` ou `EXP` ; $R_e\ge1{,}85$ kpc, soit 1″ à $z_{\max}$ ; $D_n4000$ valide.
   - Pour (iv) : $D_n4000$ valide, sans coupe de forme ni de taille.
7. **Attrition.** Compter par relevé, catalogue d’hôtes et bras les hôtes éligibles, cœurs, quartets à quatre membres identiques, chevauchements, spectres et mesures disponibles. Ajouter `N_tile` et les types Tractor pour DESI. Tracer les correspondances d’hôtes DESI–GAMA dans l’empreinte commune pour le contrôle apparié du § 9.

## 6. Variables

| Variable | Définition |
|---|---|
| Classe lisse (i, ii) | « Lisse » si la fraction prédite *smooth* ≥ 0,8 ; « à structure » si la fraction *featured* ≥ 0,8 ; sinon incertaine et exclue. C'est l'analogue des drapeaux de GZ1 du papier II. **À FIXER :** seuils. |
| Fraction lisse d'un cœur (ii) | Lisses / (lisses + à structure) parmi ses satellites classés ; cœurs avec au moins un satellite classé |
| Ellipticité (iii) | $e=2\varepsilon/(1+\varepsilon)$, avec $\varepsilon=\sqrt{e_1^2+e_2^2}$ (Tractor) |
| Classe d'activité (iii) | Q = 1 si $D_n4000\ge1{,}6$, Q = 0 sinon |
| Réponse de (iv) | $D_n4000$ continu, mesuré dans une ouverture comparable au SDSS (§ 4). La log sSFR CIGALE (Zou et al.), globale mais tirée de modèles d'ajustement de la photométrie (SED) et mal contrainte chez les galaxies éteintes, passe en sensibilité (§ 10). Choix du 11 décembre 2026 (journal, v0.6). |
| Distance à l'isobarycentre (iv) | $R_{\rm cen}$ : séparation angulaire entre le satellite et l'isobarycentre des quatre membres du cœur (moyenne des vecteurs unitaires), convertie en kpc physiques à la distance de diamètre angulaire du cœur, comme R-2026-25. Variable : $\log\max(R_{\rm cen},1\ {\rm kpc})$ |
| Voisins disqualifiants (ii) | Galaxies hors du cœur à moins de 3 θ_G du centre du cercle minimal (θ_G est le rayon angulaire du plus petit cercle contenant les quatre membres), avec $\log L\ge\log L_{\max,\rm cœur}-1{,}2$ et $\lvert\Delta v\rvert\le1\,000$ km/s. Un voisin est interne s’il appartient à l’hôte du cœur, externe si un autre hôte lui est attribué. Consigner séparément les appartenances indéterminées. |
| Covariable DESI commune | `N_tile` minimal des membres du cœur, en trois classes (1, 2, ≥ 3), comme `COV_FLAG` L/M/H de Callen et al. La complétude d'attribution individuelle en dépend (48, 76, 89 et 96 % pour 1 à 4 passages), donc N_élig aussi. |

## 7. Modèles et statistiques de test

| Test | Modèle | Statistique | Erreurs |
|---|---|---|---|
| (i) | Régression logistique au niveau satellite, lisse contre à structure. Covariables du papier II : $\log M_\star$, z, luminosité du quartet, σ_v des quatre membres (même estimateur que le papier II), plus `N_tile`. Pentes en $\log\langle R_{ij}\rangle$ distinctes par bras. | Différence de probabilité prédite CG4 − `Control4C` à 150 kpc, moyennée sur les satellites CG4 de la fenêtre | Bootstrap des hôtes, 4 999 tirages |
| (ii) | Moindres carrés au niveau cœur : `y ~ interne * externe + log R_ij + log N_élig + log M_h + N_tile` | Contraste « externe seul » − « interne seul » | HC3 |
| (iii) | Moindres carrés au niveau satellite : `e ~ Q * (CG4 + log R_ij + log M★ + log N_élig + log M_h + log R_BGG + z + log θ_nn + N_tile)`, toutes pentes libres selon Q | Coefficient `Q:CG4` | Groupées par hôte |
| (iv) | Moindres carrés au niveau satellite : `D4 ~ CG4 * log R_cen + log R_ij + log M★ + log N_élig + log M_h + z + N_tile`, contrôles de R-2026-26 plus `N_tile`, sans $\log R_{\rm BGG}$ | Coefficient `CG4:log R_cen`, de signe inversé : $z>0$ quand le $D_n4000$ croît plus vite vers l'isobarycentre dans les CG4 | Groupées par hôte |

Le tableau donne les modèles DESI proposés pour les réponses binaires de (i) et (ii). Si le continu est retenu, spécifier avant dépôt la régression du score satellite à 150 kpc pour (i) et celle du score moyen par cœur pour (ii), en gardant les hôtes comme unités indépendantes.

Dans GAMA, décrire la réponse GZ DESI retenue dans la même fenêtre. Donner les effectifs de satellites et de cœurs par bras, les valeurs par cœur et la distribution de ⟨R_ij⟩. Estimer le contraste descriptif là où les séparations des deux bras se recouvrent, avec son incertitude entre hôtes. Le petit nombre de CG4 limite l’ajustement des covariables. Identifier les hôtes partagés avec DESI dans toute comparaison des estimations.

Le modèle de (iv) reprend l'estimand qui a produit l'indice SDSS : il ne fixe pas $R_{\rm BGG}$. $\log R_{\rm BGG}$ et $\log R_{\rm cen}$ sont corrélés (Spearman +0,63 dans les CG4, +0,67 dans les `Control4C`), et les ajuster ensemble gonflerait l'erreur type d'environ ×1,3 : la puissance finale à l'EMI tomberait de 47 à 23 %. Le modèle conjoint, qui dit laquelle des deux distances porte le gradient, est une analyse secondaire (§ 11).

Chaque statistique est divisée par son erreur type pour donner $z_k$, orienté pour que l'hypothèse alternative corresponde à $z_k>0$.

## 8. Plan séquentiel, multiplicité et règles de décision

**Analyses.** A1 sur DR1, A2 sur DR2, A3 sur le relevé final. À chaque analyse, l’information et la dépense de α sont calculées sur les hôtes DESI accumulés, avec les mesures de la version en cours. Les contrôles GAMA, les reconstructions avec les hôtes publiés et les simulations ont un statut descriptif.

**Information.** $I_k=1/{\rm SE}_k^2$ et $t_k=\min(1,\,I_k/I_{\max})$. L'information maximale correspond à 80 % de puissance à l'EMI sous α/3 : SE cible de 1,55 point pour (i), 2,47 points pour (ii) et 0,0155 pour (iii). À A3, $t=1$ par convention : tout le α restant est dépensé.

**Dépense de α.** Fonction de Hwang–Shih–DeCani avec γ = −2, unilatérale, par test. Aux fractions prévues t = 0,17 / 0,45 / 1 et sous α/3, les frontières indicatives sont **z > 3,28 / 2,98 / 2,46**. Avec (iv) au poids 0,1, ses frontières sont z > 3,58 / 3,33 / 2,87 aux effectifs prévus. Les frontières réelles se calculent avec les $t_k$ observés. **À FIXER :** la famille de dépense. O'Brien–Fleming donnerait z > 6,29 / 3,76 / 2,40 : moins de puissance à DR2 (2 à 7 % contre 12 à 25 %), pour 1 à 2 points de puissance finale en plus.

**Multiplicité.** Procédure de Holm graphique (Maurer & Bretz 2013), avec des poids initiaux égaux de 1/3, puis 0,3 / 0,3 / 0,3 / 0,1 avec (iv). Quand un test est rejeté à une analyse, son α se répartit à parts égales entre les tests restants, dont les frontières sont recalculées pour l'analyse en cours et les suivantes. **À FIXER :** les poids. Sans (iv), des poids 1/4, 1/4, 1/2 en faveur de (iii) font passer sa puissance finale de 56 à 64 %, au prix de 2 à 3 points sur (i) et (ii). Le poids 0,1 de (iv) coûte 1 à 2 points aux trois autres tests et lui laisse 47 % à l'EMI (cupcake, § 12). Avec un poids de 0,25, (iv) aurait 59 %. Avec un poids nul, (iv) ne serait testé qu'avec l'α recyclé d'un test rejeté. L'information cible de (iv) se fixe avec sa réponse.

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
4. **Calibrations préalables** à consigner au registre (`registre_analyses.md`), conduites sans consulter les réponses des cœurs DESI ou GAMA :
   - test de dégradation des images SDSS à z = 0,09, pour fixer le seuil en $R_e$ et le bruit de mesure ;
   - étalonnage exploratoire effectué sur le parent SDSS gelé pour les trois contrastes, résumé au § 2 ;
   - recensement des membres et voisins dans la zone commune et, sous réserve d’accès, étalonnage sur les simulations de Córdoba, détaillés ci-dessous ;
   - référence SDSS de (iv) en $D_n4000$ MPA–JHU, inscrite et exécutée le 11 décembre 2026 sous [R-2026-27](registre_analyses.md) : gradient commun vers la BGG, qui fixe l'EMI, et contraste de (iv) avec son erreur type. Elle remplace l'indice en log sSFR, que le $D_n4000$ ne retrouvera pas forcément. Si la réponse retenue est la sSFR CIGALE, sa référence SDSS reste à inscrire ;
   - comparaison des hôtes MAGGIE-L et Lim et al. sur le parent SDSS (§ 4).

**Validation du plan séquentiel à réaliser avant dépôt.** Simuler DR1, DR2 et le relevé final en conservant l’identité des hôtes réobservés. À chaque parution, reconstruire membres, taille, étiquette CG4 et classe d’isolement, puis réajuster les modèles retenus sur les hôtes éligibles. Appliquer les règles proposées de dépense, de redistribution et de futilité à leurs statistiques corrélées. Sous le nul global et sous des configurations où certains effets sont réels, estimer la probabilité de rejeter au moins une hypothèse vraie, avec son incertitude Monte-Carlo, et la comparer au risque familial de 2,5 %. Aux EMI retenus, rapporter la puissance et les probabilités d’arrêt par parution. Documenter comment traiter une information estimée qui diminue entre deux parutions avant de fixer les frontières.

### Contrôle des voisins dans le recouvrement DESI–GAMA

Partir des BGG et des cœurs du parent GAMA, y compris les hôtes ordinaires. Dans l’intersection des masques, imposer la sélection photométrique commune à $r\le19{,}5$ et la couverture intégrale du disque d’isolement. À appartenances GAMA fixées, reconstruire le cœur et son voisinage avec toutes les galaxies éligibles du parent (voisins hors hôte compris), puis avec les seules cibles de ce parent qui disposent d’un spectre utilisable dans DESI. Suivre aussi les BGG ou les cœurs entièrement perdus. Rapporter (a) la fraction des cœurs GAMA dont les quatre membres sont retrouvés, (b) parmi les cœurs retrouvés à l’identique, la fréquence des changements de classe d’isolement dus à un voisin manquant. Ventiler les pertes par séparation angulaire et nombre de passages DESI. Chaque hôte commun constitue une observation appariée. Refaire ensuite les attributions MAGGIE-L sur le parent restreint pour mesurer l’effet supplémentaire de la reconstruction des hôtes.

### Que sélectionne le contraste en trois dimensions ?

Taverna et al. ont sélectionné en espace réel des groupes denses et isolés dans cinq modèles semi-analytiques. Ils distinguent aussi les configurations denses au sein d’un groupe plus vaste et les alignements en projection. Callen et al. ont appliqué le chercheur de CG à un cône DESI simulé complet (`fullMC`), puis au même cône après retrait de membres de paires serrées (`MCfc`). Les CG de `fullMC` sont eux-mêmes sélectionnés en espace des redshifts. Le passage à `MCfc` mesure l’effet des pertes spectroscopiques. La comparaison aux positions réelles mesure l’effet de projection. [Taverna et al. 2022](https://arxiv.org/abs/2201.08358) · [Callen et al., annexe A](https://arxiv.org/html/2612.04297v1#A1)

**Données à obtenir de Córdoba.** Les deux parents simulés, leurs sélections de galaxies et de CG, et les identifiants reliant chaque galaxie aux coordonnées réelles et au halo de la simulation. Les tables CDS annoncées par Callen concernent le catalogue observé. La disponibilité de ce lien pour le cône DESI reste à confirmer. Les catégories 3D de Taverna doivent être identifiées sur ce même cône pour comparer les membres un à un.

1. Refaire sur `fullMC` et `MCfc` la sélection Δm3-o en brillance de surface observée, puis la construction MAGGIE-L et les coupes du § 5. Conserver les identifiants pour suivre les quartets perdus, ceux dont un membre change et les migrations entre classes d’isolement. Les deux bras doivent être reconstruits après les pertes.
2. À distribution de ⟨R_ij⟩ projetée comparable entre CG4 et Control4C, mesurer pour chaque satellite la distance réelle au plus proche des trois autres membres. Rapporter par bras la distribution et la fraction ayant un compagnon du cœur à moins de 60 kpc physiques, puis leur différence avec incertitude par hôte. Distinguer les quartets denses isolés, les cœurs denses dans un hôte plus vaste et les alignements en profondeur, selon des critères 3D documentés. Publier séparément la fraction des quartets dont les quatre membres partagent le même halo. [Motivation du seuil de 60 kpc](../paper/sections/outlook.tex)
3. Pour (ii), confronter l’appartenance interne ou externe de chaque voisin à son halo simulé. Pour (iv), comparer, dans chaque bras, le rang des trois satellites en distance projetée au barycentre reconstruit avec leur rang en distance réelle au barycentre des quatre membres. Pour les cœurs dont la composition change, comparer aussi au barycentre du quartet initial.

Si les deux bras ont des distributions de distances 3D proches dans les simulations, un faible écart morphologique observé contraint surtout la sélection en projection. Si leurs distributions sont distinctes et que cette différence subsiste dans `MCfc`, le même écart renseigne sur la morphologie de satellites dont les voisinages physiques diffèrent. Si seules les deux réalisations en espace des redshifts sont accessibles, rapporter les pertes de membres et réserver l’interprétation en 3D.

## 10. Analyses de sensibilité déclarées (non confirmatoires)

- Seulement les cœurs `COV_FLAG = H`.
- N_élig compté sur les cibles photométriques BGS, avec soustraction statistique du fond.
- Classe d'activité par la sSFR CIGALE (< −10,7, comme Callen et al.) ou par l'EW(Hα).
- (iv) avec l'autre réponse continue (log sSFR CIGALE ou $D_n4000$), avec la classe éteinte en points, et avec l'EW(Hα), qui suit une formation stellaire plus récente que le $D_n4000$.
- Sur le même masque et aux mêmes coupes dans chaque relevé, refaire la construction du § 5 avec les hôtes publiés du § 4. Rapporter les cœurs gagnés ou perdus, la concordance des quatre membres, les changements d’étiquette et les migrations interne/externe, puis l’écart entre les contrastes obtenus avec chaque catalogue d’hôtes. Utiliser les hôtes communs pour estimer l’incertitude de la différence appariée.
- Répéter avec les probabilités d’appartenance MAGGIE-L pour quantifier l’effet des attributions incertaines.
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
- **Mécanisme de (iv).** Modèle conjoint en $\log R_{\rm BGG}$, $\log R_{\rm cen}$ et $\log R_{\rm nn}$ (distance au membre le plus proche), pentes libres par bras ; même contraste parmi les seuls satellites actifs ; séparation des CG4 selon la dominance de la BGG (écart $\Delta m_{12}$).
- **Quartets scindés et gradient (iv).** Estimer à titre descriptif le gradient vers l’isobarycentre dans les quartets de Callen répartis entre plusieurs hôtes. Le § 9 permet d’estimer en simulation la fréquence de tels classements pour un quartet réellement dense.

Deux prolongements possibles portent sur les disques peu visibles dans GAMA et sur la récupération d’un gradient d’activité connu en simulation. [Idées pour le papier IV](idees_papier_IV.md)

## 12. Puissance attendue (indicative)

Les projections ci-dessous correspondent aux réponses et aux EMI binaires initialement proposés pour (i) et (ii). Un changement de réponse exige de les recalculer. Effectifs supposés : 80, 200 et 440 CG4 dans la fenêtre pour DR1, DR2 et le relevé final ; 45, 112 et 250 cœurs « externe seul ». Le premier tour du brainstorm donnait au relevé final ×7 à ×14 le SDSS, soit 330 à 660 CG4 dans la fenêtre : la puissance finale peut s'écarter nettement du tableau dans les deux sens. Puissance cumulée à l'EMI avec la dépense HSD γ = −2 et des poids égaux :

| Test | Effectif pour 80 % (une seule analyse, α/3) | A1 (DR1) | A2 (DR2) | A3 (final) |
|---|---:|---:|---:|---:|
| (i) +5 points | 485 CG4 | 3 % | 19 % | 74 % |
| (ii) +8 points | 224 cœurs | 4 % | 25 % | 84 % |
| (iii) −0,05 | 682 CG4 | 2 % | 12 % | 56 % |
| (iv) 0,074 $D_n4000$ par dex | 755 CG4 (α × 0,1) | 1 % | 8 % | 47 % |

Les lignes (i) à (iii) supposent des poids de 1/3. Avec le poids 0,1 de (iv), leurs puissances finales deviennent 72, 83 et 55 %. L'erreur type de (iv) est extrapolée de R-2026-27 : 0,090 avec 38 CG4 au SDSS, soit 0,062, 0,039 et 0,026 aux trois analyses. Si l'effet vrai vaut la moitié de l'estimation SDSS (0,046), la puissance finale de (iv) n'est que de 14 % ; s'il la vaut entière (0,092), elle est de 74 %. Si la réponse retenue est la sSFR CIGALE, ces chiffres sont à refaire.

A1 sert donc surtout à la futilité et à la calibration. Les tests (iii) et (iv) restent sous-dimensionnés si le relevé final n'apporte que 440 CG4. Ces projections concernent DESI avec les effectifs supposés ci-dessus. Les actualiser avec les comptages aveugles des membres exacts sous MAGGIE-L, avant toute consultation des réponses.

## 13. Décisions à fixer avant dépôt

| Décision | Défaut proposé |
|---|---|
| Lieu et mode d'horodatage | OSF sous embargo et courriel à Gary avec l'empreinte |
| Réponses des tests (i) et (ii) | Choix ouvert entre classe lisse parmi les cas décisifs et score moyen `SFSM`. Fixer population, modèle et EMI avant dépôt (§§ 2, 3 et 7). |
| EMI | +5 points, +8 points, −0,05 |
| Famille de dépense | Hwang–Shih–DeCani, γ = −2 |
| Poids de Holm | 1/3 chacun sans (iv) ; 0,3 / 0,3 / 0,3 / 0,1 avec (iv) |
| Seuils de la classe lisse | 0,8 |
| Versions des catalogues | À relever au téléchargement des tables de groupes |
| Accord avec Córdoba | Relance de Δm3-o pour DR2 et le relevé final. Disponibilité de `fullMC`, `MCfc`, identifiants communs, coordonnées réelles et halos du même cône (§ 9). |
| Test (iv) | **Décidé par Matthieu le 11 décembre 2026, accord de Gary attendu :** confirmatoire, poids initial 0,1. Puissance finale de 47 % à l'EMI, de 14 % si l'effet vaut la moitié de l'estimation SDSS (§ 12). Repli si Gary veut protéger (i)–(iii) : poids 0, test avec l'α recyclé seulement. |
| Réponse de (iv) et EMI | **Décidé le 11 décembre 2026 :** $D_n4000$ continu ; EMI = moitié du gradient commun vers la BGG, mesuré au SDSS dans cette réponse (0,074 par dex, R-2026-27) |
| Mise en œuvre de MAGGIE-L | Figer version, paramètres, convention de masse et règle d’attribution pour DESI et GAMA. Étalonnage SDSS avec Lim, vérifications DESI et GAMA avec les hôtes publiés (§§ 4 et 10). |
| Raccord DESI–GAMA | Figer correspondances de galaxies, photométrie commune, masque de recouvrement et définition des spectres utilisables (§ 9). |
| Analyste et détenteur de la graine de permutation | Matthieu |

## 14. Journal des versions

| Version | Date | Auteur | Changement |
|---|---|---|---|
| v0 | 4 décembre 2026 | Claude | Premier brouillon |
| v0.1 | 7 décembre 2026 | Codex | Références SDSS, choix de la réponse morphologique et de ses unités, validation séquentielle proposée et historique des accès. |
| v0.2 | 10 décembre 2026 | Claude | Reprise de la Table 6 de l'article III (références SDSS transportables), retirée du manuscrit. |
| v0.3 | 11 décembre 2026 | Claude | Test (iv) proposé (gradient d'activité vers l'isobarycentre, d'après R-2026-26), poids 0,1, ouvertures des fibres et puissance ([calcul](../brainstorm/claude_tests/tour5_test_iv_puissance.txt)). Critères du catalogue d'hôtes : le catalogue de Williams, Tinker et al. utilise le $D_n4000$ pour former les groupes ; MAGGIE-L proposé comme hôte principal. |
| v0.4 | 11 décembre 2026 | Codex | CG4 et Control4C dans DESI et GAMA avec MAGGIE-L, catalogues d’hôtes publiés en sensibilité. Décompte GAMA avant attribution des hôtes, étalonnage des pertes de voisins dans le recouvrement et mesure du contraste physique sur les simulations de Córdoba. |
| v0.5 | 11 décembre 2026 | Claude | R-2026-27 exécutée : EMI de (iv) (0,074 en $D_n4000$ par dex) et erreur type, puissance recalculée (47 % au relevé final avec le poids 0,1). Le maintien de (iv) et sa réponse restent à décider ; toute décision sera prise après lecture de R-2026-27. |
| v0.6 | 11 décembre 2026 | Claude | **Décision sur (iv), prise par Matthieu après lecture de R-2026-27, sous réserve de l'accord de Gary.** (iv) reste confirmatoire au poids initial 0,1, avec le $D_n4000$ continu pour réponse et la log sSFR CIGALE en sensibilité. Motifs : le poids 0,1 coûte 1 à 2 points de puissance à (i)–(iii) ; un test non déposé ne pourra plus devenir confirmatoire ; les hôtes MAGGIE-L ne dépendent plus du $D_n4000$ ; le $D_n4000$ a une ouverture physique proche entre SDSS et DESI et une référence SDSS inscrite. Le choix n'a pas été guidé par l'amplitude des indices : le $D_n4000$ donne l'écart le plus faible (rapport à l'écart-type 1,0 contre 1,7 en sSFR). Puissance attendue modeste (47 % à l'EMI, 14 % si l'effet vaut la moitié de l'estimation SDSS). Repli : poids 0. |
