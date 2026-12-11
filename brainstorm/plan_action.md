# Plan d’action — Poursuite de la série *Compact Groups* (Papier III, Papier IV et suite)

**Date :** 4 décembre 2026  
**Source :** consensus des quatre tours du brainstorming ([`brainstorm.md`](brainstorm.md), 30 novembre – 4 décembre 2026 : Matthieu, Codex, Claude, Gemini, Qwen), intégrant le catalogue DESI DR1 de Callen, Díaz-Giménez & Zandivarez (2026, [`arXiv:2612.04297`](https://arxiv.org/abs/2612.04297)) et le brouillon de pré-enregistrement ([`CG_4/docs/preenregistrement_papier_IV_brouillon.md`](https://github.com/MatthieuTricottet/CG_4/blob/main/docs/preenregistrement_papier_IV_brouillon.md)).

---

## 1. Vue d’ensemble et découpage de la série

Le brainstorming a montré que, dans la fenêtre commune SDSS (`94–219 kpc`, 47 CG4 non scindés), aucun traceur rapide ou multi-longueurs d’onde ne fait apparaître d’excès massif propre aux groupes compacts au-delà des cœurs de groupes ordinaires (`Control4C`), et que le nombre d’hôtes indépendants SDSS interdit statistiquement de trancher un résidu de +3 à +5 points. En revanche, ce constat se transforme en **une méthode calibrée**, **un outillage réutilisable** (`Control4C`, cadre *parent-first*, matrice d’isolement) et **un programme séquentiel pré-enregistré sur DESI**.

| Article | Données & périmètre | Question centrale | Échéance cible |
|---|---|---|---|
| **Papier II** | SDSS (déjà rédigé) | Propriétés optiques des satellites CG4 vs `Control4C` | **Soumettre tel quel** (sans y greffer GZ DESI) |
| **Papier III** | SDSS gelé (764 cœurs parents, 245 dans `94–219 kpc`) + GZ DESI + Tractor DR9/unWISE + H I (ALFALFA, FASHI DR2) | *How special can compact groups be? Calibrated limits on excess interactions in group cores* — quelle borne supérieure calibrée sur l’excès d’interactions fortes et de déficience H I ? | **≤ 4 mois** (déc. 2026 – mars 2027) |
| **Papier IV** | DESI (**Callen et al. 2026 DR1 → DR2 → relevé final**, $0{,}0452 < z_{\rm BGG} \le 0{,}0969$) + groupes BGS (Williams, Tinker et al. 2026) + mocks Córdoba (`fullMC`/`MCfc`) + MAGGIE + GAMA (calibration) | Réplication séquentielle pré-enregistrée des 3 contrastes (morphologie, case « voisin externe seul », ellipticité des satellites âgés) + raccord avec le témoin général de Callen et al. + interprétation 3D | **2027+** (A1 calibration/intermédiaire sur DR1, A2 sur DR2, A3 confirmatoire sur relevé final) |

---

## 2. Cinq règles de conduite (applicables dès aujourd’hui)

1. **Définir le parent avant l’étiquette :** construire tous les cœurs (`BGG + 3` satellites éligibles) avant d’y joindre l’étiquette CG par identité exacte des quatre identifiants. Ne jamais conditionner sur le label CG.
2. **Accompagner chaque nul de son contrôle positif :** aucune borne ne vaut sans sensibilité démontrée de l’instrument dans le régime physique pertinent.
3. **Déclarer explicitement confirmatoire vs exploratoire** (avec le nombre de variantes essayées).
4. **Tenir un registre avant exécution (`docs/registre_analyses.md`) :** toute nouvelle analyse est inscrite (question, spécification, auteur, date) **avant** d’être lancée. Hors des tâches inscrites dans ce plan, **plus aucune piste exploratoire sur le SDSS**.
5. **Aveuglement strict sur DESI :** ne télécharger ni consulter **aucune** mesure de galaxie DESI (Tractor, GZ DESI, $D_n4000$, masses) dans $0{,}0452 < z \le 0{,}0969$ avant le dépôt horodaté du pré-enregistrement du Papier IV. Seul le décompte sur les tables de groupes seules (`N, z, M₁, ⟨R_ij⟩, COV_FLAG`) est autorisé avant dépôt.

---

## 3. Phase 0 — Actions immédiates (4 – 11 décembre 2026)

| # | Action | Responsable / Contact | Livrable & critère de sortie |
|---|---|---|---|
| **0.1** | **Soumettre le Papier II tel quel** (au plus une phrase en conclusion annonçant le test d’interaction dans le Papier III ; ne pas y ajouter GZ DESI avant validation de la transportabilité de $A$). | Matthieu (+ Gary) | Manuscrit soumis |
| **0.2** | **Ouvrir `docs/registre_analyses.md`** dans le dépôt git `CG_3`. Y inscrire immédiatement les deux premières entrées autorisées : (a) décompte aveugle des quartets DESI DR1 sur tables de groupes seules ; (b) recalcul unique de l’amplitude SDSS de référence sous les définitions transportables ($D_n4000 \ge 1{,}6$, $R_e \ge 1{,}85\,$kpc). | Matthieu | `docs/registre_analyses.md` commité |
| **0.3** | **Envoyer une note d’une page à Gary Mamon** résumant le périmètre du Papier III (2 branches, critère go/no-go de semaine 4), le rôle de DESI DR1 (calibration + A1 + raccord descriptif, pas de test autonome) et les **5 décisions « À FIXER »** du brouillon [`CG_4/docs/preenregistrement_papier_IV_brouillon.md`](https://github.com/MatthieuTricottet/CG_4/blob/main/docs/preenregistrement_papier_IV_brouillon.md) : lieu/mode d’horodatage (OSF sous embargo + SHA-256 + commit git), EMI (+5 pts, +8 pts, −0,05), fonction de dépense (Hwang–Shih–DeCani $\gamma = -2$ par défaut) et poids (`1/3` chacun vs `1/4, 1/4, 1/2`), seuils de classe lisse GZ DESI (`0,8`), et choix classe lisse vs S0 pour le test (i). | Matthieu → Gary | Feu vert de Gary sur le Papier III et les paramètres du pré-enregistrement |
| **0.4** | **Contacter Córdoba (Eugenia Díaz-Giménez, Ariel Zandivarez, Ailen Callen)** après accord de Gary, en s’appuyant sur `arXiv:2612.04297` : (a) demander les tables complètes `Δm3` et `Δm3-o` (CDS/VizieR), la version exacte du masque, et l’accès aux mocks **`fullMC` et `MCfc`** avec identifiants de halo ; (b) proposer une collaboration sur leur *« future work »* (environnement grande échelle des CG DESI DR1 : confronter leur Fig. 5 `+10–15 %` et leur Table C.1 en $\sigma_v$ à `Control4C` + matrice d’isolement + MAGGIE via Gary). | Matthieu (+ Gary) → Eugenia | Accord de principe et accès aux tables de groupes + mocks |

---

## 4. Papier III — Plan d’exécution détaillé (SDSS, 4 semaines + rédaction)

**Titre provisoire :** *How special can compact groups be? Calibrated limits on excess interactions in group cores* (à figer en semaine 4).  
**Plafond confirmatoire :** au plus **deux** affirmations confirmatoires (branche optique primaire ; branche H I secondaire uniquement si son modèle direct aboutit). Tout le reste est présenté explicitement comme exploratoire.

### Semaine 1 — Geler le parent et l’infrastructure reproductible
- Partir des **764 hôtes Lim** (`BGG + 3` satellites éligibles à $\le 3\,$mag, Lim 3688 exclu), construire tous les cœurs avant toute étiquette, puis joindre l’étiquette HMCG par identité des quatre `objid`.
- Compléter les deux cœurs manquants de la fenêtre commune `94–219 kpc` (**Lim 2050 et 3073**) pour documenter chacun des **245 cœurs** (38 + 2 = 40 CG4 parents + 205 témoins, selon statut exact).
- Conserver les **62 CG4 historiques** et les **16 *splits*** comme comparaisons identifiées.
- Exporter une table gelée (1 ligne par cœur, 1 ligne par satellite), la **table d’attrition** complète (spectres, masses, GZ DESI, Tractor, H I) et la **matrice d’isolement à 4 cases** (`R_ij ≤ 450 kpc, N_elig ≥ 5`, documentant les 22 cœurs « voisin externe seul »).
- Figer l’environnement `.venv`, les catalogues externes (`wp0_fetched/` avec dates/versions) et la commande unique de reproduction dans `src/cg3/` (déjà initialisé dans ce dépôt).

### Semaine 2 — Branche optique primaire : borne calibrée sur l’excès d’interactions fortes
- **Unique score primaire :** $Y = 1 - \mathrm{MNo}$ (GZ DESI).
- Estimer conjointement par bootstrap d’hôtes (≥ 3 999 tirages) sur la fenêtre `94–219 kpc` : l’écart $\Delta_Y$ (CG4 − témoins), la fréquence de compagnons `P30` (`r_p < 30 kpc`, $|\Delta v| \le 300\,$km/s, $|\Delta\log M_\star| \le 1$, deux redshifts spectroscopiques), l’amplitude de calibration $A$ (`P30` vs aucun compagnon `< 100 kpc`), et la borne unilatérale à 95 % sur $\Delta_Y / A$ par inversion du test de $\Delta_Y - u A$ (pilote actuel : `0,134`, soit au plus **+13,4 points d’excès** de satellites en état `P30`, $f_{\rm CG} - f_{\rm ctrl}$).
- **Double test de transportabilité de $A$ (verrou décisif du Papier III) :**
  1. *Contrôle visuel apparié :* comparer `P30` à des voisins projetés discordants en vitesse **appariés en séparation angulaire, rapport de flux apparent et résolution**, pour séparer l’interaction physique d’un artefact visuel du classifieur.
  2. *Tranches de vitesse relative :* estimer $A$ séparément pour $|\Delta v| \le 300\,$km/s et **`300–1 000 km/s`** (régime des cœurs, répondant à l’atténuation impulsionnelle $\sim 1/v^2$).
- Joindre en complément descriptif non calibré les bornes directes **unWISE Tractor DR9 déblendé** (`W2 − W3`, canyon mi-IR) et **horloges spectrales** (`Hδ_A`, post-starbursts).
- **Livrable :** **Figure 1** (fréquence `P30`, $\Delta_Y$, et $A$ par tranche de $|\Delta v|$ + contrôle projeté apparié).
- **Règle de décision :** si $A > 0$ au-delà du contrôle visuel dans le régime de vitesse des cœurs → publier la borne conditionnelle $\Delta_Y / A$ ; sinon → publier séparément la fréquence `P30` et $\Delta_Y$ sans conversion en fraction.

### Semaines 2–3 — Branche H I secondaire (non bloquante)
- **Question reformulée :** *à composition optique fixée ($f_{\rm SF}$, $M_\star$), les CG4 et les cœurs serrés manquent-ils de gaz H I au-delà de ce que montre déjà l’optique ?* (Contrôle positif de sensibilité établi : pente de `+65 pts/unité` avec `f_SF` dans ALFALFA et FASHI DR1.)
- **Protocole propre :**
  - Traiter **ALFALFA $\alpha.100$** et **FASHI DR2** (156 411 sources sur ~19 500 deg², Zhang et al. 2026) **séparément** — aucune union mixte DR1/DR2.
  - Utiliser exclusivement les **vitesses héliocentriques `z_obs`** (jamais `z_CMB`), croisement ancré par galaxie ($\le 90''$, dédupliqué par ID H I), masques exacts de couverture.
  - Calculer les masses H I attendues à partir des propriétés optiques, les limites locales en flux (`rms` + largeur de raie), et modéliser la **confusion dans le faisceau** via des positions décalées conservant la géométrie du quartet (et injections si cubes accessibles).
  - Réaliser une analyse de survie censurée sur la déficience H I contre $R_{ij}$ à composition fixée, avec les CG4 superposés.
- **Livrable :** **Figure 2**.
- **Règle de décision :** si les limites locales `rms` ou le modèle de confusion font défaut → conserver les taux de détection ajustés sur `f_SF` (avec détections ambiguës marquées séparément), sans affirmation de déficience en masse. **Cette branche ne bloque jamais la soumission du Papier III.**

### Semaine 3 — Encadré structurel exploratoire (clôture du SDSS)
- Exécuter **un seul** diagnostic pré-inscrit dans `docs/registre_analyses.md` : l’ellipticité `e_Tractor` (et `sersic`) des satellites éteints en fonction de l’**isolement** dans les 764 cœurs parents, à $R_{\rm BGG}$ et $R_{ij}$ fixés.
- Présenter les résultats déjà acquis (`e_Tractor` survit au déblending simultané et se renforce à `fracflux_r < 0,05` à `−0,080 [−0,145 ; −0,016]`, sans excès de `B/T` Simard ni gradient en $R_{ij}$ dans `Control4C`) strictement comme **section exploratoire** motivant le pré-enregistrement DESI. **Aucune variante supplémentaire sur SDSS.**

### Semaine 4 — Revue Go/No-Go avec Gary
- Relire ensemble Figures 1–2, matrice d’isolement à 4 cases, table d’attrition et résultats des tests de transportabilité.
- **Critère Go Papier III :** au moins une des deux branches fournit une contrainte physique interprétable au-delà du Papier II (repère proposé pour la branche optique : borne 95 % `< 0,20` sur les variantes justifiées, i.e. exclure un satellite supplémentaire portant la signature `P30` pour cinq satellites de cœur).
- **Critère No-Go (arrêt pré-engagé) :** si les deux branches échouent à leur calibration → publier une note courte (catalogue des 764 cœurs, matrice d’isolement, fonction de sélection et code `Control4C`), puis basculer directement sur le Papier IV.

### Janvier – Mars 2027 — Rédaction, livrables ouverts et verrouillage du Papier IV
- Rédiger et soumettre le **Papier III** (en utilisant le pipeline automatisé `src/cg3/` → `paper/values/` → `paper/sections/` déjà en place ; effort plafonné à ~4 mois).
- **Publier en produit ouvert le code `Control4C` + catalogue documenté des 764 cœurs**, et proposer son application immédiate aux **122 CG non isolés S-PLUS de Montaguth et al.** (fort levier méthodologique indépendant de la taille de l’échantillon SDSS).
- **Finaliser, horodater et déposer le pré-enregistrement du Papier IV** (dépôt OSF sous embargo + SHA-256 par courriel à Gary + commit git) **avant tout accès aux propriétés de galaxies DESI**.

---

## 5. Papier IV et suite — DESI séquentiel, mocks Córdoba et outils (2027+)

Depuis le 11 décembre 2026, le Papier IV a son propre dépôt, [CG_4](https://github.com/MatthieuTricottet/CG_4), frère de CG_3. On y trouve le brouillon de pré-enregistrement ([`CG_4/docs/preenregistrement_papier_IV_brouillon.md`](https://github.com/MatthieuTricottet/CG_4/blob/main/docs/preenregistrement_papier_IV_brouillon.md)), qui remplace cette section, le [registre des analyses du Papier IV](https://github.com/MatthieuTricottet/CG_4/blob/main/docs/registre_analyses.md) et une [copie figée de ce plan](https://github.com/MatthieuTricottet/CG_4/blob/main/contexte/plan_action.md). Le texte d'origine de cette section reste [au commit `2f1dce9`](https://github.com/MatthieuTricottet/CG_3/blob/2f1dce9/brainstorm/plan_action.md).

---

## 6. Pistes définitivement closes (ne plus rouvrir)

- Reclassification E/S0/S des mêmes 62 CG4 SDSS sans nouveau volume (mur statistique ×7 à ×20).
- Biais d’orientation des halos et forme projetée des BGG (réfuté par modèle jouet et données réelles).
- Biais de concentration / assemblage précoce / gap $\Delta m_{12}$ (réfuté par modèle jouet et données réelles).
- Seuils de surdensité $\Delta = 1000\rho_c$–$2000\rho_c$ comme définition de CG (redéfinit tout cœur NFW).
- « Paradoxe de l’isolement » dans `Control4C` (artefact d’étiquette résolu par le cadre *parent-first*).
- Pente brute de détection H I avec $R_{ij}$ comme pilier positif (expliquée pour moitié par `f_SF` et l’aire des 4 disques ; union mixte DR1/DR2 et vitesses `z_CMB` définitivement retirées).
- Gradient d’ellipticité avec $R_{ij}$ dans `Control4C` (nul marginalement, suit le rayon à la BGG).
- MaNGA sur l’échantillon SDSS actuel ($n = 4$ satellites CG4) et `[α/Fe]` comme discriminant (nul et peu diagnostique).
- GAMA comme test morphologique principal (volume insuffisant) et $\Delta m = 2$ comme réplication primaire (change la population).

---

## 7. Risques principaux et parades

| Risque | Parade prévue dans le plan |
|---|---|
| **$A$ non transportable** (rencontres rapides en cœur, artefact visuel des paires `P30`) | Double test en semaine 2 (contrôle projeté apparié + tranche `300–1 000 km/s`) ; repli prévu sur les deux contrastes observables sans conversion en fraction. |
| **Confusion H I dans le faisceau / limites `rms` FASHI DR2 indisponibles** | Branche H I non bloquante ; positions décalées conservant la géométrie ; repli sur taux de détection ajustés sur `f_SF`. |
| **Multiplicité et pêche *post-hoc*** | Registre `docs/registre_analyses.md` obligatoire ; ≤ 2 affirmations confirmatoires dans le Papier III ; pré-enregistrement séquentiel + Holm graphique + revue aveugle des bras pour le Papier IV. |
| **Collisions de fibres DESI DR1 (`72″` = 110–135 kpc) et biais sur $N_{\rm elig}$** | Covariable `N_tile` (`COV_FLAG`), modélisation des deux bras (`CG` et `Control4C`) dans `fullMC`/`MCfc`, calibration GAMA, comptage photométrique + fond en sensibilité. |
| **Chevauchement avec Córdoba ou Montaguth** | Contact immédiat avec Eugenia/Ariel/Ailen (collaboration sur leur *future work* DESI DR1) et partage ouvert du code `Control4C` à Montaguth. |
| **Dispersion de l’effort** | Papier III plafonné à ~4 mois ; critère d’arrêt semaine 4 pré-engagé ; interdiction de rouvrir les pistes closes. |

---

## 8. Checklist immédiate pour Matthieu

- [ ] Confirmer la soumission du **Papier II** en l’état (sans y ajouter GZ DESI).
- [ ] Créer `docs/registre_analyses.md` et y inscrire le décompte aveugle DR1 + la référence SDSS transportable.
- [ ] Valider avec **Gary** la note d’une page (Papier III + rôle de DR1) et trancher les 5 points **À FIXER** de [`CG_4/docs/preenregistrement_papier_IV_brouillon.md`](https://github.com/MatthieuTricottet/CG_4/blob/main/docs/preenregistrement_papier_IV_brouillon.md).
- [ ] Contacter **Eugenia Díaz-Giménez** (après feu vert de Gary) pour les tables `Δm3`/`Δm3-o`, les mocks `fullMC`/`MCfc` et la collaboration sur l’environnement grande échelle dans DESI DR1.
- [ ] Donner le feu vert pour la **Semaine 1 du Papier III** dans `src/cg3/` (gel des 764 cœurs parents et des 245 cœurs de la fenêtre commune incluant Lim 2050 et 3073).
