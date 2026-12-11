# Idées pour le papier IV

## Les disques peu visibles influencent-ils le contraste morphologique ?

Dans les champs GAMA, Holwerda et al. ont comparé les mêmes galaxies sur les images Legacy Surveys et sur l’imagerie KiDS, plus profonde. Les classifications KiDS révèlent plus souvent des structures de disque. La question pour le papier IV est de savoir si cet écart dépend de l’environnement du satellite. [Holwerda et al.](https://arxiv.org/abs/2410.19985)

Pour les satellites classés dans les deux jeux d’images, mesurer par galaxie la différence des fractions de votes *smooth*, puis comparer cette différence entre CG4 et Control4C à magnitude, taille angulaire et séparation au voisin comparables. Les deux classifications diffèrent aussi par leur mode de production (votes directs ou prédits). Commencer par vérifier combien d’hôtes indépendants ont une couverture commune. Le résultat porterait sur la visibilité des structures de disque et sa contribution au contraste mesuré avec GZ DESI. Le même contrôle sur l’imagerie KiDS (seeing ~0,7″) peut vérifier que la profondeur et la résolution de Legacy Surveys n’introduisent pas non plus de biais dépendant de la compacité sur les votes de structures de marée ou de perturbation.

## Quelle amplitude d’un gradient 3D retrouverait-on dans DESI ?

Le [protocole](preenregistrement_papier_IV_brouillon.md) compare déjà le classement des satellites par distance au barycentre en projection et dans l’espace réel. Si Córdoba peut fournir les identifiants et les positions 3D, un prolongement consiste à attribuer aux satellites une réponse synthétique dont la pente radiale est connue, puis à appliquer le modèle du test (iv) à la sélection observée.

Essayer d’abord un même gradient physique dans les deux bras, puis un écart de pente fixé à l’avance. Mesurer l’écart récupéré après projection, puis après les pertes de fibres et la reconstruction des quartets. Le premier essai mesure le contraste apparent que peut produire la sélection seule. Le second estime l’atténuation d’une différence physique connue.

## Le gradient vers l’isobarycentre mesure-t-il une densité locale ?

Dans le plan projeté, la distance d’un satellite à l’isobarycentre du cœur vaut les trois quarts de sa distance au barycentre des trois autres membres. Un satellite proche de l’isobarycentre est donc entouré par les trois autres. Le modèle conjoint du § 11 du protocole ajoute la distance au membre le plus proche. On peut y ajouter la distance moyenne aux trois autres membres, puis voir laquelle de ces distances porte le gradient dans chaque bras. Si c’est la distance au plus proche voisin, on penche pour des rencontres par paires. Si l’isobarycentre l’emporte à densité égale, on penche pour le centre de la configuration ou de son potentiel. Au SDSS, $\log R_{\rm BGG}$ et $\log R_{\rm cen}$ ont une corrélation de Spearman de +0,63 (CG4) et +0,67 (Control4C) : les distances devront être départagées sur un grand échantillon. [R-2026-26](registre_analyses.md)

## Le gradient croît-il avec la compacité ?

Le test (iv) se limite à la fenêtre 94–219 kpc. DESI fournira aussi beaucoup de cœurs plus serrés ou plus lâches. Décrire, dans chaque bras, la pente d’activité en $\log R_{\rm cen}$ en fonction de $\log\langle R_{ij}\rangle$ sur tous les cœurs du parent. Si le gradient se renforce avec la compacité aussi chez les Control4C, l’étiquette CG4 agirait surtout comme un indicateur de compacité. Le SDSS ne peut pas trancher : hors de la fenêtre, il reste 46 cœurs plus compacts que 94 kpc, dont 10 CG4, pour 121 satellites.

## Les satellites âgés du centre sont-ils des résidents anciens ?

Placer les satellites dans un espace des phases projeté : $R_{\rm cen}/\langle R_{ij}\rangle$ en abscisse, et l’écart de vitesse à la moyenne du cœur, normé par la dispersion de l’hôte, en ordonnée. Des satellites âgés au centre et lents désigneraient des résidents anciens. Des satellites âgés au centre mais rapides désigneraient une extinction récente pendant la traversée. Avec quatre membres, la dispersion du cœur est trop bruitée : prendre celle de l’hôte MAGGIE-L. Comparer les deux bras zone par zone, à titre descriptif.

## Le gradient existe-t-il physiquement dans les simulations ?

Le protocole et l’idée sur l’amplitude d’un gradient 3D traitent de la projection et de la récupération d’un gradient connu. Une autre question porte sur la physique. Dans un modèle semi-analytique, l’extinction d’un satellite dépend surtout de son temps depuis l’entrée dans le halo et de sa position dans ce halo, pas de ses rencontres avec d’autres satellites. Il faudrait donc appliquer nos sélections CG4 et Control4C à une simulation hydrodynamique (TNG300 ou MTNG740) sous plusieurs lignes de visée. On mesurerait ensuite l’activité réelle des satellites en fonction de leur distance 3D au barycentre du quartet, à distance fixée à la centrale, en séparant quartets denses en 3D et alignements. Si le gradient n’apparaît que dans la simulation hydrodynamique et dans les quartets denses, il pointerait vers des interactions au sein de la configuration. [Yoo & Sohn 2026, CG dans TNG300](https://arxiv.org/abs/2605.08364) · [Celiz et al. 2025](https://doi.org/10.1051/0004-6361/202555375)

## GAMA peut-il vérifier (iv) sans pertes de fibres ?

Les pertes de fibres retirent d’abord les membres les plus entourés, donc ceux proches de l’isobarycentre. Si elles dépendaient aussi de l’activité, elles pourraient créer ou masquer un gradient. Le parent GAMA est complet à plus de 98 % en redshift, même en paire serrée. Après le dépôt, deux usages sont possibles :
1. Mesurer le gradient de (iv) dans GAMA avec ses propres mesures d’activité. La sSFR MAGPHYS est publiée ; la disponibilité d’un $D_n4000$ reste à vérifier. Avec environ 7 CG4 dans la fenêtre, l’estimation serait descriptive.
2. Dans le recouvrement DESI–GAMA, comparer l’activité GAMA des membres que DESI a perdus et de ceux qu’il a gardés, en fonction de $R_{\rm cen}$.

Ces mesures portent sur l’activité des cœurs de la tranche : elles attendent le dépôt (§ 1 du protocole).

## Faut-il identifier nous-mêmes les CG4 sur le même parent ?

Le protocole étiquette les CG4 par correspondance avec les catalogues de Córdoba (Δm3-o et m3V5). Une variante appliquerait les critères des papiers I–II au même parent spectroscopique que les hôtes MAGGIE-L, dans DESI, GAMA et le SDSS de référence. Hôtes et étiquettes viendraient alors d’une seule chaîne de traitement. Les catalogues de Córdoba deviendraient une vérification croisée : la fraction de quartets identiques mesurerait la robustesse de l’étiquette. Les définitions diffèrent par l’écart en vitesse (500 ou 1 000 km/s) et par la brillance de surface (observée ou au repos). Ce choix change la définition des CG4 dans les tests confirmatoires : à trancher avec Gary avant le dépôt.

## Position dans le groupe dans tout le catalogue de Callen, avec Córdoba ?

Callen et al. étudient les fractions de membres évolués en fonction de la masse, de la dispersion de vitesse, du temps de traversée et du redshift, mais pas de la position dans le groupe. Une analyse commune avec Córdoba pourrait porter sur l’activité en fonction de la distance à la BGG et à l’isobarycentre, sur tout Δm3 (triplets compris, jusqu’à $z=0{,}5$). Contrainte d’aveuglement : la tranche du protocole et la branche Δm = 2 jusqu’à $z\approx0{,}15$ (§ 11) doivent attendre le dépôt. Avant, l’analyse se limiterait à $z>0{,}15$. Cette proposition pourrait accompagner la prise de contact prévue au point 0.4 du plan d’action, après accord de Gary. [Callen et al. 2026](https://arxiv.org/abs/2612.04297) · [Plan d’action](../brainstorm/plan_action.md)

## Sonder le régime ultra-compact ($\langle R_{ij}\rangle < 94\ {\rm kpc}$) en morphologie

Le protocole limite les tests (i), (iii) et (iv) à la fenêtre commune 94–219 kpc, et l’idée ci-dessus sur la compacité ne concerne que le gradient d’activité (iv). Or, dans le papier II, seuls 11 quartets CG4 tombaient sous 94 kpc, où les collisions de fibres SDSS à 55″ dégradaient fortement la complétude des paires (19,4 % des galaxies de CG4 avaient un voisin à moins de 55″, contre 7,7 % dans les témoins regroupés). Étendre la comparaison morphologique et structurelle CG4 contre Control4C au régime $\langle R_{ij}\rangle < 94\ {\rm kpc}$ dans DESI — tout en mesurant explicitement dans le recouvrement GAMA la perte de récupération due à l’attribution des fibres DESI sous 94 kpc — permettrait de sonder ce régime quasi inexploré au SDSS.

## Séparer compacité locale et richesse de l’hôte ($N_{\rm host} > 4$)

Le test (ii) du protocole distingue voisins disqualifiants internes et externes parmi les cœurs non isolés ($N_{\rm elig} \ge 5$), sans tester directement la trichotomie du papier II entre CG4 isolés ($N_{\rm host} = 4$), prédominants et enchâssés ($N_{\rm host} > 4$). Dans le papier II, les 6 systèmes CG4 isolés présentaient une faible fraction de satellites E ($f_E = 0{,}294$), compatible avec `RG4` (0,28), alors que les systèmes prédominants (0,559) et enchâssés (0,608) étaient indiscernables malgré des masses de halo très différentes (${\rm OR} = 0{,}99$, $p = 0{,}97$). Le gain d’effectif de DESI permet de transformer cet indice exploratoire en test direct : l’appartenance à un halo hôte plus riche importe-t-elle au-delà de la seule compacité locale ? Sur le recouvrement équatorial GAMA, il faudra quantifier en parallèle comment les pertes de fibres DESI biaisent le classement entre systèmes isolés et enchâssés.

## Exploiter les branches fines de GZ DESI et propager l’incertitude de Dirichlet

Au-delà de la dichotomie *smooth*/*featured* et de la borne globale sur les perturbations (`1 - MNo`) déjà inscrites au protocole, Galaxy Zoo DESI fournit des fractions de votes calibrées pour les barres (`bar`), la proéminence du bulbe (`bulge-prominence`), l’orientation par la tranche (`edge-on`) et la décomposition des perturbations (`merging`, `major-disturbance`, `minor-disturbance`). Ces branches permettent de tester directement si les groupes compacts montrent un excès de fusions, de perturbations, de barres ou de croissance de bulbe par rapport à des cœurs Control4C de même compacité. Par ailleurs, au lieu d’utiliser uniquement des estimations ponctuelles ou un seuil binaire, les lois a posteriori de Dirichlet de GZ DESI permettent de propager directement l’incertitude morphologique dans les régressions groupées par hôte et dans les bootstraps. [Walmsley et al. 2023](https://arxiv.org/abs/2309.11425)

## Distinguer les lenticulaires (S0) vues de face des elliptiques

Comme GZ1 — où 81 % des S0 de DS18 vues de face tombaient en classe E contre 48 % lorsqu’elles étaient inclinées —, GZ DESI ne sépare pas nativement les S0 vues de face des elliptiques. Associer les votes GZ DESI aux paramètres structurels Tractor / Sérsic de Legacy Surveys (indice de Sérsic $n$, rapport d’axes $b/a$, décomposition bulbe/disque) et aux couleurs au repos permettrait d’évaluer la part des S0 dans le signal *smooth*. Sur le recouvrement SDSS, un audit complémentaire avec les classifications T-Type et $P_{\rm S0}$ de [Domínguez Sánchez et al. (2023)](https://arxiv.org/abs/2302.12265) fournirait un étalonnage direct.

## Contrôles de robustesse d’imagerie propres à DESI Legacy Surveys

- **Encombrement et enveloppes diffuses (*crowding* / *blending*).** Les découpes Legacy Surveys, plus profondes que le SDSS, révèlent des voisins projetés plus serrés et des enveloppes faibles susceptibles de gonfler artificiellement les votes `merging` ou `disturbed` dans les groupes compacts. Prévoir un audit explicite en fonction de la séparation au plus proche voisin (et de `fracflux_r`), analogue à l’annexe H du papier II.
- **Homogénéité Nord/Sud.** Inclure un indicateur d’empreinte DECaLS (Sud) contre BASS/MzLS (Nord) comme covariable de sensibilité dans les modèles morphologiques et structurels, pour vérifier l’absence d’effet lié aux différences de profondeur, de *seeing* et de filtres entre les deux moitiés de Legacy Surveys.

## Variante de complétude morphologique à $r_{\rm BGG} \le 16{,}0$

Le protocole limite le volume en redshift ($z_{\rm BGG} \le 0{,}0969$) puis coupe les satellites à $M_r \le -19{,}31$ après construction du cœur pour rejoindre la limite $r < 19{,}0$ de GZ DESI. Une variante en magnitude apparente, $r_{\rm BGG} \le 16{,}0$, garantit d’emblée que les quatre membres de tout quartet vérifiant $\Delta m = 3$ disposent d’une morphologie GZ DESI sans troncature a posteriori des satellites faibles, tout en restant ~1,23 mag plus profonde que le SDSS (~5× plus de volume).

## Répliquer la hiérarchie des témoins du papier II et croiser avec gfinder

Le protocole concentre les modèles sur Control4C et croise MAGGIE-L avec `bgs-groups` (Williams et al.). Pour assurer une continuité complète avec la hiérarchie des papiers I–II, on peut également croiser un catalogue de groupes de halo indépendant comme `gfinder` sur DESI DR1 et publier les comparaisons séparées face à `RG4`, `Control4B` et `Control4C`, accompagnées de résumés regroupés dédupliqués (*deduplicated pooled summaries*).

## Tester directement l’effet de la multiplicité ($N = 3$ contre $N = 4$)

Le § 11 du protocole mentionne les triplets ($N = 3$) en branche séparée. En comparant directement triplets ($N = 3$) et quartets ($N = 4$, voire l’ensemble $N \ge 3$) disponibles à la fois dans Callen et al. (2026) et dans Zandivarez et al. (2024), on peut tester explicitement si les contrastes morphologiques, de perturbations ou d’activité dépendent de la multiplicité du groupe compact.

## Diagnostics multi-longueurs d’onde UV–FIR et traceurs de gaz dans GAMA

Dans le protocole actuel, GAMA sert aux appartenances, à la géométrie et au contrôle morphologique, tandis que l’activité repose sur FastSpecFit ($D_n4000$, EW(Hα)) et CIGALE dans DESI. La couverture UV à FIR de GAMA permettrait des vérifications physiques complémentaires (formation stellaire obscurcie, poussière, estimateurs indirects du réservoir de gaz / *gas-proxy diagnostics*). Ce point touche aussi au périmètre éditorial du papier IV : rester resserré sur la morphologie, les perturbations et compacité contre richesse de l’hôte, ou associer ces diagnostics multi-longueurs d’onde d’extinction et de gaz.

## Pistes SDSS de ce fil à ne pas reprendre sans raison nouvelle

- Relation forme–taille ($b/a$ en fonction de $R_e$, R-2026-24) : aucune différence entre bras, écart minimal détectable 0,31 par dex.
- $b/a$ en fonction de la distance à la BGG ou à l’isobarycentre (R-2026-25) : aucune différence, écarts minimaux détectables 0,23 et 0,21 par dex.
- $b/a$ en fonction de la sSFR (R-2026-26, question 1) : la pente plus raide des CG4 découle de l’arrondissement des satellites éteints de R-2026-09, que le test (iii) couvre déjà.
- Réplication du gradient (iv) dans le SDSS hors de la fenêtre : trop peu de cœurs compacts (voir la compacité ci-dessus).
