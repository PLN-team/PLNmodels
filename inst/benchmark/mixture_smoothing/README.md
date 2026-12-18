# Parcours de PLNmixture : départs, candidats à chaud, passes jusqu'à stabilité

Première étude le 17/12/2026 (lissage), seconde le 18/12/2026 (départs, passes, nombre de
candidats de fusion, plus bas). Étude du 17/12/2026 (branche `mixture-smoothing`). Builds optimisés (`R CMD build` puis
`R CMD INSTALL -l`, `-O2`), un thread BLAS, un cœur ; `clusters = 1:6`, covariance sphérique,
`Abundance ~ 1 + offset(log(Offset))`, graines 1 à 3 (le kmeans initial est aléatoire).

- `ftol_diag.R <lib> <jeu>` : ajustements initiaux sans lissage, `ftol_out` 1e-3 / 1e-6 / 1e-8.
- `smooth_audit.R <lib> <jeu> <graine> <passes>` : ajustement initial puis passes de lissage
  une à une (borne par k, temps cumulé) ; résultats des trois variantes dans
  `smoothing_passes.rds` (`version` : master, warm, hybrid).
- `end_to_end.R <lib> <jeu> <graine> <étiquette>` : `PLNmixture()` avec ses défauts ;
  résultats dans `end_to_end.rds` (`version` : master, it_smooth_10, it_smooth_5).
- `path_variants.R` : variantes du parcours (départs, relance des seuls modèles modifiés,
  seuil, nombre de candidats de fusion) greffées sur la version de la PR au 17/12 (99cf7cf8) ;
  usage et grilles en tête du script, résultats dans `path_variants.rds`.
- `end_to_end_starts.R <lib> <étiquette> <jeu> <graine> <kmax> <dossier>` : `PLNmixture()`
  avec ses défauts, `clusters = 1:kmax` ; résultats dans `end_to_end_starts.rds` (`version` :
  PR = 99cf7cf8, NEW = deux départs).

## Constats sur master

- Les ajustements initiaux indépendants (kmeans) sont mauvais : le lissage gagne jusqu'à +100
  (barents, k = 2) et +340 (oaks, k = 6). Resserrer `ftol_out` (1e-3 → 1e-6) ne rapporte que
  +20 environ : l'essentiel est un problème d'optimum local, pas de convergence.
- Une passe ne suffit pas (oaks : la troisième passe gagne encore +50 à k = 6).
- Une passe coûte 10 à 15 fois l'ajustement initial : chaque candidat est reconstruit à froid
  (toutes les composantes et Θ repartent de zéro).

## Variantes

- **warm** : candidat = clone profond du modèle ; les deux moitiés d'un split partent des
  paramètres de la composante coupée, la composante fusionnée de la plus grosse des deux.
  3 à 7 fois plus rapide, mais nettement moins bon sur oaks (k = 6 : −190 par rapport à une
  passe de master) : les moitiés restent près de l'optimum du parent.
- **hybrid** (adoptée) : les composantes non touchées et Θ gardent leurs valeurs, les
  composantes nouvelles (moitiés, fusion) repartent de zéro sur leurs membres. Même qualité
  que cinq passes de master, 5 à 9 fois plus vite par passe ; stabilisée en 2 à 5 passes.

## Défauts adoptés

`it_smooth` devient un maximum (5 par défaut) : les passes s'arrêtent dès qu'aucune ne
remplace un modèle. Merges limités aux 30 paires de moyennes les plus proches (sans effet
jusqu'à k = 8).

Bout en bout (`end_to_end.rds`), contre master : bornes et k retenus identiques avec un
maximum de 10 ou de 5 passes ; gains moyens +22 à k = 4 sur barents, +41 à k = 5 et +16 à
k = 6 sur oaks, ≤ 1,5 sur trichoptera ; perte maximale −1,1 (un k, une graine). Le BIC
retient le même k sur les trois graines (oaks : 5, contre 4, 6, 4 sur master ; barents : 4,
contre 5).

| Temps (s, graines 1–3) | master         | maximum 10     | maximum 5      |
|------------------------|----------------|----------------|----------------|
| trichoptera            | 2,7 / 2,7 / 2,7 | 2,6 / 3,9 / 4,3 | 2,8 / 3,4 / 3,4 |
| barents                | 4,9 / 4,9 / 4,8 | 3,6 / 4,3 / 3,4 | 3,7 / 4,8 / 3,6 |
| oaks                   | 16,6 / 15,4 / 16,2 | 35,1 / 26,0 / 26,3 | 20,4 / 15,3 / 16,3 |

Le maximum de 5 garde tout le gain pour un temps voisin de master.

## Seconde étude (18/12/2026) : départs, passes, candidats de fusion

Grilles de `path_variants.R`, 3 graines, `clusters = 1:6` et `1:10`. Les temps de ces grilles
sont pris avec 8 ajustements en parallèle (un thread BLAS chacun) : ils ne valent que pour
comparer les variantes entre elles. Critère : retard sur la meilleure borne connue pour
chaque (jeu, k), sommé sur k.

**Départs.**

- Le kmeans de master porte sur les lignes de la matrice n × n des distances entre lois
  variationnelles : c'est le plus mauvais point de départ. Il donne pourtant, après lissage,
  les meilleurs modèles à grand k sur oaks (k = 7 à 10).
- kmeans sur les positions latentes : bien meilleur départ sur barents et trichoptera.
- Chaîne de splits depuis k = 1 : meilleure jusqu'à k = 6 sur oaks (retard 0), mais piégée
  au-delà (−47 à −130 à k = 7–10).
- Garder le meilleur modèle par case *avant* le lissage ne suffit pas : les modèles de la
  chaîne gagnent au départ et entraînent le lissage vers de moins bons optima.
- Retenu : deux départs (kmeans sur les distances ; kmeans sur les positions latentes puis
  chaîne de splits), lissés indépendamment, meilleur modèle par case *après* le lissage.

**Passes.**

- Les gains viennent aux passes 1 et 2, rarement à la passe 3.
- Des gains de bruit (1e-4) relançaient des passes : la PR en faisait toujours 5 sur oaks.
  Seuil relatif de 1e-4 pour remplacer un modèle.
- Une case n'est source de candidats que si son modèle a changé depuis : la passe de
  vérification devient presque gratuite. Avec les départs retenus, rien n'est perdu ; avec le
  seul kmeans de master, une fois −100 sur oaks (les splits sont aléatoires).
- Il faut alors 2 à 3 passes (vérification comprise) : `it_smooth = 5` reste un garde-fou.

**Candidats de fusion.**

- Avec `clusters = 1:5` (défaut), le plafond de 30 ne joue jamais (au plus 10 paires).
- Jusqu'à k = 10 depuis le kmeans de master : 10 candidats perdent sur trichoptera (−10 à
  −20 à k ≥ 8) et un peu sur barents, pour la moitié du temps ; 30 et 45 ne diffèrent qu'à
  k = 9 et 10. Depuis la chaîne, 5, 10, 20 et 45 donnent presque le même résultat.
- Plafond de 30 conservé.

**Bout en bout** (`end_to_end_starts.rds`, builds optimisés, 4 ajustements en parallèle,
PR et nouvelle version entrelacées). Retard sur la meilleure borne connue (somme sur k,
graines 1/2/3), temps (s) et k retenu par le BIC :

| clusters | jeu | PR (99cf7cf8) | deux départs | temps PR | temps deux départs | k BIC PR → nouveau |
|---|---|---|---|---|---|---|
| 1:6 | trichoptera | 21/21/21 | 1/0/1 | 3,5–4,2 | 3,4–4,4 | 2 → 2 |
| 1:6 | barents | 34/34/34 | 2/0/0 | 4,5–5,7 | 5,1–5,2 | 4 → 5 |
| 1:6 | oaks | 85/85/85 | 0/0/0 | 19–27 | 15,5–16,2 | 5 → 5 |
| 1:10 | trichoptera | 6/34/16 | 0/20/29 | 22–23 | 19–20 | 2 → 2 |
| 1:10 | barents | 52/19/73 | 23/15/38 | 31–37 | 25–35 | 5 → 5 |
| 1:10 | oaks | 23/64/64 | 2/44/44 | 89–104 | 68–86 | 7 → 7 |

Pire écart (nouveau − PR) : −6,4, à un k et une graine.

## Tolérance de la boucle EM du mélange (`ftol_out`, 18/12/2026)

`ftol_out.R <lib> <jeu> <graine> <kmax> <ftol_out> <maxit_out> <dossier>` : `PLNmixture()`
avec ses défauts (version à deux départs) sauf `ftol_out` ∈ {1e-3, 1e-4, 1e-5, 1e-6}, puis
chaque modèle final est poli (`ftol_out = 1e-6`, `maxit_out = 200`) pour mesurer ce qu'il
restait à gagner ; résultats dans `ftol_out.rds`. 8 ajustements en parallèle.

- La tolérance est relative à toute la borne (oaks : |borne| ≈ 36 000, donc 1e-3 ≈ 36 en
  absolu). Avec 1e-3, la boucle s'arrête toujours après 2 itérations, son minimum.
- Ce qui reste à gagner au polissage est faible : 0 sur oaks et trichoptera, 7 à 15 sur
  barents (somme sur k), pour un polissage de 0,1 à 1 s.
- Resserrer `ftol_out` change le chemin du lissage sans l'améliorer : résultats non
  monotones (barents `1:10` à 1e-6 : retard 62 à 128 contre 23 à 46 à 1e-3 ; trichoptera
  `1:6` à 1e-4 : 17 à 22 contre ≤ 1,3), temps à peine changé, k retenu identique sauf une
  graine sur barents.
- Conclusion : garder 1e-3 pendant le parcours. Un polissage final des modèles retenus
  gagnerait quelques unités sur barents pour un coût négligeable.

## Où part le temps, tolérance interne des composantes (18/12/2026)

`phases.R <lib> <kmax> <jeu>` chronomètre chaque phase (oaks, `1:6`, 13,4 s, séquentiel) :
- 83 % du temps dans le C++ des composantes, moins de 15 % de surcoût R ;
- les essais des candidats (une itération EM du mélange par candidat, composantes ajustées
  à convergence) prennent ~70 % : fusions 4,3 s (101 candidats), splits 3,4 s (29, les
  moitiés partant de zéro), chaîne 1,5 s ;
- optimisation complète des candidats retenus 1,2 s ; ajustements initiaux 1,3 s.

Les composantes sont ajustées à `ftol_em = 1e-7` à chaque itération du mélange, essais
compris, alors que la boucle externe s'arrête à 1e-3. `inner_tolerance.R` (résultats dans
`inner_tolerance.rds`, 8 ajustements en parallèle) relâche `ftol_em` pendant les essais
seulement, ou partout, puis polit chaque modèle final (temps du polissage compris) :
- essais à 1e-5 : même qualité (identique à `1:6`, égale ou meilleure à `1:10`), temps
  ×0,67 à ×0,99 ;
- essais à 1e-4 ou 1e-3 : un peu plus rapide, mais pertes à `1:10` (barents, trichoptera) ;
- relâcher partout change le chemin du lissage, sans gain régulier (barents `1:6` meilleur,
  barents `1:10` nettement moins bon).

## Présélection des fusions (18/12/2026) : écartée

Les essais de fusion prennent environ un tiers du temps. Peut-on choisir les paires à
essayer avec un score qui ne demande aucun ajustement ?

- `merge_scores.R` essaie toutes les paires et note, à chaque étape de fusion (416 étapes,
  3 jeux, 3 graines, `1:6` et `1:10`), cinq scores bon marché et la borne d'essai de chaque
  paire (`merge_scores.rds`) : distance entre moyennes (règle actuelle), distance rapportée
  aux variances latentes, distance de Bhattacharyya (diagonale), borne après une étape E sans
  l'une des deux composantes (son poids donné à l'autre), taille de la plus petite.
- Hors ligne, la distance entre moyennes reste le meilleur score seul : la paire gagnante est
  parmi les 5 plus proches dans 70 % des étapes, parmi les 10 dans 81 %. La borne après une
  étape E classe mal (gagnante parmi ses 5 premières dans 55 % des étapes). Combiner les rangs
  de la distance et de cette borne aide un peu (5 paires : perte moyenne par étape 2,5 au lieu
  de 3,7).
- De bout en bout (`merge_preselection.R`, `merge_preselection.rds`), essayer 5 ou 10 paires
  divise le temps par deux avec `1:10`, mais coûte cher en qualité : oaks jusqu'à −300 (le BIC
  passe parfois de 7 à 6 clusters), barents −30 à −75. Avec `1:6`, effets faibles et de signe
  variable.
- Conclusion : règle actuelle conservée (30 paires les plus proches, toutes jusqu'à k = 8).

Retenus dans la PR à la place : essais des candidats avec `ftol_em = 1e-5` (au lieu de
1e-7) et polissage final des modèles retenus (`ftol_out = 1e-6`, jusqu'à 200 itérations).

## Critère du lissage : borne (ELBO) ou ICL ? (18/12/2026)

missSBM classe les candidats et remplace les cases selon l'ICL ; normalblockr classe les
candidats selon l'ICL et remplace selon la déviance ; PLNmixture utilise la borne pour les
deux. `smoothing_criterion.R` compare la borne et l'ICL de PLNmixture comme critère du
lissage (classement des essais, remplacement, meilleur départ par case) sur les trois jeux
(`1:6`, `1:10`, 3 graines) et sur 5 mélanges simulés (`make_sims.R` : paramètres de barents
ajusté à 4 clusters, n = 150, vrai K = 4) ; résultats dans `smoothing_criterion.rds`.

- Lisser selon l'ICL dégrade la borne de 100 à 1 000 (somme sur k), est plus lent, et dégrade
  la sélection par le BIC (trichoptera : 1 cluster ; oaks `1:10` : 6 au lieu de 7). Sur les
  simulations, ARI égal ou moins bon (sim5 : 0,85 contre 0,91).
- L'ICL de PLNmixture (BIC − entropie de la classification − entropie latente gaussienne,
  depuis #71) retient **toujours le plus grand nombre de clusters** : 6 sur 6, 10 sur 10 sur
  les trois jeux, 6 à 8 sur les simulations à K = 4. L'entropie latente (milliers) diminue
  avec k plus vite que la pénalité du BIC ne croît.
- L'ICL classique (BIC − entropie de la classification seule) retient le même k que le BIC
  partout, et K = 4 sur les 5 simulations (ARI 0,91 à 0,95) : les postérieures sont presque
  0/1 (entropie de classification de 0 à 12), d'où la proximité avec le BIC qui avait motivé #71.
- Conclusion : la borne est le bon critère du lissage ; à k fixé elle classe comme le BIC,
  et comme l'ICL classique à l'entropie de classification près.
- Avec l'ICL classique comme critère du lissage (`crit = iclc`, résultats dans
  `smoothing_criterion_classical.rds`, avec ceux de la borne) : mêmes k retenus partout (BIC
  et ICL classique ; K = 4 sur les 5 simulations), temps voisins, bornes égales ou un peu
  moins bonnes (barents `1:10` : retard 35 à 57 contre 15 à 44 ; trichoptera `1:10` : 24 à
  31 contre 0 à 20), ARI égaux ou un peu moins bons (sim2 : 0,93 contre 0,95). Lisser selon
  la borne donne même des ICL classiques égales ou meilleures. La borne reste le critère.
- Décision (18/12/2026) : l'ICL de PLNmixture devient l'ICL classique (BIC − entropie de la
  classification), comme Daudin, Picard et Robin (2008) pour le SBM et missSBM, où l'entropie
  des dyades imputées (autre couche latente) reste dans le critère comme ici celle de la
  couche gaussienne, qui fait partie de la borne.

## Pistes non traitées

- `smoothing = "none"` dans le README, à revoir.
- Au-delà de 6 clusters, le résultat dépend encore de la graine (retards de 20 à 45).
