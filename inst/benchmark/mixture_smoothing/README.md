# Lissage de PLNmixture : candidats à chaud, passes jusqu'à stabilité

Étude du 17/12/2026 (branche `mixture-smoothing`). Builds optimisés (`R CMD build` puis
`R CMD INSTALL -l`, `-O2`), un thread BLAS, un cœur ; `clusters = 1:6`, covariance sphérique,
`Abundance ~ 1 + offset(log(Offset))`, graines 1 à 3 (le kmeans initial est aléatoire).

- `ftol_diag.R <lib> <jeu>` : ajustements initiaux sans lissage, `ftol_out` 1e-3 / 1e-6 / 1e-8.
- `smooth_audit.R <lib> <jeu> <graine> <passes>` : ajustement initial puis passes de lissage
  une à une (borne par k, temps cumulé) ; résultats des trois variantes dans
  `smoothing_passes.rds` (`version` : master, warm, hybrid).
- `end_to_end.R <lib> <jeu> <graine> <étiquette>` : `PLNmixture()` avec ses défauts ;
  résultats dans `end_to_end.rds` (`version` : master, it_smooth_10, it_smooth_5).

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

## Pistes non traitées

- Initialisation : chaîne à chaud le long de k (comme `estimate_chain()` de missSBM) ou
  ward imbriqué, au lieu d'un kmeans indépendant par k.
- `ftol_out = 1e-3` de la boucle du mélange, lâche.
- `smoothing = "none"` dans le README, à revoir.
