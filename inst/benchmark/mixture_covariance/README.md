# Structure de covariance de PLNmixture (décembre 2026)

Pourquoi PLNmixture choisit-il trop de groupes sur oaks (3 arbres) et sur iris (exp + arrondi) ?
Le parcours n'est pas en cause : partir de la vraie partition donne la même borne que le parcours.
Le problème vient de la covariance sphérique par défaut et, sur iris, des offsets TSS.

Chaque script prend en argument une bibliothèque où PLNmodels a été installé avec
`R CMD INSTALL --preclean` (build optimisé). Il tourne sur 4 cœurs, avec un thread BLAS.

## Diagnostic

- `study1.R`, `study2.R` : iris.
  - Les offsets TSS (corrélés à 0,88 avec Sepal.Length) effacent la taille des fleurs.
  - Avec les covariances sphérique et diagonale, le BIC choisit 4 à 6 groupes, comme mclust avec EII, VII et VVI.
  - Avec la covariance pleine, il choisit 2 groupes, comme mclust avec VVV et VEV sur iris brut : c'est un résultat connu.
- `oaks1.R`, `oaks2.R` : oaks.
  - Avec la diagonale, le BIC et l'ICL choisissent 3 groupes et l'ARI vaut 1. La sphérique en choisit 6.
  - La covariable partagée `distTOground` n'a pas d'effet.
  - Les variances latentes des espèces vont de 0,2 à 17.
- `default_cov.R` : passer à la diagonale par composante par défaut.
  - Rejeté : elle sous-estime k sur les simulations, car elle coûte 2p paramètres par groupe.

## Covariances liées (branche mixture-shared-covariance)

Les valeurs `*_shared` imposent Σ_k = D, les valeurs `*_proportional` imposent Σ_k = λ_k D.

- `shared_cov.R` : premier benchmark des covariances communes.
- `polish.R` : tolérance du polissage final.
  - Sans polissage, le BIC des modèles liés est faux de 7 à 36 points.
  - La tolérance de 1e-6 est gardée ; elle coûte 2 à 5 s.
  - La dérive des espèces rares (variance qui s'effondre, moyenne vers −∞) pousse le polissage jusqu'à son plafond de 200 itérations.
- `path_tol.R` : resserrer `ftol_out` le long du parcours pour les modèles liés.
  - Aucun gain régulier ; le temps augmente de 30 à 50 %.
- `default_bench.R` : choix du défaut.
  - 6 structures.
  - 5 jeux réels.
  - 12 simulations à 4 groupes, tirées de 4 modèles ajustés sur barents (sphérique, diagonal, diagonal commun, diagonal proportionnel).
  - Résultat : `diagonal_proportional` a le meilleur ARI moyen au k choisi par le BIC (0,907, contre 0,870 pour la sphérique). Elle est la meilleure ou à égalité avec la meilleure quel que soit le modèle générateur. Le BIC la préfère sur oaks, barents et trichoptera. Elle coûte environ 1,4 fois le temps de la sphérique.
  - La covariance pleine commune choisit k = 1 dès que p est grand : à un seul groupe, la matrice commune absorbe les écarts entre moyennes.

## Espèces rares

- `rare.R` : retrait des espèces présentes dans moins de max(3, 5 % des échantillons), avec le défaut `diagonal_proportional`.
  - barents (2 espèces rares) : même k, ARI 0,96 entre les deux partitions.
  - mollusk (13 espèces rares sur 32) : k passe de 3 à 4, ARI 0,93 à k = 3.
  - trichoptera et oaks n'ont aucune espèce rare au sens de ce seuil.
  - Sur trichoptera, retirer les espèces de moins de 10 ou 20 comptes au total ne change rien (même k, ARI 1).
  - Le retrait divise par 2 environ les itérations du polissage sur barents et mollusk, et réduit le temps de 10 à 30 %.
  - 85 à 98 % de la séparation entre groupes vient d'espèces absentes d'au moins un groupe. C'est souvent un vrai signal : sur oaks, un champignon de 2177 lectures est absent de 4 groupes sur 5.

## Pénalité ridge sur les moyennes de groupe (prototype R)

- `ridge_proto.R` : V-EM de la diagonale proportionnelle. Les étapes VE sont celles du C++ (`optimize_vestep()`), toutes les étapes M sont en R. Pénalité −κ/2 Σ_k (μ_k − ξ)ᵀ Σ_k⁻¹ (μ_k − ξ), avec ξ estimé, dans deux versions :
  - κ fixé ;
  - effet aléatoire u_k ~ N(0, Σ_k/κ_j), avec κ_j estimé par espèce et une loi variationnelle q(u_k).
- `ridge_run.R` : prolonge le polissage du modèle choisi par le BIC, sur trichoptera, barents, mollusk et oaks.
  - La montée est monotone dans toutes les versions, et l'optimum devient fini : les moyennes des espèces absentes remontent.
  - Coût sur la borne : environ 1 point pour κ = 0,01, 5 à 13 pour κ = 0,1, 25 à 95 pour κ = 1.
  - Effet aléatoire avec κ_j estimé : à rejeter. κ_j va de 0,04 à 10⁵, la borne perd 45 à 257 points et les partitions changent (ARI 0,91 à 0,98). Avec K niveaux seulement, le modèle mixte est mal identifié, et les espèces absentes gonflent les contrastes.
  - La convergence reste lente : μ est fixé pendant l'étape VE, si bien que l'alternance μ ↔ M des échantillons où l'espèce est absente progresse à petits pas. Le vrai test passe par une pénalité ridge sur B profilé dans le Newton C++.

## Pénalité ridge dans le Newton C++ (défaut κ = 0,01)

- Implémentation : `config_optim$ridge_kappa` et `ridge_xi` du moteur builtin (B profilé par ridge, étape M de Ω sur les résidus augmentés), utilisés par `PLNmixture_param(config_optim = list(ridge = ))` ; ξ est mis à jour en R à chaque itération du mélange. Sans pénalité, les résultats sont identiques bit à bit à la version précédente.
- Diagnostic sur trichoptera : les moyennes des espèces absentes restent finies (min μ −13 au lieu de −22). Le polissage reste pourtant long : la dérive restante est la variance latente commune d'une espèce rare (Cea, 7 comptes), qui tend vers 0. C'est un optimum au bord, que l'EM approche lentement et que la pénalité sur μ ne touche pas.
- `ridge_bench.R` : défaut `diagonal_proportional`, κ = 0 contre 0,01, sur les 17 jeux de `default_bench.R` (mêmes simulations).
  - Partitions quasi inchangées : ARI moyen au k du BIC 0,840 contre 0,840 (jeux avec vérité), k = 4 trouvé sur 8 simulations sur 12 dans les deux cas. Seuls changements de k : oaks 5 → 4 (ARI 0,85 → 0,86, pour 3 arbres) et trichoptera 3 → 2 (BIC à égalité).
  - Plus rapide : temps moyen par jeu 33,5 s → 29,4 s (−12 %), itérations de polissage 83 → 66 en moyenne, modèles arrêtés par `maxit_out` 7 % → 3 %.
  - Moyenne la plus basse −31 → −23 : finie, mais peu remontée quand la variance latente de l'espèce est grande.

## Coût de PLNmixture : profilage et présélection des candidats du lissage

- Profilage (oaks, barents, `clusters = 1:8`, build -O2) : le lissage fait 82 à 93 % du temps, surtout les essais de candidats ; le polissage final est négligeable. Sur barents (p = 30), le C++ ne fait que 30 % : clones R6 des candidats (35 %) et `$p` de `PLNmixturefit`, qui reconstruisait tout `$model_par` à chaque appel (corrigé, fcba86b8 : −25 % sur barents, −10 % sur oaks, résultats identiques).
- Tolérance des composantes relâchée (`maxeval` 2 ou 5, `ftol` 1e-5) : aucun gain, parfois de moins bons ajustements. Les composantes, reparties à chaud, convergent en peu de pas de Newton : le coût est le nombre d'ajustements, pas leur précision.
- `screen_bench.R` : les candidats (découpages et fusions) sont classés par la variation de la borne à positions latentes fixées (critère de Ward dans la métrique des variances latentes, plus le terme des proportions), et seuls les `max_candidates` meilleurs sont ajustés.
  - Rang du gagnant quand tous les candidats sont essayés (1083 essais) : premier 54 %, dans les 3 premiers 83 %, dans les 5 premiers 93 %.
  - Temps moyen par jeu : 24,5 s (tous) → 13,6 s (5) → 10,6 s (3).
  - Modèles choisis par le BIC identiques sur les 17 jeux (même k, même ARI moyen 0,840) ; meilleur BIC modifié d'au plus 0,36 (5) ou 1,94 (3). Bornes moins bonnes de plus d'un point sur 25 cases sur 136 (5), jamais au k choisi.
  - Défaut retenu : `max_candidates = 5`.

## Covariance commune, nombre de passes et deux départs (défauts de la PR #222)

- Passes de lissage (étude du 18/12, script non conservé) : de 3 à 5 passes par départ ; la borne gagne au total 162, puis 25, 4, 2 et 3 points d'une passe à la suivante. Avec `it_smooth = 2`, le temps baisse de 12 % et les modèles choisis sont les mêmes. Avec `it_smooth = 1`, il baisse de 28 %, mais 3 simulations se dégradent (BIC −5 à −6,5, ARI 0,93 → 0,86). Défaut retenu : `it_smooth = 2`.
- `cov_starts_bench.R` (17 jeux de `default_bench.R`, ridge 0,01, `max_candidates = 5`, `it_smooth = 2`) :
  - `diagonal_shared` contre le défaut `diagonal_proportional` :
    - le BIC choisit le même k sur les 17 jeux ;
    - la covariance commune gagne de 1 à 7,5 points de BIC sur 8 jeux (iris, mollusk, simulations diagonales et communes), mais en perd 14 à 26 sur barents, oaks et les simulations sphériques et proportionnelles ;
    - ARI moyen 0,833 contre 0,840, pour un temps −12 %.
    - Le défaut est conservé.
  - Départ unique `"kmeans"` contre les deux départs (graines 1 à 4, `cov_starts_seeds.rds`) :
    - Avec la graine 1, le modèle choisi est quasi identique (perte de BIC au plus 1,4, sur mollusk) pour un temps −39 %. Le second départ améliore surtout les cases au-delà du k choisi (26 cases sur 27 où « kmeans » seul perd plus d'un point).
    - Sur 4 graines, des cas rares mais nets apparaissent : sur oaks, le départ « chain » trouve une fois un modèle à 5 groupes meilleur de 83 points de borne (66 de BIC), que « kmeans » seul ne trouve jamais ; sur barents, « kmeans » seul choisit une fois k = 4 (BIC −16).
    - Perte moyenne par rapport à la meilleure graine : 3,1 points avec deux départs, 4,6 avec « kmeans » seul. Écart dépassant 2 points dans 7 cas sur 68 avec deux départs, contre 10 cas avec « kmeans » seul.
    - Temps ×1,58 avec deux départs.
    - Les deux départs sont conservés.
    - Aucune des deux configurations n'est indépendante de la graine : sur oaks, les bornes à k = 5 à 8 varient.
