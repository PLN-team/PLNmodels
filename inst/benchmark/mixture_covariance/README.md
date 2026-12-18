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
