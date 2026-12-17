# Préconditionnement du backend builtin de PLNPCA

15 décembre 2026, version 1.3.2.9700, branche `plnpca-precond`. Backend `"builtin"` de
`PLNPCA()` (Newton profilé à région de confiance, `src/builtin_plnpca.h`,
`src/wrappers_builtin_optim_plnpca.cpp`). Builds `R CMD INSTALL --preclean` (-O2), un thread
BLAS, ajustements séquentiels ; rangs 1 à 5 (1 à 4 pour microcosm).

- `bench.R <lib> <jeu> <sortie>` : nlopt et builtin (`precond` jacobi / block) sur un jeu.
- `profile.R <lib> <jeu> <q>` : temps passé dans la VE aux points d'essai.
- `results.rds` : nlopt, builtin de master (`master`) et builtin adopté (`final`).

## Diagnostic

- Avec le préconditionneur de Jacobi (diagonale de J_θθ), le CG de Steihaug s'arrête presque
  toujours au plafond `cg_maxit = 8` : il ne converge jamais.
- **Environ 95 % du temps passe dans la VE des points d'essai** (`ve_solve`, 10 à 40
  itérations par essai) ; le CG et le préconditionneur sont négligeables.
- **Bug** : sur mollusk (et microcosm), la région de confiance s'effondre (statut 4, Δ → 0,
  ρ ∝ −1/Δ). Le point fixe S² = 1/(1 + A C²) de `ve_solve` n'est pas exact (A dépend de S²)
  et était accepté sans test : la VE pouvait finir au-dessus de son point de départ, et
  l'objectif profilé n'était pas continu. Corrigé par une recherche linéaire par
  observation sur ce pas. Sans effet sur trichoptera, oaks et barents (mêmes itérations).

## Retenu

1. **Préconditionneur par blocs d'espèce** (`precond = "block"`, défaut) : J_θθ est
   bloc-diagonale par espèce ; ses blocs (d+q)×(d+q) en (B_.j, C_j.) servent de
   préconditionneur et de métrique de la région de confiance. Deux fois moins d'itérations
   externes, deux à quatre fois moins d'itérations de CG, borne meilleure presque partout.
   `precond = "jacobi"` rend l'ancien comportement (hors correctif de la VE).
2. **Correctif de la VE** (ci-dessus).
3. **Départ prédit de la VE** : au point d'essai, la VE part de φ − J_φφ⁻¹ J_φθ s (sous-produit
   du produit hessien-vecteur), si sa valeur est meilleure : 10 à 35 % d'itérations VE en
   moins.

## Écarté

- **Newton conjoint en (M, ψ) dans la VE** (objectif convexe, blocs 2q×2q calculés par trois
  produits n×p×q²) : 2,5 fois moins d'itérations VE sur mollusk, mais aucune de moins sur
  microcosm et deux fois plus cher par itération (microcosm 167 → 361 s).

## Résultats (écart de borne à nlopt ; temps total des rangs)

| jeu | nlopt | builtin master | builtin adopté |
|---|---|---|---|
| trichoptera | 0,14 s | 0,23 s ; +1,3 à +4 | 0,12 s ; identique |
| oaks | 1,44 s | 1,56 s ; −7152 (q2) à +1860 | 0,95 s ; −7132 (q2) à +1800 |
| barents | 1,13 s | 1,19 s ; −12 à +131 | 0,66 s ; +62 à +139 |
| mollusk | 4,2 s | 8,5 s ; −765 à −148 | 5,5 s ; +15 à +55 |
| microcosm | 111 s | 112 s ; −196 k à +85 k | 120 s ; −48 k (q2) à +446 k |

Le builtin adopté bat nlopt sur 22 rangs sur 24 (sauf oaks q2, mauvais bassin déjà présent
sur master, et microcosm q2), plus vite sur les jeux petits et moyens. **Le défaut de `PLNPCA()` passe à `"builtin"`**
(décision du 15 décembre 2026, malgré oaks q2) ; `PLNPCA_param(backend = "nlopt")` rend
l'ancien comportement. Revenu à `"nlopt"` le jour même (le paquet colvR utilise
`PLNPCA_param()$config_optim` comme configuration de son propre code nlopt, qui n'a pas la
clé `algorithm` avec le builtin), puis rétabli le 17 décembre 2026 : colvR doit demander
`PLNPCA_param(backend = "nlopt")$config_optim`, ce qui marche aussi avec la 1.3.2.
