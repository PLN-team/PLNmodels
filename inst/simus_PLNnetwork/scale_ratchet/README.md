# Cliquet sur l'échelle de la pénalité, seuil du plancher, boucle plus longue

16 décembre 2026 — version 1.4.0 (non soumise), `penalty_scale = "correlation"`, échelle
calculée au départ de chaque ajustement (#208).

## Question

Sur `inst/case_studies/oaks_tree.R` (`~ 0 + tree`, `min_ratio = 0.1`), les critères de
`PLNnetwork()` et de `ZIPLNnetwork()` sont accidentés le long du chemin : le nombre d'arêtes et
le BIC oscillent avec une période de 2, et 5 (PLN) à 13 (ZI) ajustements s'arrêtent à
`maxit_out` sans converger.

Pour une pénalité donnée, l'application « échelle au départ → ajustement → échelle à la fin »
n'a pas de point fixe, mais un cycle de période 2. Il est porté par des espèces
semi-dégénérées, de variance latente entre 10 et 95, donc sous le seuil de 100 du plancher
(b_OTU_235, _59, _329, _1431, f_OTU_1090). Elles passent d'un état de hub (degré 70 à 90) à
un nœud isolé, et inversement. Recalculer l'échelle au départ de chaque ajustement revient à
faire un pas de ce cycle par pénalité. Ni le point fixe par pénalité, même amorti, ni deux
passes par pénalité ne règlent le problème : l'application est discontinue, car le support
change.

Trois leviers :

| variante | `maxit_out` | cliquet | seuil du plancher |
|---|---|---|---|
| `ref` | 20 (PLN), 50 (ZI) | non | 100 |
| `long` | 200 | non | 100 |
| `long_thr30` | 200 | non | 30 |
| `ratchet` | 200 | oui | 100 |
| `ratchet_thr30` | 200 | oui | 30 |

Avec le cliquet (`scale_ratchet`), l'échelle d'une espèce vaut au moins celle de l'ajustement
précédent du chemin : elle ne décroît jamais.

## Plan

Mêmes plans que `../frozen_scale/` (`clean`, `contaminated`, `covariate`, `zi`, `stars`) :
2 340 jeux de données, chacun ajusté avec les cinq variantes, comparaisons appariées avec
`ref`.

## Résultats

**Aucune variante ne change la reconstruction par `PLNnetwork()`.**

| bloc | F1 à taille vraie, `ref` | écart des variantes | fits non convergés par chemin, `ref` → 200 tours |
|---|---|---|---|
| `clean` (1 280) | 0.741 | < 0.001 | 0.03 → 0 |
| `contaminated` (240) | 0.782 | −0.001 à +0.003 | 2.1 → 0 |
| `covariate` (240) | 0.803 | 0 | 0 |
| `zi`, PLNnetwork (80) | — | 0 | 0 |
| `stars` (80) | 0.826 | 0 (StARS 0.699 → 0.694 à 0.701) | 0 |

- `maxit_out = 200` ne coûte rien. Sur `contaminated`, c'est même plus rapide (120 → 97 tours
  par chemin) : des ajustements convergés donnent de meilleurs départs à chaud.
- Le seuil de 30 ne change que `contaminated` (69 tours au lieu de 97).
- **Le cliquet dégrade un peu `ZIPLNnetwork()`** : F1 à taille vraie −0.012 (52 pertes et
  21 gains sur 80 jeux), AUPR −0.01.
- Ces plans ne contiennent pas d'espèces semi-dégénérées : l'excès de variation du BIC par
  rapport à un chemin unimodal y vaut environ 2 en médiane, contre 144 sur oaks. Ils
  montrent l'absence de dégât, pas le bénéfice.

## Sur oaks

`~ 0 + tree + offset(log(Offset))`, `min_ratio = 0.1`. « Excès » : variation totale du BIC le
long du chemin, moins celle d'un chemin unimodal.

| modèle | variante | excès | non convergés | arêtes au BIC | degré max au BIC | temps |
|---|---|---|---|---|---|---|
| PLN | `ref` | 144 | 5 | 332 | 44 | 3 s |
| PLN | `long` | 38 | 0 | 292 | 82 | 8 s |
| PLN | `long_thr30` | 472 | 0 | 322 | 49 | 4 s |
| PLN | `ratchet` | 0 | 0 | 291 | 82 | 3 s |
| PLN | `ratchet_thr30` | 0 | 0 | 310 | 53 | 4 s |
| ZI | `ref` | 754 | 13 | 345 | 71 | 12 s |
| ZI | `ratchet` | 200 | 1 | 366 | 48 | 13 s |
| ZI | `ratchet_thr30` | 313 | 0 | 367 | 49 | 11 s |

- Pour `PLNnetwork()`, il faut les trois leviers ensemble. Allonger seul la boucle fait
  choisir au BIC le modèle où b_OTU_235 (variance 52) est un hub de degré 82. Le seuil de 30
  seul aggrave l'oscillation.
- Pour `ZIPLNnetwork()`, le cliquet réduit l'irrégularité sans la supprimer : il reste une
  autre source d'irrégularité.

## Décision

- `maxit_out = 200` par défaut pour `PLNnetwork()` et `ZIPLNnetwork()`.
- Pour `PLNnetwork()` : `scale_ratchet = TRUE` et `floor_threshold = 30` par défaut, deux
  entrées de `config_optim`.
- `ZIPLNnetwork()` garde l'échelle sans cliquet et le seuil de 100. Le cliquet y reste
  disponible (`config_optim = list(scale_ratchet = TRUE)`).

## Fichiers

- `sim_scale_ratchet.R` : `Rscript sim_scale_ratchet.R <bloc> [répétitions] [cœurs]`,
  résultats dans `sim_<bloc>.rds`. Les variantes donnent leurs réglages explicitement, donc le
  script reproduit les résultats avec les nouveaux défauts. L'ensemble prend environ 10
  minutes sur 14 cœurs.
- `summarize.R` : comparaisons appariées détaillées. `compact.R` : un tableau par bloc.
