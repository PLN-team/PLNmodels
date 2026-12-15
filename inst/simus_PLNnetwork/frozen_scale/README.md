# Figer l'échelle de la pénalité des réseaux (#203)

15 décembre 2026 — version 1.3.2.9700, `penalty_scale = "correlation"`, plancher ciblé actif
(`latent_floor = 1e-3`).

## Question

Sur l'échelle des corrélations, la pénalité sur la paire (i, j) vaut λ w_ij √(D_ii D_jj). Jusqu'ici
D = diag(S) était recalculé à chaque M-step à partir de la covariance résiduelle courante : la
boucle alternée (glasso, puis étape VE à Ω fixé) cherchait un point fixe, sans critère fixe.
Conséquences relevées dans la PR #202 : le critère pénalisé remonte au fil des tours,
`pen_loglik` ne permet pas de comparer des réglages, et la boucle ne peut pas être accélérée.

Trois choix de D, comparés sur les plans de `penalty_scale/` :

| variante | D |
|---|---|
| `none` | diag(S) recalculé à chaque M-step (point fixe, comportement de 1.3.2.9500) |
| `inception` | diagonale de la covariance résiduelle de l'inception, pour tout le chemin |
| `model` | diagonale de la covariance résiduelle au départ de chaque ajustement (démarrage à chaud) |

## Plan

`sim_frozen_scale.R`, mêmes blocs que `penalty_scale/` (`clean`, `contaminated`, `covariate`,
`zi`, `stars`) : 2 340 jeux de données, chacun ajusté avec les trois variantes. p = 40 sauf
mention contraire, chemins de 30 pénalités (`min_ratio = 0.05`). Comparaisons appariées avec
`none`. Le nombre de remontées du critère n'est mesuré que pour `PLNnetwork()`.

## Résultats

**`model` donne les mêmes réseaux que `none`, deux fois plus vite, avec une boucle monotone.**

| bloc | F1 à taille vraie, `none` | `model` | `inception` | configurations où `model` perd plus de 0.02 | temps par chemin, `none` → `model` |
|---|---|---|---|---|---|
| `clean` (1 280) | 0.740 | 0.741 | 0.736 | 0 sur 64 | 1.69 → 0.94 s |
| `contaminated` (240) | 0.784 | 0.782 | 0.725 | 0 sur 12 | 1.86 → 1.03 s |
| `covariate` (240) | 0.802 | 0.803 | 0.803 | 0 sur 12 | 1.08 → 0.62 s |
| `zi` (160) | 0.521 | 0.522 | 0.513 | 0 sur 8 | 1.70 → 1.38 s |
| `stars` (40) | 0.818 | 0.820 | 0.813 | 0 sur 4 | 0.92 → 0.50 s |

- Le meilleur F1 du chemin, l'aire sous la courbe précision-rappel et le F1 aux modèles retenus
  par BIC, EBIC et StARS sont identiques à 0.002 près entre `none` et `model`. La plupart des
  répétitions donnent exactement le même F1 : D bouge peu au cours d'un ajustement démarré à
  chaud.
- Le nombre de tours de la boucle alternée est divisé par deux pour `PLNnetwork()` (135 → 70
  par chemin sur `clean`), d'où le temps. Pour `ZIPLNnetwork()`, le gain est plus faible
  (188 → 147 tours, −8 % de temps) : sa boucle atteint souvent `maxit_out`.
- Avec `none`, le critère pénalisé remonte 40 à 100 fois par chemin. Avec `model`, il ne remonte
  plus qu'au moment où le plancher borne une nouvelle espèce (2.5 fois par chemin sur
  `contaminated`, jamais ailleurs).

**`inception` est à écarter.** Elle échoue sur la contamination par groupes, la plus proche des
données réelles :

| contamination | n | `none` | `model` | `inception` |
|---|---|---|---|---|
| par groupes | 50 | 0.711 | 0.696 | 0.617 |
| par groupes | 100 | 0.790 | 0.789 | 0.650 |
| par groupes | 200 | 0.827 | 0.831 | 0.716 |

La part des arêtes qui touchent une espèce contaminée passe de 23 % à 32 % : l'échelle de
l'inception ne suit pas les variances des espèces qui dégénèrent en descendant le chemin, et
l'artefact des hubs revient. Elle perd aussi sur `ZIPLNnetwork()` (−0.026 à n = 100) et sur
StARS (−0.015).

## Sur données réelles

Chemins de 20 pénalités sur trichoptera, barents, mollusk et oaks :

- Figer l'échelle rend la boucle monotone sur tous les modèles. Les seules remontées viennent du
  plancher : sans plancher, la boucle figée est strictement monotone sur les 20 modèles d'oaks,
  même poussée à `ftol_out = 1e-7`.
- Sans plancher, la montée envoie les espèces à zéros structurels vers −∞ (variance latente
  jusqu'à 1 500 sur oaks). L'échelle recalculée masquait ce phénomène, parce qu'elle pénalisait
  davantage une espèce dont la variance grandit. Avec une échelle figée, c'est le plancher qui
  le contient.
- Prolonger la boucle (`ftol_out = 1e-7`, `maxit_out = 500`) ne gagne presque rien sur le
  critère (au plus quelques dizaines d'unités sur la somme du chemin) : les réglages par défaut
  sont proches de la convergence.

## Décision

`model` devient le seul comportement de `penalty_scale = "correlation"`, pour `PLNnetwork()`,
`ZIPLNnetwork()` et `ZIPLN()` en covariance creuse : la pénalité est calculée une fois, au
départ de l'ajustement, puis gardée. `pen_loglik` est le critère maximisé, et la boucle de
`PLNnetwork()` teste sa convergence sur lui. L'échelle des corrélations n'étant pas encore sur
CRAN, ce n'est pas une rupture de plus.

Limite : le critère dépend du point de départ, donc du chemin. `pen_loglik` compare des réglages
d'optimisation pour un même modèle, pas des modèles entre eux.

## Optimiseur, une fois le critère fixe

Avec un critère fixe, `pen_loglik` permet enfin de comparer des réglages d'optimisation. Bancs
sur trichoptera, barents, mollusk, oaks et microcosm (chemins de 30 pénalités, builds `-O2`,
un thread BLAS) :

- **Pente exacte dans la recherche linéaire de l'étape VE**, et un seul chemin de code pour le
  pas de Newton : bornes, tours et arêtes inchangés aux réglages par défaut. Retenu (code plus
  simple).
- **Préconditionneur à deux niveaux (`coarse`)** : mitigé pour PLNnetwork (mollusk +116, oaks
  +28, microcosm −3 450 à 20 tours, −2 012 à 200 tours) comme pour ZIPLNnetwork (oaks +173,
  mollusk −154). Le conditionnement de l'étape VE n'est pas le goulot des réseaux : il reste
  désactivé.
- **SQUAREM sur la boucle alternée de PLNnetwork** : presque aucun gain, même à tolérance
  serrée (oaks : 2 937 → 2 553 tours, 25 → 24 s). Le support du glasso change d'un tour à
  l'autre : l'application n'est lisse que par morceaux, et l'extrapolation échoue. Non retenu.
- **Profondeur de l'étape VE partielle** (`maxit_ve` de 1 à 10) : sans effet notable, l'étape VE
  converge déjà en quelques pas. La lenteur vient de l'alternance elle-même.
- **SQUAREM sur la boucle de ZIPLNnetwork** : meilleures bornes sur données réelles (oaks +576 à
  budget égal, convergence serrée atteinte en 1.5 à 3 fois moins d'itérations), mais sur les
  blocs `zi` et `contaminated` (480 jeux de données) les mêmes réseaux pour 20 à 45 % de temps
  en plus. Non retenu par défaut.

## Fichiers

- `sim_frozen_scale.R` : `Rscript sim_frozen_scale.R <bloc> [répétitions] [cœurs]` ; résultats
  dans `sim_<bloc>.rds`. Il utilise l'entrée expérimentale `config_optim$scale_frozen`, retirée
  ensuite : il tourne au commit 49b243fa. L'ensemble prend une quinzaine de minutes sur 14 cœurs.
- `summarize.R` : comparaisons appariées avec `none`, `Rscript summarize.R [bloc ...]`.
