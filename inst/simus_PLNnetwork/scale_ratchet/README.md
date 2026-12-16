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

## Simulations de type oaks

`sim_oakslike.R` reproduit la pathologie, ce que ne font pas les plans précédents.
- n = p = 100 (ou n = 200), offsets d'écart-type 1 (échelle log).
- 8 espèces sporadiques : présentes seulement dans un de 3 groupes cachés d'échantillons,
  avec une probabilité q dans ce groupe, et une moyenne log relevée de 2.
- Les groupes cachés déplacent aussi les moyennes de 30 % des autres espèces (écart-type
  `shift`), ou pas.
- Graphes erdos et hub. Les ajustements ignorent les groupes.
- 16 configurations × 20 répétitions. F1 calculé sur les espèces non sporadiques.

Des absences tirées au hasard ne suffisent pas : les variances latentes montent à 15–80,
mais rien ne pousse l'espèce à devenir un hub, et le chemin reste lisse. Il faut que les
absences suivent une structure qui agit aussi sur d'autres espèces (`shift = 1`) ou que
l'espèce soit souvent présente dans son groupe (`q = 0.7`).

**PLNnetwork** (moyennes sur les 320 jeux ; `ref` = anciens défauts) :

| variante | excès du BIC (moyenne) | reculs du nombre d'arêtes | non convergés | degré max d'une sporadique au BIC | part de leurs arêtes au BIC | F1 taille vraie | F1 BIC | F1 EBIC | tours | temps |
|---|---|---|---|---|---|---|---|---|---|---|
| `ref` | 238 | 0.82 | 2.75 | 10.9 | 0.183 | 0.537 | 0.534 | — | 136 | 1.76 s |
| `long` | 121 | 0.65 | 0 | 9.0 | 0.158 | +0.004 | −0.005 | −0.008 | 155 | 1.79 s |
| `long_thr30` | 80 | 0.40 | 0 | 9.0 | 0.159 | +0.003 | −0.005 | −0.009 | 103 | 1.35 s |
| `ratchet` | 74 | 0.38 | 0 | 8.4 | 0.148 | +0.007 | −0.009 | −0.014 | 134 | 1.56 s |
| `ratchet_thr30` | 45 | 0.20 | 0 | 8.5 | 0.148 | +0.006 | −0.007 | −0.016 | 89 | 1.20 s |

Excès du BIC en moyenne (médiane) par cas :

| q, shift | `ref` | `long` | `long_thr30` | `ratchet` | `ratchet_thr30` |
|---|---|---|---|---|---|
| 0.3, 0 | 8 (5) | 8 (5) | 9 (5) | 8 (5) | 9 (5) |
| 0.3, 1 | 162 (94) | 79 (18) | 56 (19) | 29 (18) | 26 (16) |
| 0.7, 0 | 122 (82) | 94 (59) | 15 (7) | 85 (66) | 15 (8) |
| 0.7, 1 | 662 (479) | 305 (172) | 239 (92) | 172 (128) | 129 (96) |

- Les nouveaux défauts (`ratchet_thr30`) divisent l'irrégularité par 5 en moyenne,
  suppriment les fits non convergés, et sont 30 % plus rapides. Les sporadiques perdent un
  peu de leurs arêtes au modèle choisi.
- Les deux leviers sont complémentaires. Le seuil de 30 règle le cas où l'espèce est souvent
  présente dans son groupe (q = 0.7, shift = 0). Le cliquet règle le cas où les groupes
  cachés déplacent d'autres espèces (shift = 1).
- La reconstruction ne change presque pas : +0.006 au F1 à taille vraie, −0.007 au F1 du BIC.
  À q = 0.3 et shift = 1, toutes les variantes à 200 tours perdent environ 0.03 au F1 du BIC
  face à `ref`. La perte vient de la convergence, pas du cliquet : les ajustements arrêtés
  tôt de `ref` choisissent par hasard un modèle plus creux. Le F1 de l'EBIC perd 0.016.
- Le cas extrême (q = 0.7, shift = 1) reste irrégulier, mais beaucoup moins.

**ZIPLNnetwork** (`ref` : `maxit_out` = 50, sans cliquet) :

| variante | excès du BIC (moyenne) | reculs | non convergés | degré max sporadique au BIC | F1 taille vraie | F1 BIC | AUPR | temps |
|---|---|---|---|---|---|---|---|---|
| `ref` | 301 | 2.10 | 3.21 | 9.9 | 0.540 | 0.547 | — | 7.3 s |
| `long` | 189 | 1.41 | 0 | 8.5 | +0.003 | −0.003 | −0.001 | 6.6 s |
| `ratchet` | 50 | 0.35 | 0 | 7.1 | −0.004 | −0.011 | −0.016 | 6.0 s |

Pour ZIPLNnetwork, le cliquet est bien plus efficace que la seule boucle longue (excès de
543 à 117 pour q = 0.7 et shift = 1, de 454 à 42 pour q = 0.7 et shift = 0). Mais il perd
toujours un peu en reconstruction, surtout dans le cas sans pathologie (q = 0.3, shift = 0 :
F1 à taille vraie −0.019). Piste non vérifiée : l'inception de ZIPLNnetwork est pleine. Son
échelle, sans doute plus grande, tient tout le chemin via le cliquet, comme l'échelle figée
à l'inception rejetée en #203.

## Cliquet ciblé (hypothèse ZIPLN)

**L'hypothèse de l'inception est infirmée.** L'échelle de l'inception pleine de
ZIPLNnetwork n'est que 0,5 % au-dessus de celle des ajustements suivants (rapport médian
1,00 à 1,01 sur le bloc `zi`). La perte vient d'ailleurs : sans cliquet, l'échelle de la
moitié des espèces décroît le long du chemin avec ZIPLN, contre 8 % avec PLN. Les espèces
concernées sont celles qui ont beaucoup de zéros, que l'inflation et la partie Poisson se
partagent différemment selon la pénalité. Le cliquet retient le maximum de ces fluctuations,
ce qui gonfle l'échelle de 5 à 8 % au 9e décile, et jusqu'à 16 % (3 à 5 % avec PLN).

**Variante testée : le cliquet ciblé.** Le cliquet ne s'applique qu'aux espèces dont la
variance latente a dépassé `ratchet_threshold`, une entrée expérimentale de `config_optim`
(5 ou 10). Les autres gardent l'échelle de leur point de départ. Variantes `ratchet_t5` et
`ratchet_t10` ; avec un seuil du plancher de 30, `ratchet_thr30_t5` et `ratchet_thr30_t10`.

Résultats :

| cas | `ratchet` (complet) | `ratchet_t5` (ciblé) |
|---|---|---|
| bloc `zi`, ZIPLNnetwork (80) | F1 −0,012, perd dans 65 % des jeux | identique à `ref` : aucune espèce ne dépasse 5 |
| type oaks, ZIPLNnetwork (320) : excès du BIC (`ref` 301, `long` 189) | 50 | 60 |
| type oaks, ZIPLNnetwork : F1 à taille vraie / BIC / AUPR | −0,004 / −0,011 / −0,016 | +0,010 / −0,005 / −0,001 |
| type oaks, ZIPLNnetwork : jeux perdus / gagnés (F1 à taille vraie) | 62 % / 35 % | 18 % / 38 % |
| type oaks, PLNnetwork, avec seuil 30 : excès / F1 | 44,5 / +0,006 | 45,7 / +0,006 |
| `contaminated`, PLNnetwork, avec seuil 30 | identique | identique |

Sur oaks (`~ 0 + tree`) :

| modèle | variante | excès du BIC | reculs d'arêtes | non convergés | arêtes au BIC | degré max au BIC | espèces au cliquet |
|---|---|---|---|---|---|---|---|
| PLN | `ref` | 144 | 1 | 5 | 332 | 44 | — |
| PLN | cliquet complet, seuil 30 | 0 | 1 | 0 | 310 | 53 | 95 |
| PLN | cliquet ciblé, 2 / 3 / 5 / 7 | 0 | 0 à 1 | 0 | 289 à 322 | 49 à 67 | 7 à 45 |
| PLN | cliquet ciblé, 10 | 95 | 1 | 0 | 322 | 49 | 4 |
| ZI | `ref` | 754 | 3 | 13 | 345 | 71 | — |
| ZI | `long` | 798 | 4 | 1 | 259 | 77 | — |
| ZI | cliquet complet | 200 | 2 | 1 | 366 | 48 | 103 |
| ZI | cliquet ciblé, 2 / 3 / 5 / 10 | 1 058 / 272 / 425 / 1 253 | 2 à 4 | 1 à 3 | 216 à 316 | 52 à 68 | 15 à 58 |

- **PLNnetwork** : le cliquet ciblé fait aussi bien que le complet, en simulation comme sur
  oaks, pour un seuil de 2 à 7. Il ne touche que les espèces semi-dégénérées (16 sur 114
  avec un seuil de 5, contre 95).
- **ZIPLNnetwork, en simulation** : le cliquet ciblé à 5 garde le gain de régularité sans la
  perte de reconstruction. Il fait mieux que la boucle longue seule (le défaut actuel) sur
  tous les critères.
- **ZIPLNnetwork, sur oaks** : le chemin reste irrégulier quelle que soit la variante, et de
  façon erratique selon le seuil. Le cliquet n'en est pas la seule cause : il reste une
  autre source d'irrégularité propre à ZIPLN, encore non identifiée.

## Le problème de fond : le retard à l'intérieur d'un ajustement

Sur oaks, avec les défauts de la PR #213, l'inflation de ZIPLNnetwork est négligeable (`zi =
"single"`, π = 0,25 %, 33 zéros attribués à l'inflation) : il se comporte comme PLNnetwork.
Son irrégularité vient d'épisodes de hub, chaque fois avec une nouvelle espèce :

| ajustement | espèce | degré | variance |
|---|---|---|---|
| 12 | b_OTU_37 | 72 | 27 |
| 14 | b_OTU_329 | 80 | 29 |
| 19 | b_OTU_72 | 87 | 52 |
| 20 | f_OTU_662 | 84 | 23 |

Viennent ensuite b_OTU_109 et b_OTU_123. Le cliquet empêche une espèce de recommencer, mais
pas son premier épisode. Pendant l'ajustement où sa variance passe de 1 à 30, l'échelle reste
celle du départ, et ses arêtes sont presque gratuites. Le retard existe donc à l'intérieur
même d'un ajustement, pas seulement d'un ajustement au suivant.

**Correction : refaire l'ajustement quand la variance d'une espèce a bondi**
(`config_optim$scale_refit`, expérimental). Une espèce a bondi si son échelle à la fin dépasse
1,5 fois l'échelle utilisée, avec une variance au-dessus de `ratchet_threshold`. L'ajustement
est alors refait à la même pénalité, depuis son point d'arrivée, avec l'échelle de ces espèces
relevée à leur échelle de fin. Les échelles ne font que croître, donc la boucle s'arrête (au
plus 5 reprises). Contrairement au point fixe par pénalité (V2), écarté plus haut, elle ne
cycle pas.

Sur oaks :

| modèle | variante | excès du BIC | reculs d'arêtes | non convergés | arêtes au BIC | degré max au BIC | degré max sur le chemin | temps |
|---|---|---|---|---|---|---|---|---|
| PLN | défauts #213 | 0 | 0 | 0 | 322 | 49 | 59 | 2,8 s |
| PLN | + refit (4 reprises) | 0 | 0 | 0 | 291 | 22 | 39 | 2,7 s |
| ZI | défauts #213 | 425 | 3 | 2 | 220 | 53 | 87 | 12,4 s |
| ZI | + refit (10 reprises) | 49 | 1 | 0 | 249 | 20 | 33 | 10,8 s |

En simulation (`ref`, `default` = défauts de la PR #213, `refit`), écarts de `refit` par
rapport à `default` :

- Plans de `../frozen_scale/` : résultats identiques (aucune espèce ne bondit), même temps.
  F1 de StARS 0,694 contre 0,700.
- Type oaks, PLNnetwork : excès 45,7 → 32,3 (88 au lieu de 134 dans le cas extrême). F1
  inchangé (+0,0003 ; EBIC −0,005). Même temps.
- Type oaks, ZIPLNnetwork : excès 60 → 33 (71 au lieu de 154 dans le cas extrême). F1 +0,001,
  AUPR +0,001. Même temps.

## Décision

Les nouveaux défauts sont des entrées de `config_optim` :

- `maxit_out = 200`, pour `PLNnetwork()` et `ZIPLNnetwork()`.
- Cliquet ciblé, pour les deux modèles : `scale_ratchet = TRUE`, `ratchet_threshold = 5`.
  Avec `ratchet_threshold = 0`, le cliquet s'applique à toutes les espèces, comme la variante
  `ratchet` des simulations.
- Refit, pour les deux modèles : `scale_refit = TRUE`, au plus 5 reprises, comptées dans
  `$optim_par$refits`.
- Pour `PLNnetwork()` seulement : `floor_threshold = 30`. `ZIPLNnetwork()` garde le seuil de
  100 (`options(PLNmodels.latent_variance_threshold)`).

**Le cliquet reste nécessaire avec le refit** (variante `refit_only`, sans cliquet, résumée par
`summarize_refit_only.R`). Sur oaks, le refit seul suffit (PLN identique, ZI 12 au lieu de 49).
Mais sur le type oaks, il fait nettement moins bien :

| | refit + cliquet | refit seul |
|---|---|---|
| ZIPLNnetwork : excès du BIC | 33 | 91 (60 avec le cliquet seul) |
| ZIPLNnetwork : excès, cas extrême | 71 | 239 |
| ZIPLNnetwork : F1 à taille vraie / EBIC | — | −0,008 / −0,013 |
| PLNnetwork : F1, cas extrême | — | −0,009 |

Sans cliquet, l'échelle retombe après le bond, et l'espèce redevient un hub plus loin sur le
chemin. Sur `contaminated`, le refit seul perd aussi un peu (F1 −0,0015).

## Échelle figée à l'inception (re-test)

L'alternative à un critère qui dépend du chemin est une échelle fixée une fois pour tout le
chemin, à partir de l'inception. Ce gel avait été écarté en #203 (hubs sous contamination). Il
est re-testé ici, avec une variante : détecter les espèces semi-dégénérées dans l'inception
(fit diagonal), par leur variance, et ne figer l'échelle que pour elles. Prototype par
remplacement de `penalty_scale_of()` dans l'espace de noms (`inception_proto.R`), rien dans le
package. Variantes : `default` (cliquet + refit), `none` (#208 seul), `inception` (échelle de
l'inception pour toutes les espèces), `detect` (échelle de l'inception pour les espèces de
variance d'inception supérieure à 5, échelle du départ de chaque fit pour les autres).

**Sur oaks, les hubs ne se détectent pas dans l'inception** (`inception_oaks_diag.R`). Les
espèces devenues hubs (b_OTU_235, _37, _59, _329, _1431, f_OTU_1090) y ont une variance
ordinaire, de 1,1 à 2,8, sous celle de beaucoup d'autres espèces. À l'inverse, f_OTU_4
(variance 13 à l'inception) ne devient jamais un hub. Leur variance est induite par le chemin :
l'échelle en retard rend leurs arêtes bon marché, l'espèce devient un hub et sa variance monte.
Le fit diagonal, le fit plein, PLN ou ZIPLN donnent le même classement.

Sur oaks (`inception_oaks.R`) :

| modèle | variante | excès | degré max au BIC | hub au BIC (variance d'inception → au BIC) |
|---|---|---|---|---|
| PLN | `default` | 0 | 22 | — |
| PLN | `none` | 472 | 49 | b_OTU_37 (1,4 → 6,8) |
| PLN | `inception` | 0 | 66 | b_OTU_37 (1,4 → 14,7) |
| PLN | `detect` | 99 | 50 | b_OTU_235 |
| ZI | `default` | 49 | 20 | — |
| ZI | `none` | 798 | 77 | b_OTU_329 (1,4 → 20) |
| ZI | `inception` | 37 | 49 | b_OTU_37 (1,1 → 8,5) |
| ZI | `detect` | 813 | 75 | b_OTU_329 |

L'échelle de l'inception lisse le chemin, mais rend le hub permanent : son échelle reste celle
de l'inception pendant que sa variance monte, et le BIC le sélectionne.

Sur le type oaks (`sim_oakslike_inception.R`, 320 jeux par modèle, `summarize_inception.R`),
écarts appariés avec `default` :

| modèle | variante | excès du BIC | F1 à taille vraie (pertes / gains) | AUPR |
|---|---|---|---|---|
| PLN | `default` | 32 | 0,543 | 0,577 |
| PLN | `none` | 80 | −0,003 (40 / 22) | 0 |
| PLN | `inception` | 11 | −0,022 (241 / 75) | −0,004 |
| PLN | `detect` | 32 | −0,011 (102 / 39) | +0,006 |
| ZI | `default` | 33 | 0,551 | 0,566 |
| ZI | `none` | 189 | −0,008 (112 / 50) | −0,001 |
| ZI | `inception` | 13 | −0,035 (280 / 37) | −0,025 |
| ZI | `detect` | 59 | −0,009 (91 / 43) | +0,002 |

- L'échelle de l'inception donne les chemins les plus réguliers, mais dégrade nettement la
  reconstruction, surtout pour ZIPLNnetwork, sans réduire le degré des espèces sporadiques
  au BIC.
- La détection à l'inception ne rend pas le chemin plus régulier (pire pour ZI), ne réduit
  pas les hubs et perd un point de F1.
- On garde donc le cliquet et le refit. Le prix est un critère qui dépend du chemin : chaque
  fit maximise `pen_loglik` à échelle fixée, mais cette échelle dépend des fits précédents.
  C'est documenté dans la §3.2 de `vignettes/articles/optimization.qmd` et dans
  `?PLNnetwork_param`.

## Fichiers

- `sim_scale_ratchet.R` : `Rscript sim_scale_ratchet.R <bloc> [répétitions] [cœurs]`,
  résultats dans `sim_<bloc>.rds`. Les variantes donnent leurs réglages explicitement, donc le
  script reproduit les résultats avec les nouveaux défauts. L'ensemble prend environ 10
  minutes sur 14 cœurs.
- `summarize.R` : comparaisons appariées détaillées. `compact.R` : un tableau par bloc.
- `sim_oakslike.R` : `Rscript sim_oakslike.R <PLNnetwork|ZIPLNnetwork> [répétitions] [cœurs]`,
  résultats dans `sim_oakslike_<modèle>.rds` (environ 10 minutes par modèle sur 14 cœurs).
  `summarize_oakslike.R` les résume.
- Cliquet ciblé : 4e argument des deux scripts, la liste des variantes à lancer (par exemple
  `ref,long,ratchet,ratchet_t5,ratchet_t10`). Résultats dans `sim_<bloc>_<variantes>.rds` ;
  `summarize_targeted.R` les résume.
- Refit : variantes `ref,default,refit` des deux scripts, résumées par `summarize_refit.R`.
- Échelle figée à l'inception : `inception_proto.R` (prototype, chargé par les scripts
  suivants), `inception_oaks_diag.R` et `inception_oaks.R` (oaks, résultats dans
  `inception_oaks_diag.rds` et `inception_oaks.rds`), `sim_oakslike_inception.R`
  (`Rscript sim_oakslike_inception.R <PLNnetwork|ZIPLNnetwork> [répétitions] [cœurs]`,
  résultats dans `sim_oakslike_inception_<modèle>.rds`), résumé par `summarize_inception.R`.
