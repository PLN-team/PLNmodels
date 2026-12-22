# Calcul parallèle : threads BLAS × workers mclapply

Benchmark de la section « Parallel computing » de `vignettes/articles/optimization.qmd`
(figure `vignettes/articles/figures/parallel_blas.png`), relancé le 22/12/2026 sur le code
de la release 1.4.0.

- `bench_one.R` : une configuration (tâche, threads BLAS, `mc.cores`, répétitions) dans un
  processus neuf, sur `oaks` (116 × 114) ; PLNPCA sur les rangs 1:20, PLNmixture sur 1 à 8
  groupes, stabilité sur 20 sous-échantillons, jackknife sur `PLN(Abundance ~ 0 + tree)` (116 ajustements).
- `run.sh` : la grille, une configuration à la fois, avec un build optimisé installé dans
  `./lib` (`R CMD build`, puis `R CMD INSTALL -l lib` sur le tarball, `-O2`) ; seulement
  threads BLAS × workers ≤ 20 (cœurs logiques), 15 min au plus par configuration.
- `results.csv` : temps écoulés (s).
- `figure_vignette.R` : la figure, depuis la racine du paquet.

Machine : 14 cœurs physiques (20 logiques), OpenBLAS pthread 0.3.26 (20 threads par défaut).

Conclusions :

- un seul worker : 2 threads BLAS ne gagnent rien sur 1 ; 5 threads, +15 à 30 % ; 20
  threads, ×2,5 à ×3, y compris les ajustements séquentiels (PLNnetwork 3,6 s → 9,3 s) ;
- à nombre de threads égal, les workers l'emportent largement : sur 20 threads, 20 workers
  × 1 BLAS font PLNPCA en 3,7 s, le jackknife en 3,9 s et la stabilité en 11 s, contre
  11 s, 11 s et 45 s pour 4 workers × 5 BLAS ;
- avec 1 thread BLAS : PLNPCA 14 → 3,3 s, stabilité 65 → 11 s, jackknife 18 → 3,9 s ; le
  gain ralentit au-delà de 10 workers (coûts inégaux des ajustements, cœurs logiques) ;
- PLNmixture gagne moins (11 → 7,5 s) : son lissage n'occupe que deux workers (un par
  départ).

Par rapport au premier passage (17/12/2026), tous les temps ont baissé de 10 à 25 % ; les
conclusions sont inchangées.

PLNPCA est mesuré avec le backend `"builtin"`, son défaut depuis la PR #219. Avec
`"nlopt"` (défaut au moment de la PR #218), PLNPCA plafonnait vers 7 s dès 10 workers
(21,5 s en séquentiel).

Les configurations sursouscrites (BLAS × workers > 20) ne sont pas mesurées : un premier
essai les a montrées catastrophiques (4 BLAS × 14 workers, jackknife 43 s contre 12 s à
4 workers ; 20 BLAS × 4 workers, arrêté après 1 h, machine saturée). Ne pas les relancer.
