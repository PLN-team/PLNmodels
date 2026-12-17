# Calcul parallèle : threads BLAS × workers mclapply

Benchmark de la section « Parallel computing » de `vignettes/articles/optimization.qmd`
(figure `vignettes/articles/figures/parallel_blas.png`, 17/12/2026).

- `bench_one.R` : une configuration (tâche, threads BLAS, `mc.cores`, répétitions) dans un
  processus neuf, sur `oaks` (116 × 114).
- `run.sh` : la grille, une configuration à la fois, avec un build optimisé installé dans
  `./lib` (`R CMD build`, puis `R CMD INSTALL -l lib` sur le tarball, `-O2`).
- `results.csv` : temps écoulés (s). Pour le jackknife et la stabilité, seule la première
  répétition compte (les suivantes réutilisent des résultats stockés, ~0 s).
- `figure_vignette.R` : la figure, depuis la racine du paquet.

Machine : 14 cœurs physiques (20 logiques), OpenBLAS pthread 0.3.26 (20 threads par défaut).

Conclusions :

- à un seul worker, 1 thread BLAS est déjà le plus rapide ; 20 threads ralentissent tout
  d'un facteur 2 à 3, y compris les ajustements séquentiels (PLNnetwork 4,4 s → 12–17 s) ;
- dès que threads BLAS × workers dépasse le nombre de cœurs, tout s'effondre : 4 BLAS ×
  14 workers, jackknife 43 s contre 4,8 s à 1 BLAS ; 20 BLAS × 4 workers, arrêté après 1 h
  (configuration qui a saturé la machine, à ne pas relancer) ;
- 5 BLAS × 4 workers (20 threads, sans sursouscription) reste 1,6 à 2 fois plus lent que
  1 BLAS × 4 workers ;
- 1 BLAS thread et autant de workers que de cœurs physiques : PLNPCA 9,3 → 2,3 s,
  stabilité (14 sous-échantillons) 48,5 → 9,7 s, jackknife 23,1 → 4,8 s.

Réserve : les points à 20 threads BLAS ont pu être ralentis par d'autres calculs sur la
machine.
