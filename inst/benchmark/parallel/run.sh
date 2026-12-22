#!/bin/bash
## Grid of the benchmark, one configuration at a time, on oaks (116 x 114), with an
## optimized build of the package installed in ./lib (R CMD build, then R CMD INSTALL -l lib).
## The machine has 14 physical cores (20 logical): only the configurations with
## BLAS threads x workers <= 20 are run, beyond that the machine is oversubscribed.
## Each configuration is capped at 15 minutes.
## Only the first repetition of jackknife and stability would be meaningful (the next
## ones reuse results stored in the object): one repetition for them.
out=results.csv; echo "task,blas,cores,times" > $out
run() { timeout 900 Rscript bench_one.R "$@" lib >> $out 2>/dev/null || echo "$1,$2,$3,NA" >> $out; }
for blas in 1 2 5 20; do
  for t in PLN PLNnetwork; do run $t $blas 1 3; done
  for cores in 1 2 4 10 14 20; do
    [ $((blas * cores)) -gt 20 ] && continue
    run PLNPCA    $blas $cores 1
    run PLNmixture $blas $cores 1
    run jackknife $blas $cores 1
    run stability $blas $cores 1
  done
done
