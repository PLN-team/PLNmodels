#!/bin/bash
## Grid of the benchmark, one configuration at a time, on oaks (116 x 114), with an
## optimized build of the package installed in ./lib (R CMD build, then R CMD INSTALL -l lib).
## The machine has 14 physical cores (20 logical).
##
## Only the first repetition of jackknife and stability is meaningful: the next ones
## reuse results stored in the object (about 0 s).
##
## WARNING: the configurations with 20 BLAS threads and several workers oversubscribe
## the machine (80 threads and more) and do not finish in a reasonable time (20 BLAS x
## 4 workers on the jackknife: stopped after one hour). They are not run here.
out=results.csv; echo "task,blas,cores,times" > $out
for blas in 1 4 5 20; do
  for t in PLN PLNnetwork; do Rscript bench_one.R $t $blas 1 3 lib >> $out 2>/dev/null; done
  for cores in 1 4 14; do
    [ $blas -ge 5 ] && [ $cores -gt 4 ] && continue   # at most 20 threads
    [ $blas -eq 20 ] && [ $cores -gt 1 ] && continue
    Rscript bench_one.R PLNPCA    $blas $cores 3 lib >> $out 2>/dev/null
    Rscript bench_one.R jackknife $blas $cores 1 lib >> $out 2>/dev/null
    Rscript bench_one.R stability $blas $cores 1 lib >> $out 2>/dev/null
  done
done
