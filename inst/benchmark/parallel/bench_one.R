## One configuration of the benchmark, in a fresh process:
##   Rscript bench_one.R <task> <blas_threads> <mc_cores> <n_rep> [lib]
args  <- commandArgs(TRUE)
task  <- args[1]; blas <- as.integer(args[2]); cores <- as.integer(args[3]); n_rep <- as.integer(args[4])
lib   <- if (length(args) > 4) args[5] else NULL
suppressMessages(library(PLNmodels, lib.loc = lib))
RhpcBLASctl::blas_set_num_threads(blas)
options(mc.cores = cores)
data(oaks)
run <- switch(task,
  PLN       = function() PLN(Abundance ~ 1 + offset(log(Offset)), data = oaks, control = PLN_param(trace = 0)),
  PLNnetwork = function() suppressWarnings(PLNnetwork(Abundance ~ 1 + offset(log(Offset)), data = oaks, control = PLNnetwork_param(trace = 0))),
  PLNPCA    = function() PLNPCA(Abundance ~ 1 + offset(log(Offset)), data = oaks, ranks = 1:20, control = PLNPCA_param(trace = 0)),
  PLNmixture = function() { set.seed(1); PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = oaks, clusters = 1:8, control = PLNmixture_param(trace = 0)) },
  stability = {
    nets <- suppressWarnings(PLNnetwork(Abundance ~ 1 + offset(log(Offset)), data = oaks, control = PLNnetwork_param(trace = 0)))
    function() suppressWarnings(stability_selection(nets, subsamples = lapply(1:20, function(b) { set.seed(b); sample.int(116, 58) })))
  },
  jackknife = {
    fit <- PLN(Abundance ~ 0 + tree + offset(log(Offset)), data = oaks, control = PLN_param(trace = 0))
    function() standard_error(fit, type = "jackknife")
  })
times <- vapply(seq_len(n_rep), function(r) system.time(invisible(capture.output(run())))[["elapsed"]], numeric(1))
cat(sprintf("%s,%d,%d,%s\n", task, blas, cores, paste(round(times, 3), collapse = ";")))
