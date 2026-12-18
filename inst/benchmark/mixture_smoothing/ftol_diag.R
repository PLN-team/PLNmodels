## Initial fits (no smoothing) of PLNmixture with several tolerances of the mixture EM
args <- commandArgs(TRUE); lib <- args[1]; dataset <- args[2]
suppressMessages(library(PLNmodels, lib.loc = lib))
RhpcBLASctl::blas_set_num_threads(1); options(mc.cores = 1)
data(list = dataset, package = "PLNmodels"); dat <- get(dataset)
if (dataset == "trichoptera") dat <- prepare_data(dat$Abundance, dat$Covariate)
res <- list()
for (ft in c(1e-3, 1e-6, 1e-8)) {
  t <- system.time(fit <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = dat, clusters = 1:6,
          control = PLNmixture_param(trace = 0, smoothing = "none",
                                     config_optim = list(ftol_out = ft, maxit_out = 1000))))[["elapsed"]]
  res[[format(ft)]] <- c(time = t, sapply(fit$models, function(m) m$loglik),
                         iters = sapply(fit$models, function(m) m$optim_par$outer_iterations))
}
cat("DATASET", dataset, "\n"); print(round(do.call(cbind, res), 1))
