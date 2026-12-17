## PLNmixture() with its defaults: total time, bound per number of clusters, selected models
args <- commandArgs(TRUE); lib <- args[1]; dataset <- args[2]; seed <- as.integer(args[3]); label <- args[4]
suppressMessages(library(PLNmodels, lib.loc = lib))
RhpcBLASctl::blas_set_num_threads(1); options(mc.cores = 1)
data(list = dataset, package = "PLNmodels"); dat <- get(dataset)
if (dataset == "trichoptera") dat <- prepare_data(dat$Abundance, dat$Covariate)
set.seed(seed)
t <- system.time(fit <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = dat, clusters = 1:6,
                                   control = PLNmixture_param(trace = 0)))[["elapsed"]]
res <- data.frame(version = label, dataset = dataset, seed = seed, time = t, k = fit$clusters,
                  loglik = fit$criteria$loglik, BIC = fit$criteria$BIC, ICL = fit$criteria$ICL)
saveRDS(res, sprintf("e2e_%s_%s_%d.rds", label, dataset, seed))
