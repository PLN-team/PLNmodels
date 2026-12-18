## PLNmixture() with its defaults: time, bound per number of clusters, selected models
## Rscript e2e.R <lib> <label> <dataset> <seed> <kmax> <outdir>
args <- commandArgs(TRUE); lib <- args[1]; label <- args[2]; dataset <- args[3]; seed <- as.integer(args[4])
kmax <- as.integer(args[5]); outdir <- args[6]
suppressMessages(library(PLNmodels, lib.loc = lib))
RhpcBLASctl::blas_set_num_threads(1); options(mc.cores = 1)
data(list = dataset, package = "PLNmodels"); dat <- get(dataset)
if (dataset == "trichoptera") dat <- prepare_data(dat$Abundance, dat$Covariate)
set.seed(seed)
t <- system.time(fit <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = dat, clusters = seq_len(kmax),
                                   control = PLNmixture_param(trace = 0)))[["elapsed"]]
res <- data.frame(version = label, dataset = dataset, seed = seed, kmax = kmax, time = t, k = fit$clusters,
                  loglik = fit$criteria$loglik, BIC = fit$criteria$BIC, ICL = fit$criteria$ICL)
saveRDS(res, file.path(outdir, sprintf("%s_%s_%d_k%d.rds", label, dataset, seed, kmax)))
cat(label, dataset, seed, kmax, round(t, 1), "\n")
