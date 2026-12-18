## Influence of ftol_out on PLNmixture() (defaults otherwise): bound, iterations, time, selection;
## every final model is then polished (ftol_out = 1e-6, maxit_out = 200) to measure how far from
## convergence it was stopped
## Rscript ftol.R <lib> <dataset> <seed> <kmax> <ftol_out> <maxit_out> <outdir>
args <- commandArgs(TRUE); lib <- args[1]; dataset <- args[2]; seed <- as.integer(args[3])
kmax <- as.integer(args[4]); ftol <- as.numeric(args[5]); maxit <- as.integer(args[6]); outdir <- args[7]
suppressMessages(library(PLNmodels, lib.loc = lib))
RhpcBLASctl::blas_set_num_threads(1); options(mc.cores = 1)
data(list = dataset, package = "PLNmodels"); dat <- get(dataset)
if (dataset == "trichoptera") dat <- prepare_data(dat$Abundance, dat$Covariate)
ctrl <- PLNmixture_param(trace = 0, config_optim = list(ftol_out = ftol, maxit_out = maxit))
set.seed(seed)
t <- system.time(fit <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = dat, clusters = seq_len(kmax),
                                   control = ctrl))[["elapsed"]]
iters <- sapply(fit$models, function(m) m$optim_par$outer_iterations)
## polish
cfg <- ctrl$config_optim; cfg$ftol_out <- 1e-6; cfg$maxit_out <- 200
ll <- sapply(fit$models, function(m) m$loglik)
t_pol <- system.time(for (m in fit$models) m$optimize(fit$responses, fit$covariates, fit$offsets, cfg))[["elapsed"]]
res <- data.frame(dataset = dataset, seed = seed, kmax = kmax, ftol = ftol, maxit = maxit, time = t, time_polish = t_pol,
                  k = fit$clusters, loglik = ll, BIC = fit$criteria$BIC, iterations = iters,
                  loglik_polished = sapply(fit$models, function(m) m$loglik),
                  iterations_polish = sapply(fit$models, function(m) m$optim_par$outer_iterations))
saveRDS(res, file.path(outdir, sprintf("%s_%d_k%d_ftol%g_maxit%d.rds", dataset, seed, kmax, ftol, maxit)))
cat(dataset, seed, kmax, ftol, maxit, round(t, 1), "s; max iter", max(iters), "\n")
