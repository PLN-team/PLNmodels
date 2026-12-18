## Inner tolerance of the PLN components (ftol_em) along the path of PLNmixture(): during the
## trials of the candidates only, or everywhere; every final model is then polished
## (ftol_em = 1e-7, ftol_out = 1e-6, maxit_out = 200), polish included in the time
## Rscript inner.R <lib> <dataset> <seed> <kmax> <ftol_em global> <ftol_em trials> <outdir>
args <- commandArgs(TRUE); lib <- args[1]; dataset <- args[2]; seed <- as.integer(args[3])
kmax <- as.integer(args[4]); g_em <- as.numeric(args[5]); t_em <- as.numeric(args[6]); outdir <- args[7]
suppressMessages(library(PLNmodels, lib.loc = lib))
RhpcBLASctl::blas_set_num_threads(1); options(mc.cores = 1)
ns <- asNamespace("PLNmodels")
options(mix.trial_ftol_em = t_em)
ns$PLNmixturefamily$set("private", "best_candidate", overwrite = TRUE, function(candidates, control) {
  config_fast <- control$config_optim
  config_fast$maxit_out <- 2
  config_fast$ftol_em <- getOption("mix.trial_ftol_em")
  trials <- parallel::mclapply(candidates, function(model) {
    model$optimize(self$responses, self$covariates, self$offsets, config_fast)
    model
  }, mc.cores = getOption("mc.cores", 1L))
  best_one <- trials[[which.max(purrr::map_dbl(trials, "loglik"))]]
  best_one$optimize(self$responses, self$covariates, self$offsets, control$config_optim)
  best_one$prune()
})
data(list = dataset, package = "PLNmodels"); dat <- get(dataset)
if (dataset == "trichoptera") dat <- prepare_data(dat$Abundance, dat$Covariate)
ctrl <- PLNmixture_param(trace = 0, config_optim = list(ftol_em = g_em))
set.seed(seed)
t <- system.time(fit <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = dat, clusters = seq_len(kmax),
                                   control = ctrl))[["elapsed"]]
ll <- sapply(fit$models, function(m) m$loglik)
cfg <- ctrl$config_optim; cfg$ftol_em <- 1e-7; cfg$ftol_out <- 1e-6; cfg$maxit_out <- 200
t_pol <- system.time(for (m in fit$models) m$optimize(fit$responses, fit$covariates, fit$offsets, cfg))[["elapsed"]]
llp <- sapply(fit$models, function(m) m$loglik)
pen <- fit$criteria$loglik - fit$criteria$BIC
res <- data.frame(dataset = dataset, seed = seed, kmax = kmax, g_em = g_em, t_em = t_em, time = t, time_polish = t_pol,
                  k = fit$clusters, loglik = ll, loglik_polished = llp, BIC_polished = llp - pen)
saveRDS(res, file.path(outdir, sprintf("%s_%d_k%d_g%g_t%g.rds", dataset, seed, kmax, g_em, t_em)))
cat(dataset, seed, kmax, g_em, t_em, round(t, 1), "+", round(t_pol, 1), "s\n")
