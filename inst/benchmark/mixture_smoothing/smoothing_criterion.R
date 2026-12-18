## Criterion of the smoothing of PLNmixture(): candidates ranked and slots replaced by the bound
## (ELBO, current) or by the ICL (as missSBM); real data sets and simulated mixtures (true K = 4)
## Rscript crit.R <lib> <dataset> <seed> <kmax> <crit: elbo|icl> <outdir>
args <- commandArgs(TRUE); lib <- args[1]; dataset <- args[2]; seed <- as.integer(args[3])
kmax <- as.integer(args[4]); crit <- args[5]; outdir <- args[6]
suppressMessages(library(PLNmodels, lib.loc = lib))
RhpcBLASctl::blas_set_num_threads(1); options(mc.cores = 1)
ns <- asNamespace("PLNmodels"); gen <- ns$PLNmixturefamily
options(mix.crit = crit)
## icl: former ICL (with the latent entropy); iclc: classical ICL (within a slot, the bound minus the
## entropy of the clustering, the penalty being the same)
score <- function(m) switch(getOption("mix.crit"), icl = m$ICL, iclc = m$loglik - m$entropy_clustering, m$loglik)
gen$set("private", "better", overwrite = TRUE, function(candidate, model) {
  score(candidate) > score(model) + 1e-4 * abs(score(model))
})
gen$set("private", "best_per_slot", overwrite = TRUE, function(starts) {
  lapply(seq_along(self$clusters), function(i) {
    models <- lapply(starts, `[[`, i); models[[which.max(sapply(models, score))]]
  })
})
gen$set("private", "best_candidate", overwrite = TRUE, function(candidates, control) {
  config_fast <- control$config_optim; config_fast$maxit_out <- 2; config_fast$ftol_em <- max(config_fast$ftol_em, 1e-5)
  trials <- lapply(candidates, function(model) { model$optimize(self$responses, self$covariates, self$offsets, config_fast); model })
  best_one <- trials[[which.max(sapply(trials, score))]]
  best_one$optimize(self$responses, self$covariates, self$offsets, control$config_optim)
  best_one$prune()
})
z <- NULL
if (grepl("^sim", dataset)) {
  s <- readRDS("sims.rds")[[as.integer(sub("sim", "", dataset))]]
  dat <- data.frame(row.names = seq_len(nrow(s$Y))); dat$Abundance <- s$Y; dat$O <- s$O; z <- s$z
  form <- Abundance ~ 1 + offset(O)
} else {
  data(list = dataset, package = "PLNmodels"); dat <- get(dataset)
  if (dataset == "trichoptera") dat <- prepare_data(dat$Abundance, dat$Covariate)
  form <- Abundance ~ 1 + offset(log(Offset))
}
set.seed(seed)
t <- system.time(fit <- PLNmixture(form, data = dat, clusters = seq_len(kmax), control = PLNmixture_param(trace = 0)))[["elapsed"]]
ari <- if (is.null(z)) NA else sapply(fit$models, function(m) aricode::ARI(m$memberships, z))
res <- data.frame(dataset = dataset, seed = seed, kmax = kmax, crit = crit, time = t, k = fit$clusters,
                  loglik = fit$criteria$loglik, BIC = fit$criteria$BIC, ICL = fit$criteria$ICL,
                  entropy_cl = sapply(fit$models, function(m) m$entropy_clustering), ARI = ari)
saveRDS(res, file.path(outdir, sprintf("%s_%d_k%d_%s.rds", dataset, seed, kmax, crit)))
cat(dataset, seed, kmax, crit, round(t, 1), "s; k BIC", fit$getBestModel("BIC")$k, "k ICL", fit$getBestModel("ICL")$k, "\n")
