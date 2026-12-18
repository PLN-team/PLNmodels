## Pre-selection of the merge candidates of PLNmixture(): pairs ranked by the distance between
## their means (current) or by the bound after an E-step without one of the two components
## (its weight given to the other one, no fit), then the first max_merge ones are tried
## Rscript merge.R <lib> <dataset> <seed> <kmax> <rank: dist|estep> <max_merge> <outdir>
args <- commandArgs(TRUE); lib <- args[1]; dataset <- args[2]; seed <- as.integer(args[3])
kmax <- as.integer(args[4]); rank_by <- args[5]; max_merge <- as.numeric(args[6]); outdir <- args[7]
suppressMessages(library(PLNmodels, lib.loc = lib))
RhpcBLASctl::blas_set_num_threads(1); options(mc.cores = 1)
ns <- asNamespace("PLNmodels")
MERGE <- new.env(); MERGE$log <- list(); MERGE$time_backward <- 0
options(mix.rank_by = rank_by, mix.max_merge = max_merge)
lse <- function(A) { m <- apply(A, 1, max); m + log(rowSums(exp(A - m))) }
ns$PLNmixturefamily$set("private", "remove_one_cluster", overwrite = TRUE, function(model, control) {
  ## all pairs are tried; cheap scores of each pair and its trial bound are logged
  t0 <- proc.time()[[3]]
  pairs <- combn(model$k, 2, simplify = FALSE)
  J <- sapply(model$components, function(comp) comp$loglik_vec); lp <- log(model$mixtureParam)
  drop_score <- function(keep, drop) { l <- lp; l[keep] <- log(exp(lp[keep]) + exp(lp[drop])); sum(lse(sweep(J[, -drop, drop = FALSE], 2, l[-drop], "+"))) }
  mu <- as.matrix(model$group_means)
  v  <- sapply(model$components, function(comp) Matrix::diag(comp$model_par$Sigma))   # p x k
  scores <- do.call(rbind, lapply(pairs, function(ij) {
    i <- ij[1]; j <- ij[2]; d <- mu[, i] - mu[, j]; vm <- (v[, i] + v[, j]) / 2
    data.frame(i = i, j = j,
      dist   = sum(d^2),
      scaled = sum(d^2) / mean(vm),
      bhat   = sum(d^2 / vm) / 8 + 0.5 * sum(log(vm) - 0.5 * log(v[, i]) - 0.5 * log(v[, j])),
      estep  = -max(drop_score(i, j), drop_score(j, i)),
      size   = min(exp(lp[i]), exp(lp[j])))
  }))
  candidates <- lapply(pairs, function(ij) model$merge(self$responses, self$offsets, ij[1], ij[2], control))
  config_fast <- control$config_optim; config_fast$maxit_out <- 2; config_fast$ftol_em <- max(config_fast$ftol_em, 1e-5)
  trials <- lapply(candidates, function(m) { m$optimize(self$responses, self$covariates, self$offsets, config_fast); m })
  scores$trial <- purrr::map_dbl(trials, "loglik")
  MERGE$log[[length(MERGE$log) + 1]] <- cbind(step = length(MERGE$log) + 1, k = model$k, scores)
  best_one <- trials[[which.max(scores$trial)]]
  best_one$optimize(self$responses, self$covariates, self$offsets, control$config_optim)
  MERGE$time_backward <- MERGE$time_backward + proc.time()[[3]] - t0
  best_one$prune()
})
data(list = dataset, package = "PLNmodels"); dat <- get(dataset)
if (dataset == "trichoptera") dat <- prepare_data(dat$Abundance, dat$Covariate)
set.seed(seed)
t <- system.time(fit <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = dat, clusters = seq_len(kmax),
                                   control = PLNmixture_param(trace = 0)))[["elapsed"]]
res <- list(
  models = data.frame(dataset = dataset, seed = seed, kmax = kmax, rank_by = rank_by, max_merge = max_merge,
                      time = t, time_merges = MERGE$time_backward, k = fit$clusters,
                      loglik = fit$criteria$loglik, BIC = fit$criteria$BIC),
  merges = cbind(data.frame(dataset = dataset, seed = seed, kmax = kmax, rank_by = rank_by, max_merge = max_merge),
                 do.call(rbind, MERGE$log)))
saveRDS(res, file.path(outdir, sprintf("%s_%d_k%d_%s_m%g.rds", dataset, seed, kmax, rank_by, max_merge)))
cat(dataset, seed, kmax, rank_by, max_merge, round(t, 1), "s, merges", round(MERGE$time_backward, 1), "s\n")
