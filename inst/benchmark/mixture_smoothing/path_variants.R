## Variants of the PLNmixture path (study of 18/12/2026, results in path_variants.rds), on top of
## the version of PR #221 (99cf7cf8), whose methods are overridden here
## Rscript path_variants.R <lib> <dataset> <seed> <init> <dirty> <max_merge> <kmax> <outdir> <it_smooth> <tol> [<chain>]
##   init      : kmeansD (kmeans on the distances between the variational distributions, the former
##               default), ward (init_cl = "ward.D2"), kmeansM (kmeans on the latent positions),
##               chain (every slot starts at k = 1: the first forward pass builds a chain of splits),
##               multi (best per slot, before the smoothing, of kmeansD and kmeansM)
##   dirty     : 1 = a slot is a source of candidates only if its model changed since it last was one
##   max_merge : number of merge candidates (pairs with the closest means)
##   it_smooth : maximal number of passes
##   tol       : a candidate replaces a model if its bound is larger by more than tol * |bound|
##   chain     : with kmeansM or multi, 1 = propose a chain of splits from the first slot before the passes
## Grids (column grid of the results; 3 seeds, trichoptera / barents / oaks, clusters = 1:kmax):
##   A: kmax 6, the four inits x dirty, tol 1e-4, 20 passes; and the PR (kmeansD, 5 passes, tol 0)
##   B: kmax 10, kmeansD + dirty, max_merge 3, 5, 10, 45      C: kmax 6, kmeansM + chain, dirty 0 / 1
##   D: kmax 10, kmeansM + chain + dirty, max_merge 5, 10, 20, 45
##   E: kmax 10, PR, kmeansD, kmeansM (dirty 0 / 1), kmeansM + chain, chain     F: multi + chain, kmax 6 / 10
args <- commandArgs(TRUE)
lib <- args[1]; dataset <- args[2]; seed <- as.integer(args[3]); init <- args[4]
dirty <- as.logical(as.integer(args[5])); max_merge <- as.numeric(args[6]); kmax <- as.integer(args[7])
outdir <- args[8]; it_smooth <- as.integer(args[9]); tol <- as.numeric(args[10])
suppressMessages(library(PLNmodels, lib.loc = lib))
RhpcBLASctl::blas_set_num_threads(1); options(mc.cores = 1)
ns <- asNamespace("PLNmodels")
STATS <- new.env(); STATS$trials <- 0L; STATS$passes <- list()
options(mix.max_merge = max_merge, mix.dirty = dirty, mix.tol = tol)

gen <- ns$PLNmixturefamily
## count the trial fits
orig_best <- gen$private_methods$best_candidate
gen$set("private", "best_candidate", overwrite = TRUE, function(candidates, control) {
  STATS$trials <- STATS$trials + length(candidates)
  config_fast <- control$config_optim
  config_fast$maxit_out <- 2
  trials <- parallel::mclapply(candidates, function(model) {
    model$optimize(self$responses, self$covariates, self$offsets, config_fast)
    model
  }, mc.cores = getOption("mc.cores", 1L))
  best_one <- trials[[which.max(purrr::map_dbl(trials, "loglik"))]]
  best_one$optimize(self$responses, self$covariates, self$offsets, control$config_optim)
  best_one$prune()
})
gen$set("private", "remove_one_cluster", overwrite = TRUE, function(model, control, max_merge = getOption("mix.max_merge", 30)) {
  pairs <- combn(model$k, 2, simplify = FALSE)
  if (length(pairs) > max_merge) {
    mu <- as.matrix(model$group_means)
    distance <- purrr::map_dbl(pairs, function(ij) sum((mu[, ij[1]] - mu[, ij[2]])^2))
    pairs <- pairs[order(distance)[seq_len(max_merge)]]
  }
  candidates <- lapply(pairs, function(ij) model$merge(self$responses, self$offsets, ij[1], ij[2], control))
  private$best_candidate(candidates, control)
})
## smoothing with an optional "dirty" flag per slot, and a log of each pass
gen$set("public", "smooth", overwrite = TRUE, function(control) {
  dirty <- getOption("mix.dirty", FALSE); tol <- getOption("mix.tol", 0)
  better <- function(new, old) new$loglik > old$loglik + tol * abs(old$loglik)
  K <- length(self$clusters)
  alt <- getOption("mix.alt")
  if (!is.null(alt)) for (idx in seq_len(K)) if (better(alt[[idx]], self$models[[idx]])) self$models[[idx]] <- alt[[idx]]$clone(deep = TRUE)
  if (isTRUE(getOption("mix.chain"))) {
    t0 <- proc.time()[[3]]; tr0 <- STATS$trials; ll0 <- sum(sapply(self$models, function(m) m$loglik))
    chain <- self$models[[1]]$prune()
    for (idx in seq_len(K)[-1]) {
      while (!is.null(chain) && chain$k < self$clusters[idx]) {
        k_before <- chain$k
        chain <- private$add_one_cluster(chain, control)
        if (!is.null(chain) && chain$k <= k_before) chain <- NULL
      }
      if (is.null(chain)) break
      if (chain$k == self$clusters[idx] && better(chain, self$models[[idx]])) self$models[[idx]] <- chain
    }
    STATS$chain <- data.frame(time_chain = proc.time()[[3]] - t0, trials_chain = STATS$trials - tr0,
                              gain_chain = sum(sapply(self$models, function(m) m$loglik)) - ll0)
  }
  todo_fwd <- todo_bwd <- rep(TRUE, K)
  for (i in seq_len(control$config_optim$it_smooth)) {
    t0 <- proc.time()[[3]]; tr0 <- STATS$trials
    ll0 <- sum(sapply(self$models, function(m) m$loglik))
    improved <- FALSE
    if (control$smoothing %in% c("backward", "both")) {
      for (idx in rev(seq_len(K)[-1])) {
        if (dirty && !todo_bwd[idx]) next
        todo_bwd[idx] <- FALSE
        target_k <- self$clusters[idx - 1]
        candidate <- self$models[[idx]]$prune()
        while (candidate$k > target_k) candidate <- private$remove_one_cluster(candidate, control)
        if (candidate$k != target_k) next
        if (better(candidate, self$models[[idx - 1]])) {
          self$models[[idx - 1]] <- candidate; improved <- TRUE
          todo_fwd[idx - 1] <- todo_bwd[idx - 1] <- TRUE
        }
      }
    }
    if (control$smoothing %in% c("forward", "both")) {
      for (idx in head(seq_len(K), -1)) {
        if (dirty && !todo_fwd[idx]) next
        todo_fwd[idx] <- FALSE
        target_k <- self$clusters[idx + 1]
        candidate <- self$models[[idx]]$prune()
        while (!is.null(candidate) && candidate$k < target_k) {
          k_before <- candidate$k
          candidate <- private$add_one_cluster(candidate, control)
          if (!is.null(candidate) && candidate$k <= k_before) candidate <- NULL
        }
        if (is.null(candidate) || candidate$k != target_k) next
        if (better(candidate, self$models[[idx + 1]])) {
          self$models[[idx + 1]] <- candidate; improved <- TRUE
          todo_fwd[idx + 1] <- todo_bwd[idx + 1] <- TRUE
        }
      }
    }
    STATS$passes[[i]] <- data.frame(pass = i, time = proc.time()[[3]] - t0, trials = STATS$trials - tr0,
                                    gain = sum(sapply(self$models, function(m) m$loglik)) - ll0)
    if (!improved) break
  }
})

data(list = dataset, package = "PLNmodels"); dat <- get(dataset)
if (dataset == "trichoptera") dat <- prepare_data(dat$Abundance, dat$Covariate)
clusters <- seq_len(kmax)
n <- nrow(dat$Abundance)
init_cl <- switch(init,
  kmeansD = "kmeans",
  ward    = "ward.D2",
  kmeansM = , multi = {
    pln <- PLN(Abundance ~ 1 + offset(log(Offset)), data = dat, control = PLN_param(trace = 0))
    set.seed(seed)
    lapply(clusters, function(k) kmeans(pln$latent_pos, centers = k, nstart = 30)$cluster)
  },
  chain   = rep(list(rep(1L, n)), kmax)
)
if (init %in% c("kmeansM", "multi")) options(mix.chain = as.logical(as.integer(args[11])))
t_alt <- 0
if (init == "multi") {
  set.seed(seed)
  t_alt <- system.time(alt <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = dat, clusters = clusters,
                       control = PLNmixture_param(trace = 0, smoothing = "none")))[["elapsed"]]
  options(mix.alt = alt$models)
  init <- if (isTRUE(getOption("mix.chain"))) "multi_chain" else "multi"
} else if (isTRUE(getOption("mix.chain"))) init <- "kmeansM_chain"

set.seed(seed)
ctrl <- PLNmixture_param(trace = 0, init_cl = init_cl, config_optim = list(it_smooth = it_smooth))
ctrl0 <- ctrl; ctrl0$smoothing <- "none"
## initial fits alone (same seed), to measure the starting point
t_init <- system.time(fit0 <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = dat, clusters = clusters,
                                        control = ctrl0))[["elapsed"]]
set.seed(seed)
STATS$trials <- 0L; STATS$passes <- list()
t_all <- system.time(fit <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = dat, clusters = clusters,
                                       control = ctrl))[["elapsed"]]
passes <- do.call(rbind, STATS$passes)
tag <- data.frame(dataset = dataset, seed = seed, init = init, dirty = dirty, max_merge = max_merge, kmax = kmax,
                  it_smooth = it_smooth, tol = tol)
res <- list(
  models = cbind(tag, k = fit$clusters, loglik_init = fit0$criteria$loglik, loglik = fit$criteria$loglik,
                 BIC = fit$criteria$BIC, ICL = fit$criteria$ICL),
  passes = cbind(tag, passes),
  summary = cbind(tag, time_init = t_init, time_all = t_all + t_alt, trials = STATS$trials, npass = nrow(passes),
                  k_BIC = fit$getBestModel("BIC")$k, k_ICL = fit$getBestModel("ICL")$k,
                  sum_loglik = sum(fit$criteria$loglik),
                  if (is.null(STATS$chain)) data.frame(time_chain = 0, trials_chain = 0, gain_chain = 0) else STATS$chain)
)
saveRDS(res, file.path(outdir, sprintf("%s_%d_%s_d%d_m%g_k%d_it%d_tol%g.rds", dataset, seed, init, dirty, max_merge, kmax, it_smooth, tol)))
cat(dataset, seed, init, dirty, max_merge, kmax, ": t_init", round(t_init, 1), "t_all", round(t_all, 1),
    "passes", nrow(passes), "trials", STATS$trials, "k_BIC", res$summary$k_BIC, "\n")
