## Oaks-like simulations (designs of sim_oakslike.R) with the scale of the penalty fixed at
## the inception (see inception_proto.R): variants default (ratchet + refit), none (#208
## alone), inception (scale of the inception for all the species) and detect (scale of the
## inception for the species whose latent variance in the inception exceeds 5, scale of the
## start of each fit for the others), for PLNnetwork and ZIPLNnetwork.
##
##   Rscript sim_oakslike_inception.R <model: PLNnetwork | ZIPLNnetwork> [n_rep] [cores]
## Results in sim_oakslike_inception_<model>.rds (about 5 minutes for PLNnetwork, 10 for
## ZIPLNnetwork, on 14 cores). Run from this directory, or set PLNMODELS_PATH.
suppressMessages(devtools::load_all(Sys.getenv("PLNMODELS_PATH", "../../.."), quiet = TRUE))
source("inception_proto.R")
RhpcBLASctl::blas_set_num_threads(1); RhpcBLASctl::omp_set_num_threads(1)
args  <- commandArgs(TRUE)
model <- if (length(args)) args[1] else "PLNnetwork"
n_rep <- if (length(args) > 1) as.integer(args[2]) else 20
cores <- if (length(args) > 2) as.integer(args[3]) else 14
old_maxit <- if (model == "ZIPLNnetwork") 50 else 20
variants <- proto_variants[c("default", "none", "inception", "detect")]
graph <- function(type, p) {
  A <- matrix(0, p, p)
  if (type == "erdos") {
    A[upper.tri(A)] <- rbinom(p * (p - 1) / 2, 1, 2 / (p - 1))
  } else {
    A <- as.matrix(igraph::as_adjacency_matrix(igraph::sample_pa(p, m = 1, directed = FALSE)))
    A[lower.tri(A)] <- 0
  }
  A + t(A)
}

simulate <- function(cfg, seed) {
  set.seed(seed)
  n <- cfg$n; p <- cfg$p; k <- 8
  A <- graph(cfg$graph, p)
  Omega <- 0.5 * A * matrix(sample(c(-1, 1), p * p, replace = TRUE), p, p)
  Omega[lower.tri(Omega)] <- t(Omega)[lower.tri(Omega)]
  diag(Omega) <- rowSums(abs(Omega)) + 0.1
  Sigma <- cov2cor(solve(Omega))
  mu <- runif(p, 0, 3); spor <- sample(p, k); mu[spor] <- mu[spor] + 2
  group <- sample(rep(1:3, length.out = n))
  shifted <- sample(setdiff(seq_len(p), spor), round(0.3 * p))
  G <- matrix(0, 3, p); G[, shifted] <- rnorm(3 * length(shifted), 0, cfg$shift)
  O <- rnorm(n, 0, 1)
  Z <- matrix(rnorm(n * p), n, p) %*% chol(Sigma) + matrix(mu, n, p, byrow = TRUE) + O + G[group, ]
  Y <- matrix(rpois(n * p, exp(Z)), n, p, dimnames = list(paste0("s", 1:n), paste0("sp", 1:p)))
  for (j in spor) { home <- sample(3, 1); Y[group != home | runif(n) > cfg$q, j] <- 0 }
  list(Y = Y, O = O, truth = A == 1, sporadic = spor)
}

fit <- function(sim, variant) {
  v <- variants[[variant]]
  proto_reset(v$mode)
  co <- list(scale_ratchet = v$ratchet, scale_refit = v$refit)
  n <- nrow(sim$Y)
  d <- suppressMessages(prepare_data(sim$Y, data.frame(u = rep(1, n), row.names = rownames(sim$Y)), offset = "none"))
  d$Offset <- matrix(sim$O, n, ncol(sim$Y))
  if (model == "ZIPLNnetwork")
    suppressWarnings(ZIPLNnetwork(Abundance ~ 1 + offset(Offset), d, control = ZIPLNnetwork_param(trace = 0, min_ratio = 0.2, config_optim = co)))
  else
    suppressWarnings(PLNnetwork(Abundance ~ 1 + offset(Offset), d, control = PLNnetwork_param(trace = 0, min_ratio = 0.2, config_optim = co)))
}

evaluate <- function(nets, sim) {
  p <- ncol(sim$Y)
  clean <- setdiff(seq_len(p), sim$sporadic)
  up <- upper.tri(matrix(0, length(clean), length(clean)))
  truth <- sim$truth[clean, clean][up]
  crit <- nets$criteria
  per_model <- t(sapply(nets$models, function(m) {
    A <- as.matrix(m$model_par$Omega) != 0; diag(A) <- FALSE
    est <- A[clean, clean][up]
    c(tp = sum(est & truth), n_clean = sum(est), n_edges = sum(A) / 2,
      spor_edges = sum(A) / 2 - sum(A[clean, clean]) / 2, spor_degree = max(colSums(A)[sim$sporadic]))
  }))
  prec <- per_model[, "tp"] / pmax(per_model[, "n_clean"], 1); rec <- per_model[, "tp"] / max(sum(truth), 1)
  f1 <- ifelse(prec + rec > 0, 2 * prec * rec / (prec + rec), 0)
  n_true <- sum(sim$truth[clean, clean]) / 2
  s <- which.min(abs(per_model[, "n_edges"] - n_true))
  bic <- crit$BIC; b <- which.max(bic); e <- which.max(crit$EBIC)
  o <- order(rec, -prec); aupr <- sum(diff(c(0, rec[o])) * prec[o])
  latvar <- sapply(nets$models, function(m) diag(as.matrix(m$model_par$Sigma))[sim$sporadic])
  data.frame(maxF1 = max(f1), F1_size = f1[s], F1_BIC = f1[b], F1_EBIC = f1[e], AUPR = aupr,
             edges_BIC = per_model[b, "n_edges"], edges_true = n_true,
             spor_share_BIC = if (per_model[b, "n_edges"] > 0) per_model[b, "spor_edges"] / per_model[b, "n_edges"] else NA,
             spor_degree_BIC = per_model[b, "spor_degree"], spor_degree_path = max(per_model[, "spor_degree"]),
             spor_var_median = median(latvar), spor_var_max = max(latvar),
             BIC_excess = { v <- bic[is.finite(bic)]; sum(abs(diff(v))) - (2 * max(v) - v[1] - v[length(v)]) },
             BIC_turns = { dd <- sign(diff(bic)); dd <- dd[!is.na(dd) & dd != 0]; sum(diff(dd) != 0) },
             edge_drops = sum(diff(per_model[, "n_edges"]) < 0),
             unconverged = sum(sapply(nets$models, function(m) isFALSE(m$optim_par$converged))),
             floored = length(unique(unlist(lapply(nets$models, function(m) m$floored_species)))),
             turns = sum(sapply(nets$models, function(m) m$optim_par$iterations)))
}

designs <- expand.grid(graph = c("erdos", "hub"), q = c(0.3, 0.7), shift = c(0, 1), n = c(100, 200), p = 100,
                       stringsAsFactors = FALSE)
tasks <- expand.grid(cfg = seq_len(nrow(designs)), seed = seq_len(n_rep))
run <- function(i) {
  cfg <- as.list(designs[tasks$cfg[i], ]); seed <- tasks$seed[i]
  sim <- simulate(cfg, seed)
  do.call(rbind, lapply(names(variants), function(variant) {
    tt <- system.time(nets <- tryCatch(fit(sim, variant), error = function(e) conditionMessage(e)))[3]
    if (is.character(nets)) return(data.frame(as.data.frame(cfg), seed = seed, variant = variant, error = nets))
    data.frame(as.data.frame(cfg), seed = seed, variant = variant, evaluate(nets, sim), time = unname(tt), error = NA_character_)
  }))
}
out <- parallel::mclapply(seq_len(nrow(tasks)), run, mc.cores = cores, mc.preschedule = FALSE)
failed <- vapply(out, function(x) inherits(x, "try-error") || is.null(x), logical(1))
if (any(failed)) cat(sum(failed), "tasks failed:", as.character(out[[which(failed)[1]]]), "\n")
res <- dplyr::bind_rows(out[!failed])
saveRDS(res, paste0("sim_oakslike_inception_", model, ".rds"))
cat(model, ":", nrow(designs), "configurations x", n_rep, "replicates;", nrow(res), "rows;", sum(!is.na(res$error)), "errors\n")
