## Oaks-like simulations: species often absent but abundant when present, whose absences
## follow hidden groups of samples that also shift the means of other species. On the
## oaks data, such semi-degenerate species (latent variance 10 to 100) alternate between a
## hub and an isolated node along the penalty path, and the criteria oscillate.
##   - n = p = 100 (or n = 200), offsets with sd 1 on the log scale;
##   - 8 sporadic species: present only in one of 3 hidden groups, with probability q there,
##     mean log-count raised by 2;
##   - the hidden groups shift the means of 30 % of the other species (sd `shift`), or not;
##   - graphs erdos and hub, as in ../frozen_scale/.
## The fits ignore the hidden groups. Variants as in sim_scale_ratchet.R, for PLNnetwork,
## and ref / long / ratchet for ZIPLNnetwork.
##
##   Rscript sim_oakslike.R <model: PLNnetwork | ZIPLNnetwork> [n_rep] [cores]
## Results in sim_oakslike_<model>.rds. Run from this directory, or set PLNMODELS_PATH.
suppressMessages(devtools::load_all(Sys.getenv("PLNMODELS_PATH", "../../.."), quiet = TRUE))
RhpcBLASctl::blas_set_num_threads(1); RhpcBLASctl::omp_set_num_threads(1)
args  <- commandArgs(TRUE)
model <- if (length(args)) args[1] else "PLNnetwork"
n_rep <- if (length(args) > 1) as.integer(args[2]) else 20
cores <- if (length(args) > 2) as.integer(args[3]) else 14
old_maxit <- if (model == "ZIPLNnetwork") 50 else 20
variants <- list(
  ref           = list(maxit_out = old_maxit, ratchet = FALSE, threshold = 100),
  long          = list(maxit_out = 200,       ratchet = FALSE, threshold = 100),
  long_thr30    = list(maxit_out = 200,       ratchet = FALSE, threshold = 30),
  ratchet       = list(maxit_out = 200,       ratchet = TRUE,  threshold = 100, rthr = 0),
  ratchet_thr30 = list(maxit_out = 200,       ratchet = TRUE,  threshold = 30, rthr = 0),
  ## targeted ratchet: only for the species whose latent variance exceeded rthr
  ## (rthr = 0, as in `ratchet`: the ratchet for all the species)
  ratchet_t5    = list(maxit_out = 200,       ratchet = TRUE,  threshold = 100, rthr = 5),
  ratchet_t10   = list(maxit_out = 200,       ratchet = TRUE,  threshold = 100, rthr = 10),
  ratchet_thr30_t5  = list(maxit_out = 200,   ratchet = TRUE,  threshold = 30, rthr = 5),
  ratchet_thr30_t10 = list(maxit_out = 200,   ratchet = TRUE,  threshold = 30, rthr = 10),
  ## the defaults of PR #213 (NULL: the default of the package), and with scale_refit
  default       = list(maxit_out = 200,       ratchet = TRUE),
  refit         = list(maxit_out = 200,       ratchet = TRUE,  refit = TRUE),
  refit_only    = list(maxit_out = 200,       ratchet = FALSE, refit = TRUE)
)
## optional 4th argument: the variants to run, comma-separated, results then in
## sim_oakslike_<model>_<variants>.rds
chosen <- if (length(args) > 3) strsplit(args[4], ",")[[1]] else if (model == "ZIPLNnetwork") c("ref", "long", "ratchet") else names(variants)[1:5]
variants <- variants[chosen]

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
  if (!is.null(v$threshold)) { old <- options(PLNmodels.latent_variance_threshold = v$threshold); on.exit(options(old)) }
  ## the NULL entries are left to the defaults of the package
  co <- Filter(Negate(is.null), list(maxit_out = v$maxit_out, scale_ratchet = v$ratchet, floor_threshold = v$threshold,
                                     ratchet_threshold = v$rthr, scale_refit = v$refit))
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
saveRDS(res, paste0("sim_oakslike_", model, if (length(args) > 3) paste0("_", gsub(",", "-", args[4])), ".rds"))
cat(model, ":", nrow(designs), "configurations x", n_rep, "replicates;", nrow(res), "rows;", sum(!is.na(res$error)), "errors\n")
