## Ridge penalty on the group means: kappa = 0 vs 0.01 (default), default covariance model,
## datasets of default_bench.R
suppressMessages(library(PLNmodels, lib.loc = commandArgs(TRUE)[1]))
RhpcBLASctl::blas_set_num_threads(1)
data(trichoptera); data(barents); data(mollusk); data(oaks)
tri <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
mol <- suppressWarnings(prepare_data(mollusk$Abundance, mollusk$Covariate))
count <- round(exp(as.matrix(iris[, 1:4])))
iri <- suppressWarnings(prepare_data(count, data.frame(Species = iris$Species), offset = "none"))
cases <- list(trichoptera = list(data = tri, truth = NULL), barents = list(data = barents, truth = NULL),
              mollusk = list(data = mol, truth = mol$site), oaks = list(data = oaks, truth = oaks$tree),
              iris = list(data = iri, truth = iris$Species))
## simulations: 4 components fitted on barents with each generative covariance model
depths <- rowSums(barents$Abundance)
simulate <- function(fit, r) {
  set.seed(r); mu <- as.matrix(fit$group_means); p <- nrow(mu)
  n <- 150; z <- sample(4, n, replace = TRUE, prob = fit$mixtureParam)
  Y <- matrix(0L, n, p); O <- matrix(0, n, p)
  for (k in 1:4) {
    idx <- which(z == k); if (!length(idx)) next
    y <- rPLN(length(idx), mu = mu[, k], Sigma = as.matrix(fit$model_par$Sigma[[k]]), depths = sample(depths, length(idx), replace = TRUE))
    Y[idx, ] <- y; O[idx, ] <- attr(y, "offsets")
  }
  colnames(Y) <- paste0("sp", 1:p)
  d <- data.frame(row.names = 1:n); d$Abundance <- Y; d$Offset <- exp(O)
  list(data = d, truth = z)
}
for (gen in c("spherical", "diagonal", "diagonal_shared", "diagonal_proportional")) {
  set.seed(42)
  ## the generators of default_bench.R (no ridge penalty): same simulated data
  fit <- getModel(PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = barents, clusters = 4,
                             control = PLNmixture_param(covariance = gen, trace = 0, config_optim = list(ridge = 0))), 4)
  for (r in 1:3) cases[[paste0("sim_", gen, "_", r)]] <- simulate(fit, r)
}
grid <- expand.grid(case = names(cases), ridge = c(0, 0.01), stringsAsFactors = FALSE)
## longest first
grid <- grid[order(-(grid$case == "oaks"), -(grid$case == "mollusk")), ]
res <- parallel::mclapply(seq_len(nrow(grid)), function(g) tryCatch({
  cs <- cases[[grid$case[g]]]
  f <- if (grid$case[g] == "iris") Abundance ~ 1 else Abundance ~ 1 + offset(log(Offset))
  set.seed(1); t0 <- proc.time()[3]
  fam <- eval(bquote(PLNmixture(.(f), data = cs$data, clusters = 1:8,
                                control = PLNmixture_param(trace = 0, config_optim = list(ridge = grid$ridge[g])))))
  data.frame(grid[g, ], k = fam$clusters, loglik = sapply(fam$models, `[[`, "loglik"),
             BIC = sapply(fam$models, `[[`, "BIC"), ICL = sapply(fam$models, `[[`, "ICL"),
             ARI = if (is.null(cs$truth)) NA else sapply(fam$models, function(m) aricode::ARI(m$memberships, cs$truth)),
             ## iterations of the final polish, lowest group mean
             polish = sapply(fam$models, function(m) m$optim_par$outer_iterations),
             min_mu = sapply(fam$models, function(m) min(sapply(m$components, function(C) min(C$model_par$B)))),
             time = proc.time()[3] - t0)
}, error = function(e) { message(paste(grid[g, ], collapse = " "), ": ", conditionMessage(e)); NULL }), mc.cores = 4)
saveRDS(do.call(rbind, res), "ridge_bench.rds")
