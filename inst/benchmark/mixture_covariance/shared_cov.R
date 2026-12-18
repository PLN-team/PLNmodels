suppressMessages(library(PLNmodels, lib.loc = commandArgs(TRUE)[1]))
RhpcBLASctl::blas_set_num_threads(1)
## real data sets (with a reference partition when one is natural)
data(trichoptera); data(barents); data(mollusk); data(oaks)
oak <- oaks
tri <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
mol <- prepare_data(mollusk$Abundance, mollusk$Covariate)
count <- round(exp(as.matrix(iris[, 1:4])))
iri <- suppressWarnings(prepare_data(count, data.frame(Species = iris$Species), offset = "none"))
real <- list(trichoptera = list(data = tri, truth = NULL), barents = list(data = barents, truth = NULL),
             mollusk = list(data = mol, truth = mol$site), iris = list(data = iri, truth = iris$Species), oaks = list(data = oak, truth = oaks$tree))
## simulations: 4 components from barents, spherical (former sims) and diagonal
set.seed(42)
fit_d <- getModel(PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = barents, clusters = 4,
                             control = PLNmixture_param(covariance = "diagonal", trace = 0)), 4)
fit_s <- getModel(PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = barents, clusters = 4,
                             control = PLNmixture_param(covariance = "spherical", trace = 0)), 4)
depths <- rowSums(barents$Abundance)
simulate <- function(fit, r) {
  set.seed(r); mu <- as.matrix(fit$group_means); p <- nrow(mu)
  n <- 150; z <- sample(4, n, replace = TRUE, prob = fit$mixtureParam)
  Y <- matrix(0L, n, p); O <- matrix(0, n, p)
  for (k in 1:4) {
    idx <- which(z == k); if (!length(idx)) next
    y <- rPLN(length(idx), mu = mu[, k], Sigma = as.matrix(fit$components[[k]]$model_par$Sigma), depths = sample(depths, length(idx), replace = TRUE))
    Y[idx, ] <- y; O[idx, ] <- attr(y, "offsets")
  }
  colnames(Y) <- paste0("sp", 1:p)
  d <- data.frame(row.names = 1:n); d$Abundance <- Y; d$Offset <- exp(O)
  list(data = d, truth = z)
}
sims <- c(setNames(lapply(1:5, function(r) simulate(fit_s, r)), paste0("sim_spherical_", 1:5)),
          setNames(lapply(1:5, function(r) simulate(fit_d, r)), paste0("sim_diagonal_", 1:5)))
cases <- c(real, sims)
grid <- expand.grid(case = names(cases), covariance = c("spherical_shared", "diagonal_shared", "full_shared"), stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(grid)), function(g) tryCatch({
  cs <- cases[[grid$case[g]]]
  f <- if (grid$case[g] == "iris") Abundance ~ 1 else Abundance ~ 1 + offset(log(Offset))
  set.seed(1); t0 <- proc.time()[3]
  fam <- eval(bquote(PLNmixture(.(f), data = cs$data, clusters = 1:8, control = PLNmixture_param(covariance = grid$covariance[g], trace = 0))))
  data.frame(grid[g, ], k = fam$clusters, loglik = sapply(fam$models, `[[`, "loglik"),
             BIC = sapply(fam$models, `[[`, "BIC"), ICL = sapply(fam$models, `[[`, "ICL"),
             ARI = if (is.null(cs$truth)) NA else sapply(fam$models, function(m) aricode::ARI(m$memberships, cs$truth)),
             time = proc.time()[3] - t0)
}, error = function(e) { message(grid$case[g], ": ", conditionMessage(e)); NULL }), mc.cores = 4)
saveRDS(do.call(rbind, res), "shared_cov.rds")
