## Mixtures of PLN simulated from the fit of barents with 4 clusters (spherical): means, variances
## and proportions of its components; n = 150, depths drawn from those of barents
suppressMessages(library(PLNmodels, lib.loc = commandArgs(TRUE)[1]))
data(barents)
set.seed(42)
fit <- getModel(PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = barents, clusters = 4,
                           control = PLNmixture_param(trace = 0)), 4)
mu <- as.matrix(fit$group_means); p <- nrow(mu)
s2 <- sapply(fit$components, function(comp) mean(Matrix::diag(comp$model_par$Sigma)))
pi <- fit$mixtureParam
depths <- rowSums(barents$Abundance)
cat("proportions", round(pi, 2), "; variances", round(s2, 2), "\n")
sims <- lapply(1:5, function(r) {
  set.seed(r)
  n <- 150; z <- sample(4, n, replace = TRUE, prob = pi)
  Y <- matrix(0, n, p); O <- matrix(0, n, p)
  for (k in 1:4) {
    idx <- which(z == k); if (!length(idx)) next
    y <- rPLN(length(idx), mu = mu[, k], Sigma = diag(s2[k], p), depths = sample(depths, length(idx), replace = TRUE))
    Y[idx, ] <- y; O[idx, ] <- attr(y, "offsets")
  }
  list(Y = Y, O = O, z = z)
})
saveRDS(sims, "sims.rds")
