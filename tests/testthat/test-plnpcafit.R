context("test-plnpcafit")

data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
models <- PLNPCA(Abundance ~ 1, data = trichoptera)
X <- model.matrix(Abundance ~ 1, data = trichoptera)
myPLNfit <- getModel(models, 3)

test_that("PLNPCA fit: check classes, getters and field access", {

  Y <- as.matrix(trichoptera$Abundance)
  n <- nrow(Y); p <- ncol(Y)
  O <- matrix(0, nrow = n, ncol = p)
  w <- rep(1, n)

  ## fields and active bindings
  expect_equal(dim(myPLNfit$latent), dim(Y))
  expect_equal(dim(myPLNfit$model_par$Theta), c(ncol(Y), ncol(X)))
  expect_equal(dim(myPLNfit$model_par$C), c(ncol(Y), myPLNfit$rank))
  expect_equal(dim(myPLNfit$model_par$Sigma), c(ncol(Y), ncol(Y)))
  expect_equal(dim(myPLNfit$var_par$M), c(nrow(Y), myPLNfit$rank))
  expect_equal(dim(myPLNfit$var_par$S), c(nrow(Y), myPLNfit$rank))
  expect_equal(sum(myPLNfit$loglik_vec), myPLNfit$loglik)
  expect_lt(myPLNfit$BIC, myPLNfit$loglik)
  expect_lt(myPLNfit$ICL, myPLNfit$loglik)
#  expect_lt(myPLNfit$ICL, myPLNfit$BIC) ## entropy could be positive
  expect_gt(myPLNfit$R_squared, 0)
  expect_equal(myPLNfit$nb_param, p + p * myPLNfit$rank - myPLNfit$rank * (myPLNfit$rank - 1) / 2 )
  expect_equal(dim(myPLNfit$rotation), c(p, myPLNfit$rank))
  expect_equal(dim(myPLNfit$scores), c(n, myPLNfit$rank))
  expect_true(all(myPLNfit$percent_var >= 0))
  expect_equal(dim(myPLNfit$corr_circle), c(p, myPLNfit$rank))
  ## Eigenvalues, informations about individuals and variables
  expect_equal(dim(myPLNfit$eig), c(myPLNfit$rank, 3))
  ## $var
  expect_equal(dim(myPLNfit$var$coord), c(p, myPLNfit$rank))
  expect_equal(dim(myPLNfit$var$cor), c(p, myPLNfit$rank))
  expect_equal(dim(myPLNfit$var$cos2), c(p, myPLNfit$rank))
  expect_equal(dim(myPLNfit$var$contrib), c(p, myPLNfit$rank))
  ## $ind
  expect_equal(dim(myPLNfit$ind$coord), c(n, myPLNfit$rank))
  expect_equal(dim(myPLNfit$ind$cos2), c(n, myPLNfit$rank))
  expect_equal(dim(myPLNfit$ind$contrib), c(n, myPLNfit$rank))
  expect_equal(length(myPLNfit$ind$dist), n)

  ## S3 methods
  expect_equal(coefficients(myPLNfit), myPLNfit$model_par$B)
  expect_equal(dim(fitted(myPLNfit)), dim(Y))
  expect_equal(sigma(myPLNfit), myPLNfit$model_par$Sigma)
  expect_error(vcov(myPLNfit, "main"))
  expect_null(myPLNfit$vcov_coef)
  expect_equal(vcov(myPLNfit, "covariance"), myPLNfit$model_par$Sigma)
  expect_equal(vcov(myPLNfit, "covariance"), sigma(myPLNfit))
  expect_warning(sd_plnfit <- standard_error(myPLNfit), "Standard error of B is not implemented yet for PLNPCA models")
  expect_equal(dim(sd_plnfit), dim(coefficients(myPLNfit)))
  expect_error(standard_error(myPLNfit, parameter = "Omega"), "Omega is not estimated as such in PLNPCA models")

  expect_true(inherits(plot(myPLNfit, map = "variable", plot = FALSE), "ggplot"))
  expect_true(inherits(plot(myPLNfit, map = "individual", plot = FALSE), "ggplot"))
  expect_true(inherits(plot(myPLNfit, map = "both", plot = FALSE), "grob"))

  ## R6 methods: Plots
  expect_true(inherits(myPLNfit$plot_correlation_circle(plot = FALSE), "ggplot"))
  expect_true(inherits(myPLNfit$plot_individual_map(plot = FALSE), "ggplot"))
  expect_true(inherits(myPLNfit$plot_PCA(plot = FALSE), "grob"))

  ## R6 methods: VEstep
  ve_results <- myPLNfit$optimize_vestep(covariates = X, offsets = O, responses = Y)
  expect_equal(dim(ve_results$M), c(n, myPLNfit$rank))
  expect_equal(dim(ve_results$S), c(n, myPLNfit$rank))
  expect_length(ve_results$Ji, n)
  expect_equal(ve_results$M, unname(myPLNfit$var_par$M), tolerance = 1e-1)
  ## R6 methods: project()
  scores <- myPLNfit$project(newdata = trichoptera)
  expect_equal(dim(scores), dim(myPLNfit$scores))
  expect_equal(dimnames(scores), dimnames(myPLNfit$scores))
  expect_equal(scores, myPLNfit$scores, tolerance = 1e-1)

  ## Class
  expect_true(inherits(myPLNfit, "PCA"))
})

test_that("PLNPCA torch backend works for fit and project", {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())

  torch_control <- PLNPCA_param(
    backend = "torch",
    trace = 0,
    config_optim = list(algorithm = "RPROP", lr = 0.01, num_epoch = 20, num_batch = 1)
  )

  torch_fit <- getModel(
    PLNPCA(
      Abundance ~ 1,
      data = trichoptera,
      ranks = 1,
      control = torch_control
    ),
    1
  )

  Y <- as.matrix(trichoptera$Abundance)
  ## no p/2 term: the variational distribution is over the q-dimensional
  ## scores, and the "- 1" in the KL sum already carries its q/2 constant
  expected_loglik_vec <- - rowSums(PLNmodels:::.logfactorial(Y)) +
    rowSums(Y * torch_fit$latent - fitted(torch_fit)) -
    .5 * rowSums(torch_fit$var_par$M^2 + torch_fit$var_par$S2 - log(torch_fit$var_par$S2) - 1)

  expect_equal(torch_fit$loglik_vec, expected_loglik_vec, tolerance = 1e-4, check.attributes = FALSE)

  model1 <- getModel(models, 1)
  expect_no_error(scores <- model1$project(newdata = trichoptera, control = torch_control))
  expect_false(is.null(scores))
  expect_equal(dim(scores), dim(model1$scores))
  expect_equal(dimnames(scores), dimnames(model1$scores))
})

test_that("Bindings for factoextra return sensible values", {
  ## $eig
  expect_gte(min(myPLNfit$eig[, "eigenvalue"]), 0)
  expect_gte(min(myPLNfit$eig[, "percentage of variance"]), 0)
  expect_lte(max(myPLNfit$eig[, "percentage of variance"]), 100 * myPLNfit$R_squared)
  expect_equal(tail(myPLNfit$eig[, "cumulative percentage of variance"], n = 1), 100 * myPLNfit$R_squared, check.attributes = FALSE)
  ## $var
  .var <- myPLNfit$var
  cor_range <- range(.var$cor)
  expect_gte(cor_range[1], -1)
  expect_lte(cor_range[2], 1)
  cos2_range <- range(.var$cos2)
  expect_gte(cos2_range[1], 0)
  expect_lte(cos2_range[2], 1)
  expect_equal(rowSums(.var$cos2), rep(1, myPLNfit$p), check.attributes = FALSE)
  expect_equal(colSums(.var$contrib), rep(100, myPLNfit$rank), check.attributes = FALSE)
  ## $ind
  .ind <- myPLNfit$ind
  cos2_range <- range(.ind$cos2)
  expect_gte(cos2_range[1], 0)
  expect_lte(cos2_range[2], 1)
  expect_equal(rowSums(.ind$cos2), rep(1, myPLNfit$n), check.attributes = FALSE)
  expect_equal(colSums(.ind$contrib), rep(100, myPLNfit$rank), check.attributes = FALSE)
  expect_equal(colSums(.ind$coord), rep(0, myPLNfit$rank), check.attributes = FALSE)
})


test_that("Louis-type Fisher matrices are not available for PLNPCA", {
  expect_error(myPLNfit$compute_fisher(type = "louis", X = X))
})

test_that("plot_PCA works one axis only:", {
  model1 <- getModel(models, 1)
  ## One axis only
  expect_true(inherits(model1$plot_PCA(plot = FALSE), "grob"))
})

test_that("plot_PCA works for 4 or more axes:", {
  model4 <- getModel(models, 4)
  expect_true(inherits(model4$plot_PCA(nb_axes = 4, plot = FALSE), "grob"))
})

test_that("PLNPCA fit: check print message",  {
  output <- paste(
"Poisson Lognormal with rank constrained for PCA (rank = 3)
==================================================================",
capture_output(print(as.data.frame(round(myPLNfit$criteria, digits = 3), row.names = ""))),
"==================================================================
* Useful fields
    $model_par, $latent, $latent_pos, $var_par, $optim_par
    $loglik, $BIC, $ICL, $loglik_vec, $nb_param, $criteria
* Useful S3 methods
    print(), coef(), sigma(), vcov(), fitted()
    predict(), predict_cond(), standard_error()
* Additional fields for PCA
    $percent_var, $corr_circle, $scores, $rotation, $eig, $var, $ind
* Additional S3 methods for PCA
    plot.PLNPCAfit()",
sep = "\n")

  expect_output(myPLNfit$show(),
                output,
                fixed = TRUE)
})

test_that("PLNPCA builtin (trust-region Newton) backend fits and reaches a bound >= nlopt", {
  models_builtin <- PLNPCA(Abundance ~ 1, data = trichoptera,
                           control = PLNPCA_param(backend = "builtin", trace = 0))
  models_nlopt   <- PLNPCA(Abundance ~ 1, data = trichoptera,
                           control = PLNPCA_param(backend = "nlopt", trace = 0))
  expect_is(models_builtin, "PLNPCAfamily")
  expect_equal(models_builtin$ranks, models$ranks)
  ## builtin is the default backend
  expect_equal(sapply(models$models, function(m) m$loglik),
               sapply(models_builtin$models, function(m) m$loglik))

  ## the saddle-aware profiled Newton reaches at least as good a variational bound as nlopt
  ll_builtin <- sapply(models_builtin$models, function(m) m$loglik)
  ll_nlopt   <- sapply(models_nlopt$models,   function(m) m$loglik)
  expect_true(all(ll_builtin >= ll_nlopt - 1))

  ## the fitted model behaves like any PLNPCAfit (also exercises post-treatment / getters)
  fit_b <- getModel(models_builtin, 3)
  expect_is(fit_b, "PLNPCAfit")
  expect_equal(sum(fit_b$loglik_vec), fit_b$loglik)
  expect_lt(fit_b$BIC, fit_b$loglik)

  ## user-tunable trust-region keys are honoured
  models_tuned <- PLNPCA(Abundance ~ 1, data = trichoptera, ranks = 1:2,
                         control = PLNPCA_param(backend = "builtin", trace = 0,
                                                config_optim = list(cg_maxit = 5L, maxit_out = 50L)))
  expect_is(models_tuned, "PLNPCAfamily")

  ## the block preconditioner (default) and its diagonal both work; diagnostics are returned
  fit_j <- getModel(PLNPCA(Abundance ~ 1, data = trichoptera, ranks = 3,
                           control = PLNPCA_param(backend = "builtin", trace = 0,
                                                  config_optim = list(precond = "jacobi"))), 3)
  expect_equal(fit_j$loglik, fit_b$loglik, tolerance = 1e-3)
  expect_gt(fit_b$optim_par$cg_iterations, 0)
  expect_gt(fit_b$optim_par$ve_iterations, 0)
  expect_length(fit_b$optim_par$cg_exits, 4)
  expect_error(PLNPCA(Abundance ~ 1, data = trichoptera, ranks = 1,
                      control = PLNPCA_param(backend = "builtin", trace = 0,
                                             config_optim = list(precond = "foo"))), "precond")
})

test_that("PLNPCA fit: the ELBO carries no spurious constant and is comparable to PLN's", {
  ## Reported by Nguyen Quang Huy (Actuarial Science Laboratory, National
  ## Economics University): PLN() and a full-rank PLNPCA() gave essentially the
  ## same parameter estimates but log-likelihoods differing by n * p / 2, which
  ## was a spurious p/2 constant per observation in the rank model's ELBO.
  Y <- as.matrix(trichoptera$Abundance)
  O <- matrix(0, nrow(Y), ncol(Y))
  n <- nrow(Y); p <- ncol(Y)

  ## the textbook ELBO of the rank-q model, written out independently here
  manual_elbo <- function(fit) {
    M <- fit$var_par$M; S2 <- fit$var_par$S2
    C <- fit$model_par$C; B <- fit$model_par$B
    Z <- O + X %*% B + M %*% t(C)
    A <- exp(Z + 0.5 * S2 %*% t(C^2))
    rowSums(Y * Z - A) - rowSums(PLNmodels:::.logfactorial(Y)) -
      0.5 * rowSums(M^2 + S2 - log(S2) - 1)
  }

  ## must hold at every rank: a p/2 offset would be invisible in a single one
  for (q in c(1, 3, 5)) {
    fit <- getModel(models, q)
    expect_equal(fit$loglik_vec, manual_elbo(fit), tolerance = 1e-6,
                 check.attributes = FALSE)
  }

  ## at full rank the variational family over Z contains PLN's diagonal one
  ## (C diag(S^2) C' is a full covariance), so the bound is at least as good --
  ## but no longer higher by the n * p / 2 that used to be added
  full <- getModel(PLNPCA(Abundance ~ 1, data = trichoptera, ranks = p,
                          control = PLNPCA_param(trace = 0)), p)
  myPLN <- PLN(Abundance ~ 1, data = trichoptera, control = PLN_param(trace = 0))
  expect_gt(full$loglik, myPLN$loglik)
  expect_lt(full$loglik, myPLN$loglik + n * p / 2)
})
