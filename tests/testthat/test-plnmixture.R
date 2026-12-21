context("test-plnmixture")

library(purrr)
data(trichoptera)
## use a subset to save some time
trichoptera <- prepare_data(trichoptera$Abundance[1:20, 1:5], trichoptera$Covariate[1:20, ])

n <- nrow(trichoptera$Abundance)
p <- ncol(trichoptera$Abundance)
k <- 3

covariances <- c("spherical", "diagonal", "full")
## one collection per covariance model, without and with a covariate
models <- map(setNames(covariances, covariances), function(covariance)
  PLNmixture(Abundance ~ 1 + offset(log(Offset)), clusters = 1:3, data = trichoptera,
             control = PLNmixture_param(covariance = covariance, smoothing = "none")))
models_cov <- map(setNames(covariances, covariances), function(covariance)
  PLNmixture(Abundance ~ 1 + Precipitation + offset(log(Offset)), clusters = 1:3, data = trichoptera,
             control = PLNmixture_param(covariance = covariance, smoothing = "none")))
mix_wo <- PLNmixture(Abundance ~ 0 + offset(log(Offset)), clusters = 1:3, data = trichoptera,
                     control = PLNmixture_param(covariance = "spherical", smoothing = "none"))

## parameters of a component (means and covariance), and class of its covariance matrix
nb_param_component <- c(spherical = p + 1, diagonal = 2 * p, full = p + p * (p + 1) / 2)
class_Sigma <- c(spherical = "dgCMatrix", diagonal = "dgCMatrix", full = "matrix")

## the model with k components of a collection: classes, fields, methods and
## predictions, with d covariates
expect_mixture_fit <- function(family, covariance, d) {
  model <- getModel(family, k)

  expect_is(family, "PLNmixturefamily")
  expect_is(model , "PLNmixturefit")
  expect_length(model$components, k)
  for (component in model$components) {
    expect_is(component, "PLNfit")
    expect_equal(component$vcov_model, covariance)
  }

  expect_equal(model$n, n)
  expect_equal(model$p, p)
  expect_equal(model$k, k)
  expect_equal(model$d, d)

  expect_equal(model$model_par$Mu, model$group_means)
  expect_equal(model$model_par$Sigma, sigma(model))
  expect_equal(model$model_par$Pi, model$mixtureParam)
  expect_true(inherits(model$mixtureParam   , "numeric"))
  expect_true(inherits(model$group_means    , "data.frame"))
  expect_true(inherits(model$model_par$Sigma, "list"))
  expect_true(all(map_lgl(model$model_par$Sigma, inherits, class_Sigma[[covariance]])))

  ## fields and active bindings
  expect_equal(dim(model$model_par$Theta), c(d, p))
  expect_equal(dim(model$model_par$Mu), c(p, k))
  expect_true(all(map_lgl(model$model_par$Sigma, ~all.equal(dim(.x), c(p,p)))))
  expect_equal(length(model$mixtureParam), k)
  expect_equal(sum(model$loglik_vec), model$loglik)
  expect_lt(model$BIC, model$loglik)
  expect_gt(model$R_squared, 0)
  expect_equal(model$nb_param, p * d + (k - 1) + k * nb_param_component[[covariance]])

  ## S3 methods
  expect_equal(dim(fitted(model)), c(n, p))
  expect_equal(sigma(model), model$model_par$Sigma)
  if (d == 0) expect_equal(coef(model), matrix(0, 0, p))
  expect_equal(coef(model, "main")      , model$model_par$Theta)
  expect_equal(coef(model, "means")     , model$model_par$Mu)
  expect_equal(coef(model, "covariance"), model$model_par$Sigma)
  expect_equal(coef(model, "mixture")   , model$model_par$Pi)

  expect_true(inherits(plot(model, type = "pca"   , plot = FALSE), "ggplot"))
  expect_true(inherits(plot(model, type = "matrix", plot = FALSE), "ggplot"))

  ## R6 methods
  expect_true(inherits(model$plot_clustering_pca(plot = FALSE), "ggplot"))
  expect_true(inherits(model$plot_clustering_data(plot = FALSE), "ggplot"))

  ## Predictions, train = test
  predictions_response <- predict(model, newdata = trichoptera, type = "response")
  predictions_post     <- predict(model, newdata = trichoptera, "posterior")
  predictions_score    <- predict(model, newdata = trichoptera, type = "position")
  expect_length(predictions_response, n)
  expect_is(predictions_response, "factor")
  expect_equal(dim(predictions_post),  c(n, k))
  expect_equal(dim(predictions_score), c(n, p))
  ## Posterior probabilities are between 0 and 1
  expect_lte(max(predictions_post), 1)
  expect_gte(min(predictions_post), 0)

  ## Predictions, train != test
  test <- 1:nrow(trichoptera) < (nrow(trichoptera)/2)
  expect_equal(dim(predict(model, newdata = trichoptera[test, ], type = "posterior")), c(sum(test), k))

  ## Predictions account for the effects of the covariates, a single one included
  if (d > 0) {
    model_0 <- model$clone(deep = TRUE)
    model_0$.__enclos_env__$private$Theta[] <- 0
    expect_false(isTRUE(all.equal(predict(model_0, newdata = trichoptera), predictions_post)))
  }
}

test_that("PLN works for abitrary cluster sequences when smoothing is requested", {
  expect_is(PLNmixture(
    Abundance ~ 1 + offset(log(Offset)), clusters = c(2, 4),
    data = trichoptera,
    control = PLNmixture_param(smoothing = "both")
  ), "PLNmixturefamily")
})

test_that("PLNmixture: two-level preconditioner of the VE step by default (builtin backend)", {
  expect_true(PLNmixture_param()$config_optim$coarse)
  expect_false(PLNmixture_param(config_optim = list(coarse = FALSE))$config_optim$coarse)
})

test_that("PLNmixture: covariance matrices tied across the components (shared or proportional)", {
  expect_error(PLNmixture_param(covariance = "shared"))
  expect_equal(PLNmixture_param()$covariance, "diagonal_proportional")
  expect_error(PLNmixture_param(covariance = "spherical_proportional"))
  nb_param_tied <- c(spherical_shared = 1, diagonal_shared = p, full_shared = p * (p + 1) / 2,
                     diagonal_proportional = p + k - 1, full_proportional = p * (p + 1) / 2 + k - 1)
  for (covariance in names(nb_param_tied)) {
    set.seed(1)
    family <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), clusters = 1:3, data = trichoptera,
                         control = PLNmixture_param(covariance = covariance, trace = 0))
    model <- getModel(family, k)
    expect_equal(model$vcov_model, covariance)
    structure <- sub("_.*", "", covariance)
    ## one matrix D, up to a factor lambda_k for each component if proportional (1 if shared)
    Sigma  <- lapply(sigma(model), unname)
    D      <- Sigma[[1]]
    lambda <- map_dbl(Sigma, function(Sigma_k) Sigma_k[1, 1] / D[1, 1])
    for (k_ in seq_len(k)) expect_equal(Sigma[[k_]], lambda[k_] * D)
    if (endsWith(covariance, "_shared")) expect_equal(lambda, rep(1, k))
    if (structure != "full") expect_equal(D, diag(diag(D)))
    if (structure == "spherical") expect_equal(length(unique(round(diag(D), 10))), 1)
    ## the tied matrices are the M step of the bound: fixed point of its updates
    tau <- model$posteriorProb
    W <- lapply(seq_len(k), function(k_) {
      comp <- model$components[[k_]]
      unname(crossprod(comp$latent_pos * sqrt(tau[, k_])) + diag(colSums(tau[, k_] * comp$var_par$S2)))
    })
    ## ridge penalty on the group means (default kappa = 0.01): W_k gains kappa (mu_k - xi)(mu_k - xi)',
    ## xi being the mean of the mu_k weighted by 1 / lambda_k
    mu <- t(sapply(model$components, function(comp) as.numeric(comp$model_par$B)))
    xi <- colSums(mu / lambda) / sum(1 / lambda)
    W  <- lapply(seq_len(k), function(k_) W[[k_]] + 0.01 * tcrossprod(mu[k_, ] - xi))
    D_hat <- Reduce(`+`, Map(`/`, W, lambda)) / n
    D_hat <- switch(structure, full = D_hat, diagonal = diag(diag(D_hat)), spherical = diag(mean(diag(D_hat)), p))
    expect_equal(D, D_hat, tolerance = 1e-2)
    if (endsWith(covariance, "_proportional"))
      expect_equal(lambda, map_dbl(W, function(W_k) sum(diag(solve(D, W_k)))) / (colSums(tau) * p), tolerance = 1e-2)
    ## parameters: the means of the components, the tied matrices and the proportions
    expect_equal(model$nb_param, k * p + nb_param_tied[[covariance]] + k - 1)
    ## the bound increases along the EM loop of the mixture
    expect_true(all(diff(model$optim_par$objective) <= 1e-6 * abs(model$loglik)))
    ## predictions and print
    expect_equal(dim(predict(model, newdata = trichoptera)), c(n, k))
    expect_output(model$show(), if (endsWith(covariance, "_shared")) "a shared" else "proportional")
  }
})

test_that("PLNmixture: species absent from a cluster are reported", {
  model <- getModel(models$diagonal, k)
  absent <- model$absent_species
  expect_equal(dim(absent), c(p, k))
  expect_equal(rownames(absent), colnames(trichoptera$Abundance))
  for (k_ in seq_len(k))
    expect_equal(unname(absent[, k_]), unname(colSums(trichoptera$Abundance[model$memberships == k_, , drop = FALSE]) == 0))
  if (any(absent)) expect_output(model$show(), "absent from at least one cluster")
  ## the group means of absent species are far below the others
  if (any(absent)) expect_lt(max(as.matrix(model$group_means)[absent]), min(as.matrix(model$group_means)[!absent]))
})

test_that("PLNmixture: the formula can be passed as a variable", {
  fit_in_function <- function(data) {
    my_formula <- Abundance ~ 1 + offset(log(Offset))
    PLNmixture(my_formula, clusters = 2, data = data, control = PLNmixture_param(trace = 0))
  }
  set.seed(1)
  fit <- fit_in_function(trichoptera)
  set.seed(1)
  ref <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), clusters = 2, data = trichoptera,
                    control = PLNmixture_param(trace = 0))
  expect_equal(getModel(fit, 2)$loglik, getModel(ref, 2)$loglik)
  expect_equal(dim(predict(getModel(fit, 2), newdata = trichoptera)), c(n, 2))
})

test_that("PLNmixture starts from user-defined clusterings", {
  cl <- list(rep(1:2, length.out = n), rep(1:3, length.out = n))
  fit <- PLNmixture(Abundance ~ 1, clusters = 2:3, data = trichoptera,
                    control = PLNmixture_param(trace = 0, init_cl = cl))
  expect_is(fit, "PLNmixturefamily")
  expect_equal(fit$clusters, 2:3)
  ## a single clustering for a single number of clusters
  expect_is(PLNmixture(Abundance ~ 1, clusters = 2, data = trichoptera,
                       control = PLNmixture_param(trace = 0, init_cl = cl[[1]])), "PLNmixturefamily")
  expect_error(PLNmixture(Abundance ~ 1, clusters = 2:3, data = trichoptera,
                          control = PLNmixture_param(trace = 0, init_cl = cl[1])), "one clustering per")
})

test_that("Check that PLNmixture is running and robust",  {

  for (family in models) {
    expect_is(plot(family, reverse = TRUE), "ggplot")
    expect_is(plot(family), "ggplot")
    expect_is(plot(family, type = 'diagnostic'), "ggplot")
  }

  expect_error(PLNmixture(Abundance ~ 0 + offset(log(Offset)), clusters =-2, data = trichoptera))

  expect_error(PLNmixture(Abundance ~ 0, weights = rep(1.0, nrow(trichoptera)), data = trichoptera))

  ## the intercept is redundant with the group means
  expect_equal(sum(map_dbl(models$spherical$models, "loglik")), sum(map_dbl(mix_wo$models, "loglik")), tolerance = 1e-1)
  expect_equal(dim(predict(getModel(mix_wo, 3), newdata = trichoptera)),
               dim(predict(getModel(models$spherical, 3), newdata = trichoptera)))
})

for (covariance in covariances) {
  test_that(paste("PLNmixture fit, no covariate:", covariance, "model of the covariance is working"), {
    expect_mixture_fit(models[[covariance]], covariance, d = 0)
  })
  test_that(paste("PLNmixture fit, with covariate:", covariance, "model of the covariance is working"), {
    expect_mixture_fit(models_cov[[covariance]], covariance, d = 1)
  })
}

test_that("PLNmixture fit: check print message",  {
  output <- paste(
"Poisson Lognormal mixture model with 3 components and spherical covariances.",
"* Useful fields",
"    $posteriorProb, $memberships, $mixtureParam, $group_means",
"    $model_par, $latent, $latent_pos, $optim_par",
"    $loglik, $BIC, $ICL, $loglik_vec, $nb_param, $criteria",
"    $component[[i]] (a PLNfit with associated methods and fields)",
"* Useful S3 methods",
"    print(), coef(), sigma(), fitted(), predict()",
sep="\n"
)
  expect_output(getModel(models$spherical, k)$show(),
                output,
                fixed = TRUE)
})

test_that("PLNmixture fit: the ICL is the BIC minus the entropy of the clustering", {
  ## the classical ICL: the Gaussian latent layer is integrated out (its entropy is part of the
  ## bound), as for the stochastic block model
  model <- getModel(models_cov$full, k)
  expect_equal(model$ICL, model$BIC - model$entropy_clustering)
  expect_lte(model$ICL, model$BIC)
  expect_equal(model$entropy, model$entropy_latent + model$entropy_clustering)
})

test_that("split(), merge() and prune() build candidates without touching the model", {
  model <- getModel(models$spherical, 2)
  ll    <- model$loglik
  Y <- as.matrix(trichoptera$Abundance); O <- matrix(log(trichoptera$Offset), n, p)
  ctrl <- PLNmixture_param(trace = 0)

  moved <- model$memberships == 1 & seq_len(n) %% 2 == 0
  split <- model$split(Y, O, 1, moved, ctrl)
  expect_equal(split$k, 3)
  expect_equal(dim(split$posteriorProb), c(n, 3))
  expect_equal(unname(rowSums(split$posteriorProb)), rep(1, n), tolerance = 1e-8)
  ## the component left unchanged keeps its parameters, the halves start afresh
  expect_equal(split$components[[2]]$model_par$B, model$components[[2]]$model_par$B)

  merged <- model$merge(Y, O, 1, 2, ctrl)
  expect_equal(merged$k, 1)
  expect_equal(unname(rowSums(merged$posteriorProb)), rep(1, n), tolerance = 1e-8)

  ## the candidates are deep copies: the model is left as it was
  split$optimize(Y, matrix(0, n, 0), O, ctrl$config_optim)
  expect_equal(model$k, 2)
  expect_equal(model$loglik, ll)

  ## a model without empty components is its own pruned version
  expect_identical(model$prune(), model)
})

test_that("the smoothing never degrades the models", {
  ## same starts (same seed), with and without smoothing
  set.seed(1)
  raw      <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), clusters = 1:3, data = trichoptera,
                         control = PLNmixture_param(trace = 0, smoothing = "none"))
  set.seed(1)
  smoothed <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), clusters = 1:3, data = trichoptera,
                         control = PLNmixture_param(trace = 0))
  ## the smoothing compares the models at the tolerance of the path (ftol_out = 1e-3), before their final polish,
  ## which can move two models by different amounts: up to that tolerance
  raw_ <- map_dbl(raw$models, "pen_loglik")
  expect_true(all(map_dbl(smoothed$models, "pen_loglik") >= raw_ - 1e-3 * abs(raw_)))
})

test_that("each start is fitted on its own, and the collection keeps the best model of each slot", {
  args <- extract_model(call("PLNmixture", formula = Abundance ~ 0 + offset(log(Offset)), data = quote(trichoptera)),
                        environment())
  ctrl <- PLNmixture_param(trace = 0, init_cl = c("kmeans", "ward.D2", "chain"))
  family <- PLNmixturefamily$new(1:3, args$Y, args$X, args$O, args$formula, ctrl)
  family$optimize(ctrl$config_optim)
  starts <- family$.__enclos_env__$private$starts
  expect_named(starts, c("kmeans", "ward.D2", "chain"))
  best <- do.call(pmax, lapply(starts, function(models) map_dbl(models, "loglik")))
  expect_equal(map_dbl(family$models, "loglik"), best)
  ## the smoothing works on each start, then frees them
  family$smooth(ctrl)
  expect_null(family$.__enclos_env__$private$starts)
  expect_true(all(map_dbl(family$models, "loglik") >= best - 1e-6))

  expect_error(PLNmixture(Abundance ~ 1, clusters = 1:2, data = trichoptera,
                          control = PLNmixture_param(trace = 0, init_cl = "random")), "among")
  expect_equal(PLNmixture_param()$init_cl, c("kmeans", "chain"))
})

test_that("PLNmixture: ridge penalty on the group means", {
  expect_equal(PLNmixture_param()$config_optim$ridge, 0.01)
  expect_equal(PLNmixture_param()$config_optim$max_candidates, 5)
  expect_equal(PLNmixture_param(backend = "nlopt")$config_optim$ridge, 0)
  for (covariance in c("diagonal_proportional", "spherical")) {
    set.seed(1)
    family <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), clusters = 3, data = trichoptera,
                         control = PLNmixture_param(covariance = covariance, trace = 0))
    model <- getModel(family, 3)
    ## the group means are the ridge estimates (n_k mean_k + kappa xi) / (n_k + kappa), xi their mean weighted by
    ## the precisions; the absent species keep finite means
    tau   <- model$posteriorProb
    mu    <- t(sapply(model$components, function(comp) as.numeric(comp$model_par$B)))
    omega <- sapply(model$components, function(comp) rep_len(diag(as.matrix(comp$model_par$Omega)), model$p))
    xi    <- rowSums(omega * t(mu)) / rowSums(omega)
    for (k in 1:3) {
      M_k <- model$components[[k]]$var_par$M
      expect_equal(mu[k, ], (colSums(tau[, k] * M_k) + 0.01 * xi) / (sum(tau[, k]) + 0.01), tolerance = 1e-3)
    }
    expect_true(any(model$absent_species))
    expect_gt(min(mu), -15)
    ## the penalized bound increases along the EM loop, and is below the bound
    objective <- model$optim_par$objective
    expect_true(all(diff(objective) <= 1e-8 * abs(objective[-1])))
    expect_equal(-tail(objective, 1), model$pen_loglik)
    expect_lt(model$pen_loglik, model$loglik)
  }
})

test_that("PLNmixture: the smoothing tries the best candidates only", {
  ## a single candidate per model and direction: still a valid collection, no better than trying them all
  set.seed(1)
  one <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), clusters = 1:4, data = trichoptera,
                    control = PLNmixture_param(trace = 0, config_optim = list(max_candidates = 1)))
  set.seed(1)
  all <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), clusters = 1:4, data = trichoptera,
                    control = PLNmixture_param(trace = 0, config_optim = list(max_candidates = Inf)))
  expect_equal(one$clusters, 1:4)
  expect_true(all(map_dbl(one$models, "k") == 1:4))
  pen_all <- map_dbl(all$models, "pen_loglik")
  expect_true(all(map_dbl(one$models, "pen_loglik") <= pen_all + 1e-3 * abs(pen_all)))
})

test_that("PLNmixture and PLNPCA give the same models on one or two workers", {
  skip_on_os("windows") # no fork
  fit_all <- function(cores) {
    old <- options(mc.cores = cores); on.exit(options(old))
    set.seed(1)
    mix <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), clusters = 1:3, data = trichoptera,
                      control = PLNmixture_param(trace = 0))
    pca <- PLNPCA(Abundance ~ 1 + offset(log(Offset)), ranks = 1:3, data = trichoptera,
                  control = PLNPCA_param(trace = 0))
    list(mix = sapply(mix$models, `[[`, "pen_loglik"), memberships = lapply(mix$models, `[[`, "memberships"),
         pca = sapply(pca$models, `[[`, "loglik"))
  }
  expect_identical(fit_all(1L), fit_all(2L))
})

test_that("PLNmixture: solvers of the M step of the covariate effects", {
  set.seed(1)
  ## Poisson step: one Poisson regression with offsets per species (one component, tau = 1,
  ## so that tau_A = exp(M)); a missing count is left out
  n <- 60; X <- cbind(rnorm(n), rbinom(n, 1, .5))
  tau_A <- matrix(exp(rnorm(n * 3)), n); Y <- matrix(rpois(n * 3, 2), n); Y[5, 2] <- NA
  glm_fit <- sapply(1:3, function(j) coef(glm(Y[, j] ~ 0 + X + offset(log(tau_A[, j])), family = poisson)))
  newton <- PLNmodels:::optim_mixture_theta_poisson(X, Y, matrix(0, n, 3), matrix(1, n, 1),
                                                    list(log(tau_A)), list(matrix(0, n, 3)), matrix(0, 2, 3))
  expect_equal(newton, unname(glm_fit), tolerance = 1e-6)
  ## profiled step: sum_k C_k Theta Omega_k = sum_k G_k Omega_k, solved directly
  d <- 2; p <- 6; K <- 3; n <- 40; kappa <- .5; xi <- rnorm(p)
  X <- cbind(rnorm(n), rbinom(n, 1, .5)); tau <- prop.table(matrix(runif(n * K), n), 1)
  M <- replicate(K, matrix(rnorm(n * p), n), simplify = FALSE); Theta <- matrix(rnorm(d * p), d)
  direct <- function(Omega) {
    n_k <- colSums(tau) + kappa
    F <- lapply(M, `+`, X %*% Theta)
    a <- lapply(1:K, function(k) (crossprod(tau[, k], F[[k]]) + kappa * xi) / n_k[k])
    C <- lapply(1:K, function(k) crossprod(X, tau[, k] * X) - tcrossprod(crossprod(X, tau[, k])) / n_k[k])
    G <- lapply(1:K, function(k) crossprod(X, tau[, k] * sweep(F[[k]], 2, a[[k]])))
    Th <- matrix(solve(Reduce(`+`, Map(kronecker, Omega, C)), as.vector(Reduce(`+`, Map(`%*%`, G, Omega)))), d)
    list(Theta = Th, mu = t(sapply(1:K, function(k) a[[k]] - crossprod(tau[, k], X %*% Th) / n_k[k])))
  }
  Omega_full <- replicate(K, crossprod(matrix(rnorm(10 * p), 10)) / 10 + diag(.1, p), simplify = FALSE)
  cases <- list(
    list(Omega = Omega_full, diagonal = FALSE, proportional = FALSE),
    list(Omega = lapply(Omega_full, function(O) diag(diag(O))), diagonal = TRUE, proportional = FALSE),
    list(Omega = lapply(1:K, function(k) k * Omega_full[[1]]), diagonal = FALSE, proportional = TRUE))
  for (case in cases) {
    out <- PLNmodels:::optim_mixture_theta_profiled(X, tau, M, Theta, case$Omega, kappa, xi,
                                                    case$diagonal, case$proportional)
    ref <- direct(case$Omega)
    expect_equal(out$Theta, ref$Theta, tolerance = 1e-8)
    expect_equal(out$mu, ref$mu, tolerance = 1e-8)
    ## the full latent means M_k + X Theta are unchanged
    for (k in 1:K) expect_equal(out$M[[k]] + X %*% out$Theta, M[[k]] + X %*% Theta)
  }
  ## singular case (a factor with all its levels, no ridge): same means as with contrasts
  level <- rep(1:3, length.out = n)
  X_full <- outer(level, 1:3, `==`) + 0; X_contr <- X_full[, -1]
  Theta_full <- matrix(rnorm(3 * p), 3)
  M_full  <- lapply(M, `-`, X_full %*% Theta_full)  # the same full latent means for both codings
  M_contr <- lapply(M, `-`, X_contr %*% Theta)
  for (case in cases) {
    full  <- PLNmodels:::optim_mixture_theta_profiled(X_full, tau, M_full, Theta_full, case$Omega, 0, xi,
                                                      case$diagonal, case$proportional)
    contr <- PLNmodels:::optim_mixture_theta_profiled(X_contr, tau, M_contr, Theta, case$Omega, 0, xi,
                                                      case$diagonal, case$proportional)
    for (k in 1:K) expect_equal(sweep(X_full %*% full$Theta, 2, full$mu[k, ], "+"),
                                sweep(X_contr %*% contr$Theta, 2, contr$mu[k, ], "+"), tolerance = 1e-6)
    expect_lt(max(abs(full$Theta - Theta_full)), 100)
  }
})

test_that("PLNmixture: the coding of a factor does not matter", {
  data_env <- new.env(); data("trichoptera", package = "PLNmodels", envir = data_env)
  tr <- suppressMessages(prepare_data(data_env$trichoptera$Abundance, data_env$trichoptera$Covariate))
  tr$Temp <- cut(tr$Temperature, quantile(tr$Temperature, 0:3 / 3), include.lowest = TRUE)
  tr$Temp2 <- as.numeric(tr$Temp == levels(tr$Temp)[2]); tr$Temp3 <- as.numeric(tr$Temp == levels(tr$Temp)[3])
  fit <- function(formula) {
    set.seed(1)
    PLNmixture(formula, data = tr, clusters = 1:2,
               control = PLNmixture_param(covariance = "diagonal", trace = 0))$criteria$loglik
  }
  full  <- fit(Abundance ~ 1 + Temp + offset(log(Offset)))
  contr <- fit(Abundance ~ 1 + Temp2 + Temp3 + offset(log(Offset)))
  expect_equal(contr, full, tolerance = 1e-5)
  pln <- PLN(Abundance ~ 1 + Temp + offset(log(Offset)), data = tr,
             control = PLN_param(covariance = "diagonal", trace = 0))
  ## rare species drift slowly: the stopping rules differ
  expect_equal(full[1], pln$loglik, tolerance = 5e-4)
})

test_that("PLNmixture: with one component and covariates, the PLN model", {
  ## the effects of the covariates used to zigzag with the latent means (6 to 8 below the
  ## bound of PLN on the whole trichoptera data set, at 199 iterations)
  data_env <- new.env(); data("trichoptera", package = "PLNmodels", envir = data_env)
  tr <- suppressMessages(prepare_data(data_env$trichoptera$Abundance, data_env$trichoptera$Covariate))
  formula <- Abundance ~ 1 + Temperature + Wind + offset(log(Offset))
  for (covariance in c("spherical", "full")) {
    mix <- PLNmixture(formula, data = tr, clusters = 1,
                      control = PLNmixture_param(covariance = covariance, trace = 0))
    pln <- PLN(formula, data = tr, control = PLN_param(covariance = covariance, trace = 0))
    expect_equal(mix$models[[1]]$loglik, pln$loglik, tolerance = 1e-4)
  }
})

test_that("PLNmixture: accelerated fits with tied covariances", {
  data_env <- new.env(); data("trichoptera", package = "PLNmodels", envir = data_env)
  tr <- suppressMessages(prepare_data(data_env$trichoptera$Abundance, data_env$trichoptera$Covariate))
  for (covariance in c("diagonal_proportional", "full_shared")) {
    set.seed(1)
    fam <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = tr, clusters = 1:2,
                      control = PLNmixture_param(covariance = covariance, trace = 0))
    for (model in fam$models) {
      ## the bound never decreases, and converges well before maxit_out
      expect_true(all(diff(model$optim_par$objective) <= 1e-8 * abs(model$optim_par$objective[-1])))
      expect_lt(model$optim_par$outer_iterations, 120)
    }
  }
})
