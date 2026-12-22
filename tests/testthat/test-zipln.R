context("test-zipln")
require(purrr)

data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance[1:20, 1:5], trichoptera$Covariate[1:20, ])

test_that("ZIPLN: Check that ZIPLN is running and robust",  {

  expect_is(zi_single <- ZIPLN(Abundance ~ 1, data = trichoptera), "ZIPLNfit")
  expect_is(zi_row <- ZIPLN(Abundance ~ 1, data = trichoptera, zi = "row"), "ZIPLNfit")
  expect_is(zi_col <- ZIPLN(Abundance ~ 1, data = trichoptera, zi = "col"), "ZIPLNfit")
  expect_is(zi_covar  <- ZIPLN(Abundance ~ 1 | Wind, data = trichoptera), "ZIPLNfit")
  expect_is(zi_covar  <- ZIPLN(Abundance ~ 0 + Wind | Wind, data = trichoptera), "ZIPLNfit")

  ## initialization could not work without any regressor...
  expect_error(ZIPLN(Abundance ~ 0, data = trichoptera))

  expect_is(ZIPLN(trichoptera$Abundance ~ 1), "ZIPLNfit")

  expect_equal(ZIPLN(trichoptera$Abundance ~ 1 + trichoptera$Wind)$fitted,
               ZIPLN(Abundance ~ Wind, data = trichoptera)$fitted, tolerance = 1e-3)

  expect_is(model_sparse <- ZIPLN(Abundance ~ 1, data = trichoptera, control = ZIPLN_param(penalty = 0.2, trace = 0)), "ZIPLNfit_sparse")
  expect_is(model_fixed <- ZIPLN(Abundance ~ 1, data = trichoptera, control = ZIPLN_param(Omega = zi_single$model_par$Omega, trace = 0)), "ZIPLNfit_fixed")

})

test_that("ZIPLN: a single covariate in the zero-inflation component (d0 = 1)",  {
  ctrl <- ZIPLN_param(trace = 0)
  p <- ncol(trichoptera$Abundance)
  for (fml in list(Abundance ~ 1 | 1, Abundance ~ 1 | 0 + Wind)) {
    expect_is(fit <- ZIPLN(fml, data = trichoptera, control = ctrl), "ZIPLNfit")
    expect_equal(dim(fit$model_par$B0), c(1L, p))
    expect_true(all(is.finite(fit$model_par$B0)))
  }
  expect_is(ZIPLNnetwork(Abundance ~ 1 | 1, data = trichoptera, penalties = 0.5,
                         control = ZIPLNnetwork_param(trace = 0)), "ZIPLNnetworkfamily")
})

test_that("ZIPLN: the zi argument is validated, and ignored with a message under a zero-inflation formula (#204)",  {
  ctrl <- ZIPLN_param(trace = 0)
  expect_error(ZIPLN(Abundance ~ 1, data = trichoptera, zi = "foo", control = ctrl), "must be one of")
  expect_error(ZIPLN(Abundance ~ 1 | Wind, data = trichoptera, zi = "foo", control = ctrl), "must be one of")
  expect_silent(fit <- ZIPLN(Abundance ~ 1 | Wind, data = trichoptera, control = ctrl))
  expect_equal(fit$zi_model, "covar")
  expect_message(fit <- ZIPLN(Abundance ~ 1 | Wind, data = trichoptera, zi = "row", control = ctrl), "ignored")
  expect_equal(fit$zi_model, "covar")
  expect_equal(ZIPLN(Abundance ~ 1, data = trichoptera, zi = "co", control = ctrl)$zi_model, "col")
  ## (slow convergence at this single penalty: warning not relevant here)
  expect_message(net <- suppressWarnings(ZIPLNnetwork(Abundance ~ 1 | Wind, data = trichoptera, zi = "col", penalties = 0.5,
                                                      control = ZIPLNnetwork_param(trace = 0))), "ignored")
  expect_equal(net$models[[1]]$zi_model, "covar")
  expect_error(ZIPLNnetwork(Abundance ~ 1, data = trichoptera, zi = "foo"), "must be one of")
})

test_that("ZIPLN: Routine comparison between the different covariance models",  {
  model_full      <- ZIPLN(Abundance ~ 1, data = trichoptera, control = ZIPLN_param(covariance = "full"     , trace = 0))
  model_diagonal  <- ZIPLN(Abundance ~ 1, data = trichoptera, control = ZIPLN_param(covariance = "diagonal" , trace = 0))
  model_spherical <- ZIPLN(Abundance ~ 1, data = trichoptera, control = ZIPLN_param(covariance = "spherical", trace = 0))
  expect_gte(model_full$loglik  , model_diagonal$loglik)
  expect_gte(model_diagonal$loglik, model_spherical$loglik)
})

test_that("PLN is working with a single variable data matrix",  {
  Y <- matrix(rpois(10, exp(0.5)), ncol = 1)
  colnames(Y) <- "Y"
  expect_is(ZIPLN(Y ~ 1), "ZIPLNfit")

  Y <- matrix(rpois(10, exp(0.5)), ncol = 1)
  expect_is(ZIPLN(Y ~ 1), "ZIPLNfit")
})

test_that("PLN is working with unnamed data matrix",  {
  n = 15; d = 2; p = 4
  Y <- matrix(rpois(n*p, 1), n, p)
  X <- matrix(rnorm(n*d), n, d)
  expect_is(ZIPLN(Y ~ X), "ZIPLNfit")
})

 test_that("ZIPLN is working with different optimization algorithm in NLopt",  {

    MMA    <- ZIPLN(Abundance ~ 1, data = trichoptera, control = ZIPLN_param(backend = "nlopt", config_optim = list(algorithm = "MMA")))
    CCSAQ  <- ZIPLN(Abundance ~ 1, data = trichoptera, control = ZIPLN_param(backend = "nlopt", config_optim = list(algorithm = "CCSAQ")))
    LBFGS  <- ZIPLN(Abundance ~ 1, data = trichoptera, control = ZIPLN_param(backend = "nlopt", config_optim = list(algorithm = "LBFGS")))

    expect_equal(MMA$loglik, CCSAQ$loglik, tolerance = 1e-1) ## Almost equivalent, CCSAQ faster

    expect_error(ZIPLN(Abundance ~ 1, data = trichoptera, control = ZIPLN_param(backend = "nlopt", config_optim = list(algorithm = "nawak"))))
 })


test_that("ZIPLN: Check that univariate ZIPLN models works, with matrix of numeric format",  {
  expect_no_error(uniZIPLN <- ZIPLN(Abundance[,1,drop=FALSE] ~ 1, data = trichoptera))
  expect_no_error(uniZIPLN <- ZIPLN(Abundance[,1] ~ 1, data = trichoptera))
   y <- trichoptera$Abundance[,1]
   expect_no_error(uniZIPLN <- ZIPLN(y ~ 1))
})

test_that("ZIPLN: Check that all univariate ZIPLN models are equivalent with the multivariate diagonal case",  {

  p <- ncol(trichoptera$Abundance)
  Offset <- trichoptera$Offset
  Wind <- trichoptera$Wind

  univariate_full <- lapply(1:p, function(j) {
    Abundance <- trichoptera$Abundance[, j, drop = FALSE]
    ZIPLN(Abundance ~ 1 + offset(log(Offset)) | Wind, control = ZIPLN_param(trace = 0))
  })

  univariate_diagonal <- lapply(1:p, function(j) {
    Abundance <- trichoptera$Abundance[, j, drop = FALSE]
    ZIPLN(Abundance ~ 1 + offset(log(Offset)) | Wind, control = ZIPLN_param(covariance = "diagonal", trace = 0))
  })

  univariate_spherical <- lapply(1:p, function(j) {
    Abundance <- trichoptera$Abundance[, j, drop = FALSE]
    ZIPLN(Abundance ~ 1 + offset(log(Offset)) | Wind, control = ZIPLN_param(covariance = "spherical", trace = 0))
  })

  multivariate_diagonal <-
    ZIPLN(Abundance ~ 1 + offset(log(Offset)) | Wind, data = trichoptera, control = ZIPLN_param(covariance = "diagonal", trace = 0))

  expect_univariate_equivalence(univariate_full, univariate_diagonal, univariate_spherical,
                                multivariate_diagonal)

})

test_that("ZIPLN: the formula can be passed as a variable (#187)",  {
  ## full data set, so that no level of Group is empty
  utils::data("trichoptera", package = "PLNmodels", envir = environment())
  tri  <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
  ctrl <- ZIPLN_param(trace = 0)
  for (f in list(Abundance ~ 1, Abundance ~ 1 + Wind, Abundance ~ 1 + Group,
                 Abundance ~ 1 + Wind | 1 + Group)) {
    expect_is(fit <- ZIPLN(f, tri, control = ctrl), "ZIPLNfit")
    expect_equal(fit$loglik, do.call(ZIPLN, list(f, tri, control = ctrl))$loglik)
    expect_equal(dim(predict(fit, newdata = tri[1:3, ])), c(3L, ncol(tri$Abundance)))
  }
})

## Many zeros that are not excess zeros: the weaker species of each pair of
## competitors is set to 0 where the stronger one dominates (#185, #186)
simulate_competing_community <- function(seed, n = 50, p = 20, width = 10) {
  set.seed(seed)
  x     <- seq(0, 100, length.out = n)
  theta <- runif(p, 0, 100)
  mu    <- log(100) - outer(x, theta, "-")^2 / (2 * width^2)
  Y     <- matrix(rpois(n * p, exp(mu + matrix(rnorm(n * p, 0, 0.5), n, p))), n, p)
  pairs <- matrix(sample(p), ncol = 2)
  for (k in seq_len(nrow(pairs))) {
    a <- pairs[k, 1]; b <- pairs[k, 2]
    Y[Y[, a] > Y[, b], b] <- 0
  }
  keep <- colSums(Y) > 0; rows <- rowSums(Y[, keep]) > 0
  colnames(Y) <- paste0("sp", 1:p)
  suppressWarnings(prepare_data(Y[rows, keep], data.frame(x = x[rows])))
}

test_that("ZIPLN: the objective decreases and the fit is at least as good as PLN's (#185, #186)",  {
  dat <- simulate_competing_community(1)
  pln <- PLN(Abundance ~ 1 + x + I(x^2), dat, control = PLN_param(trace = 0))
  for (backend in c("builtin", "nlopt")) {
    zi <- ZIPLN(Abundance ~ 1 + x + I(x^2), dat, zi = "col",
                control = ZIPLN_param(backend = backend, trace = 0))
    obj <- zi$optim_par$objective
    expect_true(all(diff(obj) <= 1e-6 * abs(obj[-1])))
    expect_equal(zi$optim_par$objective_increases, 0L)
    expect_equal(-zi$loglik, min(obj), tolerance = 1e-6)
  }
  ## ZIPLN nests PLN (pi -> 0)
  zi <- ZIPLN(Abundance ~ 1 + x + I(x^2), dat, zi = "col", control = ZIPLN_param(trace = 0))
  expect_gte(zi$loglik, pln$loglik)
})

test_that("ZIPLN: the objective of a sparse fit includes the penalty and decreases",  {
  dat <- simulate_competing_community(1)
  ## on the covariance scale, where the penalty weights are fixed along the optimization
  zi <- ZIPLN(Abundance ~ 1 + x + I(x^2), dat, control = ZIPLN_param(penalty = 0.2, trace = 0, penalty_scale = "covariance"))
  obj <- zi$optim_par$objective
  expect_true(all(diff(obj) <= 1e-6 * abs(obj[-1])))
  expect_equal(tail(obj, 1),
               -zi$loglik + .5 * zi$n * zi$penalty * sum(abs(zi$penalty_weights * zi$model_par$Omega)))
})

test_that("compute_ZIPLN_starting_point: the 'positive' starting point is consistent",  {
  Y <- as.matrix(trichoptera$Abundance); X <- matrix(1, nrow(Y), 1); O <- log(trichoptera$Offset) %o% rep(1, ncol(Y))
  sp <- compute_ZIPLN_starting_point(Y, X, matrix(NA, 0, 0), O, method = "positive")
  expect_equal(dim(sp$M), dim(Y)); expect_equal(dim(sp$B), c(1, ncol(Y)))
  expect_true(all(sp$R >= 0 & sp$R <= 1))
  expect_true(all(sp$R[Y > 0] == 0))
  expect_true(all(sp$S2 > 0))
  ## on the zeros, the variational means are the fitted latent means
  expect_equal(sp$M[Y == 0], (X %*% sp$B)[Y == 0])
})

test_that("ZIPLN: the default fit keeps the best of the two starting points",  {
  ## counts of abundant species with many structural zeros: the "lm" starting point
  ## explains them by the latent variance, a poorer optimum
  set.seed(81)
  n <- 100; p <- 15
  pi <- runif(p, .3, .6)
  Z <- matrix(rnorm(p, 2, .5), n, p, byrow = TRUE) + matrix(rnorm(n * p, sd = .9), n, p)
  Y <- (1 - matrix(rbinom(n * p, 1, rep(pi, each = n)), n, p)) * matrix(rpois(n * p, exp(Z)), n, p)
  dat <- data.frame(row.names = 1:n); dat$Y <- Y
  fits <- lapply(c(best = "best", lm = "lm", positive = "positive"), function(init)
    ZIPLN(Y ~ 1, data = dat, zi = "col", control = ZIPLN_param(trace = 0, init = init)))
  expect_equal(fits$best$loglik, max(fits$lm$loglik, fits$positive$loglik))
  expect_equal(fits$best$optim_par$init, "positive")
  expect_equal(unname(fits$best$optim_par$objective_starts), c(fits$lm$loglik, fits$positive$loglik))
  expect_gt(fits$positive$loglik - fits$lm$loglik, 50)
  ## the zero-inflation rates are recovered from the "positive" starting point only
  expect_lt(sqrt(mean((fits$best$model_par$Pi[1, ] - pi)^2)), .1)

  ## a user-defined inception gives a single starting point
  again <- ZIPLN(Y ~ 1, data = dat, zi = "col", control = ZIPLN_param(trace = 0, inception = fits$best))
  expect_equal(again$optim_par$init, "inception")
})

test_that("ZIPLN: a starting point that cannot do better is abandoned",  {
  ## geometric decrease towards 10: cannot reach 5, can reach 10.5
  obj <- 10 + 100 * 0.8^(0:39)
  expect_true(PLNmodels:::cannot_beat(obj, target = 5, maxit = 200))
  expect_false(PLNmodels:::cannot_beat(obj, target = 10.5, maxit = 200))
  expect_false(PLNmodels:::cannot_beat(obj[1:20], target = 5, maxit = 200))   # too early to tell
  expect_false(PLNmodels:::cannot_beat(10 + 0 * obj, target = 5, maxit = 200)) # no decrease to extrapolate

  ## on oaks, the "lm" starting point wins and the "positive" one is abandoned, with the
  ## same result as the "lm" fit alone
  data(oaks)
  best <- suppressWarnings(ZIPLN(Abundance ~ 1 + offset(log(Offset)), data = oaks, zi = "col", control = ZIPLN_param(trace = 0)))
  lm   <- suppressWarnings(ZIPLN(Abundance ~ 1 + offset(log(Offset)), data = oaks, zi = "col", control = ZIPLN_param(trace = 0, init = "lm")))
  expect_equal(best$optim_par$init, "lm")
  expect_equal(best$optim_par$abandoned_starts, "positive")
  expect_equal(best$loglik, lm$loglik)
})

test_that("ZIPLN: the SQUAREM acceleration of the outer loop reaches a better bound in fewer iterations",  {
  ## on a fixed point map x -> a x + b, one SQUAREM cycle lands on the fixed point
  state <- list(to_vec = function(par) par$x, from_vec = function(x, par) { par$x <- x; par })
  step  <- function(par) { x <- .9 * par$x + 1; list(parameters = list(x = x), objective = sum((x - 10)^2)) }
  cycle <- PLNmodels:::squarem_cycle(step, list(x = c(0, 5)), Inf, state, step_max = 1e3)
  expect_equal(cycle$new$parameters$x, c(10, 10), tolerance = 1e-6)
  expect_equal(cycle$evaluations, 3L)

  fits <- lapply(c(plain = FALSE, squarem = TRUE), function(acc)
    ZIPLN(Abundance ~ 1, data = trichoptera, zi = "single",
          control = ZIPLN_param(trace = 0, init = "lm", config_optim = list(accelerate = acc))))
  expect_gte(fits$squarem$loglik, fits$plain$loglik - 1e-6)
  expect_lt(fits$squarem$optim_par$iterations, fits$plain$optim_par$iterations)
  expect_equal(fits$squarem$optim_par$message, "converged")

  ## no acceleration for a sparse fit
  sparse <- ZIPLN(Abundance ~ 1, data = trichoptera, zi = "single",
                  control = ZIPLN_param(trace = 0, init = "lm", penalty = .2))
  expect_equal(length(sparse$optim_par$objective), sparse$optim_par$iterations)
})

test_that("ZIPLN: the Newton-CG VE step reaches a better bound than the cell-wise step in fewer iterations",  {
  fit <- ZIPLN(Abundance ~ 1 + Wind, data = trichoptera, zi = "col",
               control = ZIPLN_param(trace = 0, init = "lm"))
  Y <- as.matrix(trichoptera$Abundance); X <- cbind(1, scale(trichoptera$Wind)); n <- nrow(Y)
  data <- list(Y = Y, X = X, O = matrix(0, n, ncol(Y)), w = rep(1, n))
  ## a perturbed start, B profiled as in the outer loop
  set.seed(1)
  M0 <- fit$var_par$M + matrix(rnorm(length(Y), sd = .5), n)
  params <- list(M = M0, S2 = fit$var_par$S2, Pi = fit$model_par$Pi,
                 B = solve(crossprod(X), crossprod(X, M0)), Omega = fit$model_par$Omega)
  ve <- lapply(list(cellwise = list(cg_max = 1L), cg = list(cg_max = 5L), coarse = list(cg_max = 5L, coarse = TRUE)),
               function(co) PLNmodels:::builtin_optimize_vestep_zipln_full(data, params,
                                                                     c(co, list(ftol_in = 1e-8, maxeval = 10000L))))
  ## (the objective keeps decreasing slowly on these data: a latent mean drifts to -Inf)
  expect_lt(tail(ve$cg$monitoring$objective, 1), tail(ve$cellwise$monitoring$objective, 1))
  expect_lt(ve$cg$monitoring$iterations, ve$cellwise$monitoring$iterations)
  ## two-level preconditioner (directions of B): at least as good
  expect_lte(tail(ve$coarse$monitoring$objective, 1), tail(ve$cg$monitoring$objective, 1) + 1e-6 * abs(tail(ve$cg$monitoring$objective, 1)))

  ## default: Newton-CG for a non-sparse covariance with the builtin backend only
  expect_equal(ZIPLN_param()$config_optim$cg_max, 5L)
  expect_null(ZIPLN_param(backend = "nlopt")$config_optim$cg_max)
  expect_null(suppressMessages(ZIPLN_param(penalty = .2))$config_optim$cg_max)
  expect_null(ZIPLNnetwork_param()$config_optim$cg_max)
  expect_true(ZIPLN_param()$config_optim$coarse)
  expect_null(suppressMessages(ZIPLN_param(penalty = .2))$config_optim$coarse)
  expect_null(ZIPLNnetwork_param()$config_optim$coarse)

  ## structural zeros (mollusk): finite, and at least as good as without the coarse correction
  mol <- suppressWarnings(suppressMessages(prepare_data(mollusk$Abundance, mollusk$Covariate)))
  fits <- lapply(c(cellwise = FALSE, coarse = TRUE), function(co)
    suppressWarnings(ZIPLN(Abundance ~ site + season, data = mol,
                           control = ZIPLN_param(trace = 0, config_optim = list(coarse = co)))))
  expect_true(is.finite(fits$coarse$loglik))
  expect_gte(fits$coarse$loglik, fits$cellwise$loglik - 1e-3)
})
