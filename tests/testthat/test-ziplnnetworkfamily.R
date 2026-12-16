context("test-ziplnnetworkfamily")

data(trichoptera)
## use a subset t save some time
trichoptera <- prepare_data(trichoptera$Abundance[1:20, 1:5], trichoptera$Covariate[1:20, ])

models <- ZIPLNnetwork(Abundance ~ 1, data = trichoptera)

test_that("ZIPLNnetwork: main function, fields access and methods", {

  expect_equal(getBestModel(models), getBestModel(models, "BIC"))

  Y <- as.matrix(trichoptera$Abundance)
  data = list(
    Y = Y,
    X  = model.matrix(Abundance ~ 1, data = trichoptera),
    X0 = matrix(NA,0,0),
    O = matrix(0, nrow(Y),ncol(Y)),
    w = rep(1, nrow(Y)),
    formula = Abundance ~ 1
  )

  ## extract the data matrices and weights
  ctrl <- PLNmodels:::ZIPLNnetwork_param(trace = 0)
  ctrl$ziparam <- "single"

  ## instantiate
  myPLN <- PLNmodels:::ZIPLNnetworkfamily$new(NULL, data, ctrl)

  ## optimize
  myPLN$optimize(data, ctrl$config_optim)

  expect_equal(myPLN$criteria$BIC, models$criteria$BIC)

  expect_network_family(myPLN, "ZIPLNfit_sparse")
})

test_that("ZIPLNnetwork computes the stability path only once.", {

  ## extract_probs fails if stability selection has not been performed.
  expect_error(extract_probs(models),
               "Please perform stability selection using stability_selection(Robject) first", fixed = TRUE)
  set.seed(1077)
  subs <- replicate(2,
                    sample.int(nrow(trichoptera), size = nrow(trichoptera)/2),
                    simplify = FALSE)
  stability_selection(models, subsamples = subs, force = TRUE)
  models$stability_selection(subsamples = subs)
  ## Stability_path has correct dimensions
  p <- getModel(models, index = 1)$p
  expect_equal(dim(models$stability_path),
               c(length(models$penalties) * p*(p-1)/2L, 5))
  ## try to compute it again
  expect_message(stability_selection(models),
                 "Previous stability selection detected. Use \"force = TRUE\" to recompute it.")
  ## extracts the inclusion frequencies
  expect_equal(dim(extract_probs(models, index = 1, format = "matrix")),
               c(p, p))
  expect_length(extract_probs(models, index = 1, format = "vector"),
                p*(p-1)/2)
})

test_that("ZIPLNnetwork: matrix of penalties work", {

  p <- ncol(trichoptera$Abundance)
  W <- diag(1, p, p)
  W[upper.tri(W)] <- runif(p*(p-1)/2, min = 1, max = 5)
  W[lower.tri(W)] <- t(W)[lower.tri(W)]
  myPLN <- ZIPLNnetwork(Abundance ~ 1, data = trichoptera, control = ZIPLNnetwork_param(penalty_weights = W))

  expect_network_family(myPLN, "ZIPLNfit_sparse", control = ZIPLNnetwork_param(penalty_weights = W))

  ## misspecification of penalty weights should induce errors
  ## not symmetric
  W <- diag(1, p, p)
  W[upper.tri(W)] <- runif(p*(p-1)/2, min = 1, max = 5)
  expect_error(ZIPLNnetwork(Abundance ~ 1, data = trichoptera, control = ZIPLNnetwork_param(penalty_weights = W)))

  ## not square
  W <- matrix(1, p + 1, p)
  expect_error(ZIPLNnetwork(Abundance ~ 1, data = trichoptera, control = ZIPLNnetwork_param(penalty_weights = W)))

  ## nonpositive entries
  W <- matrix(0, p, p)
  expect_error(ZIPLNnetwork(Abundance ~ 1, data = trichoptera, control = ZIPLNnetwork_param(penalty_weights = W)))

})

test_that("ZIPLNnetwork: list of matrices of penalties work", {

  p <- ncol(trichoptera$Abundance)
  W <- diag(1, p, p)
  W[upper.tri(W)] <- runif(p*(p-1)/2, min = 1, max = 5)
  W[lower.tri(W)] <- t(W)[lower.tri(W)]
  list_W <- lapply(seq(1, 1e-2, len = 30), function(rho) rho * W)

  myPLN <- ZIPLNnetwork(Abundance ~ 1, data = trichoptera, control = ZIPLNnetwork_param(penalty_weights = list_W))

  expect_network_family(myPLN, "ZIPLNfit_sparse", control = ZIPLNnetwork_param(penalty_weights = W))

})

test_that("ZIPLNnetwork: graphical Lasso convergence is monitored", {
  nonconv <- vapply(models$models, function(m) m$optim_par$glasso_nonconverged, integer(1))
  expect_equal(nonconv, rep(0L, length(models$models)))
})

test_that("ZIPLNfit_sparse shares the EBIC and density conventions of PLNnetworkfit", {

  fit <- getBestModel(models, "BIC")
  p <- fit$p; E <- fit$n_edges

  expect_equal(fit$nb_param, fit$nb_param_zi + fit$nb_param_pln)
  expect_equal(fit$nb_param_pln, as.integer(p * fit$d + p + E))
  expect_equal(fit$EBIC, fit$BIC - 2 * 0.5 * E * log(p))
  expect_equal(fit$density, E / (p * (p - 1) / 2))

  fit$ebic_gamma <- 0
  expect_equal(fit$EBIC, fit$BIC)
  fit$ebic_gamma <- 0.5

  models$ebic_gamma <- 0
  expect_equal(models$criteria$EBIC, models$criteria$BIC)
  models$ebic_gamma <- 0.5
})

test_that("ZIPLNnetwork: the formula can be passed as a variable (#187)", {
  f <- Abundance ~ 1 + Wind
  ctrl <- ZIPLNnetwork_param(trace = 0)
  expect_is(nets <- ZIPLNnetwork(f, data = trichoptera, penalties = c(0.5, 0.1), control = ctrl),
            "ZIPLNnetworkfamily")
  expect_equal(nets$criteria$loglik,
               ZIPLNnetwork(Abundance ~ 1 + Wind, data = trichoptera, penalties = c(0.5, 0.1),
                            control = ctrl)$criteria$loglik)
})

test_that("ZIPLNnetwork: the fits stopped by maxit_out are flagged", {
  data("trichoptera", package = "PLNmodels", envir = environment())
  tri <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
  expect_warning(
    capped <- ZIPLNnetwork(Abundance ~ 1, data = tri, penalties = c(0.3, 0.1),
                           control = ZIPLNnetwork_param(trace = 0, config_optim = list(maxit_out = 2))),
    "stopped at the maximal number of iterations"
  )
  expect_false(any(vapply(capped$models, function(m) m$optim_par$converged, logical(1))))
  expect_true(all(vapply(capped$models, function(m)
    length(m$optim_par$new_floor) == length(m$optim_par$objective), logical(1))))
  expect_s3_class(plot(capped, type = "diagnostic"), "ggplot")
})
