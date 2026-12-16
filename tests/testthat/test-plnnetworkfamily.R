context("test-plnnetworkfamily")

data(trichoptera)
## use a subset t save some time
trichoptera <- prepare_data(trichoptera$Abundance[1:20, 1:5], trichoptera$Covariate[1:20, ])

models <- PLNnetwork(Abundance ~ 1, data = trichoptera)

test_that("PLNnetwork: main function, fields access and methods", {

  expect_equal(getBestModel(models), getBestModel(models, "BIC"))

  Y <- as.matrix(trichoptera$Abundance)
  data = list(
    Y = Y,
    X = model.matrix(Abundance ~ 1, data = trichoptera),
    O = matrix(0, nrow(Y),ncol(Y)),
    w = rep(1, nrow(Y)),
    formula = Abundance ~ 1
  )

  ## extract the data matrices and weights
  ctrl <- PLNmodels:::PLNnetwork_param(trace = 0)

  ## instantiate
  myPLN <- PLNmodels:::PLNnetworkfamily$new(NULL, data, ctrl)

  ## optimize
  myPLN$optimize(data, ctrl$config_optim)

  ## post-treatment
  config_post <- PLNmodels:::config_post_default_PLNnetwork
  config_post$trace <- 0
  myPLN$postTreatment(config_post)

  expect_equal(myPLN$criteria$BIC, models$criteria$BIC)

  expect_network_family(myPLN, "PLNnetworkfit")
})

test_that("PLNnetwork computes the stability path only once.", {

  ## extract_probs fails if stability selection has not been performed.
  expect_error(extract_probs(models),
               "Please perform stability selection using stability_selection(Robject) first", fixed = TRUE)
  set.seed(1077)
  subs <- replicate(2,
                    sample.int(nrow(trichoptera), size = nrow(trichoptera)/2),
                    simplify = FALSE)
  stability_selection(models, subsamples = subs)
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

test_that("PLNnetwork: matrix of penalties work", {

  p <- ncol(trichoptera$Abundance)
  W <- diag(1, p, p)
  W[upper.tri(W)] <- runif(p*(p-1)/2, min = 1, max = 5)
  W[lower.tri(W)] <- t(W)[lower.tri(W)]
  myPLN <- PLNnetwork(Abundance ~ 1, data = trichoptera, control = PLNnetwork_param(penalty_weights = W))

  expect_network_family(myPLN, "PLNnetworkfit", control = PLNnetwork_param(penalty_weights = W))

  ## missspecification of penlaty weights should induce errors
  ## not symmetric
  W <- diag(1, p, p)
  W[upper.tri(W)] <- runif(p*(p-1)/2, min = 1, max = 5)
  expect_error(PLNnetwork(Abundance ~ 1, data = trichoptera, control = PLNnetwork_param(penalty_weights = W)))

  ## not square
  W <- matrix(1, p + 1, p)
  expect_error(PLNnetwork(Abundance ~ 1, data = trichoptera, control = PLNnetwork_param(penalty_weights = W)))

  ## not-positive entries
  W <- matrix(0, p, p)
  expect_error(PLNnetwork(Abundance ~ 1, data = trichoptera, control = PLNnetwork_param(penalty_weights = W)))

})

test_that("PLNnetwork: list of matrices of penalties work", {

  p <- ncol(trichoptera$Abundance)
  W <- diag(1, p, p)
  W[upper.tri(W)] <- runif(p*(p-1)/2, min = 1, max = 5)
  W[lower.tri(W)] <- t(W)[lower.tri(W)]
  list_W <- lapply(seq(1, 1e-2, len = 30), function(rho) rho * W)

  myPLN <- PLNnetwork(Abundance ~ 1, data = trichoptera, control = PLNnetwork_param(penalty_weights = list_W))

  expect_network_family(myPLN, "PLNnetworkfit", control = PLNnetwork_param(penalty_weights = W))

})

## A graphical Lasso that fails (non-finite precision matrix) on the k-th call
## at penalty `failing[[k]]`, and works as usual otherwise
failing_graphical_lasso <- function(failing) {
  calls <- list()
  solver <- graphical_lasso # the genuine one, before it is mocked
  function(S, rho, ...) {
    pen <- format(max(rho))
    calls[[pen]] <<- if (is.null(calls[[pen]])) 1L else calls[[pen]] + 1L
    out <- solver(S, rho, ...)
    if (any(vapply(names(failing), function(k) calls[[pen]] == as.integer(k) &&
                     isTRUE(all.equal(max(rho), failing[[k]])), logical(1)))) {
      out$wi[] <- NaN; out$converged <- FALSE; out$status <- "inner_failure"
    }
    out
  }
}

test_that("PLNnetwork: a failing graphical Lasso does not stop the path (#184)", {
  pens <- c(1, 0.5, 0.2, 0.1)
  ## fail at the second iteration of the first penalty, and at the first
  ## iteration of the third one
  local_mocked_bindings(graphical_lasso = failing_graphical_lasso(list("2" = pens[1], "1" = pens[3])))
  ## on the covariance scale, where the penalty passed to the solver is the one of the fit
  warns <- capture_warnings(
    models <- PLNnetwork(Abundance ~ 1, data = trichoptera, penalties = pens,
                         control = PLNnetwork_param(trace = 0, penalty_scale = "covariance"))
  )
  expect_true(any(grepl("stopped at iteration 2", warns)))
  expect_true(any(grepl("failed at its first iteration", warns)))

  ## the first model is the one of its first iteration, with finite criteria
  first <- models$models[[1]]
  expect_equal(first$optim_par$iterations, 1)
  expect_match(first$optim_par$failure, "graphical Lasso failed")
  expect_true(is.finite(first$loglik))
  expect_true(all(is.finite(as.matrix(first$model_par$Sigma))))

  ## the third one is marked as failed, the others are fitted
  expect_true(is.na(models$models[[3]]$loglik))
  expect_true(all(is.finite(models$criteria$loglik[-3])))
  expect_warning(best <- getBestModel(models, "BIC"), "left out of the selection")
  expect_equal(best$penalty, pens[-3][which.max(models$criteria$BIC[-3])])
})

test_that("PLNnetwork: the top of the default path is the empty network (#180)", {
  ## with an unpenalized diagonal and a diagonal inception, the top of the grid
  ## is the penalty above which the inception, the empty network, is a fixed
  ## point of the alternating optimization: only a pair on the boundary can enter
  data("trichoptera", package = "PLNmodels", envir = environment())
  tri <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
  nets <- PLNnetwork(Abundance ~ 1, data = tri, control = PLNnetwork_param(trace = 0))
  edges <- nets$criteria$n_edges[order(nets$criteria$param, decreasing = TRUE)]
  expect_lte(edges[1], 1)
  expect_gt(max(edges), 10)

  ## the penalized diagonal is still available (it inflates the latent
  ## variances, hence the warning on degenerate species it may raise)
  nets_pen <- suppressWarnings(
    PLNnetwork(Abundance ~ 1, data = tri, control = PLNnetwork_param(trace = 0, penalize_diagonal = TRUE))
  )
  expect_true(all(diag(nets_pen$models[[1]]$penalty_weights) > 0))
  expect_true(all(diag(nets$models[[1]]$penalty_weights) == 0))
})

test_that("PLNnetwork: the fits stopped by maxit_out are flagged, and the diagnostic plot shows the penalized objective", {
  data("trichoptera", package = "PLNmodels", envir = environment())
  tri <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
  nets <- PLNnetwork(Abundance ~ 1 + offset(log(Offset)), data = tri, control = PLNnetwork_param(trace = 0))
  expect_true(all(vapply(nets$models, function(m) m$optim_par$converged, logical(1))))
  expect_true(all(vapply(nets$models, function(m)
    length(m$optim_par$new_floor) == m$optim_par$iterations, logical(1))))

  expect_warning(
    capped <- PLNnetwork(Abundance ~ 1, data = tri, penalties = c(0.3, 0.1),
                         control = PLNnetwork_param(trace = 0, config_optim = list(maxit_out = 1))),
    "stopped at the maximal number of iterations"
  )
  expect_false(any(vapply(capped$models, function(m) m$optim_par$converged, logical(1))))
  expect_true("converged" %in% names(capped$convergence))
  expect_match(plot(capped)$labels$caption, "maxit_out")

  diag_plot <- plot(nets, type = "diagnostic")
  expect_s3_class(diag_plot, "ggplot")
  expect_equal(diag_plot$data$objective,
               unlist(lapply(nets$models, function(m) m$optim_par$pen_objective)))
})
