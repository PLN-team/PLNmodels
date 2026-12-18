###############################################################################
## Scale of the l1 penalty and floor on the variational means in network fits
## (penalty_scale and latent_floor in PLNnetwork_param()).
##
## The entries of a precision matrix are not scale invariant, so that a species
## with a large latent variance has nearly free edges under a penalty on the
## covariance scale: a species often absent but abundant when present ends up
## connected to most of the others. The penalty on the correlation scale
## removes this artefact; the floor keeps the latent variances from diverging.
###############################################################################

data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)

test_that("the defaults are the correlation scale and a floor of 1e-3", {
  ctrl <- PLNnetwork_param(trace = 0, n_penalties = 5)
  expect_equal(ctrl$penalty_scale, "correlation")
  expect_equal(ZIPLNnetwork_param()$penalty_scale, "correlation")
  expect_equal(ZIPLN_param()$penalty_scale, "correlation")
  expect_equal(ctrl$latent_floor, 1e-3)
  expect_null(PLNnetwork_param(latent_floor = NULL)$latent_floor)
  nets <- PLNnetwork(Abundance ~ 1, trichoptera, control = ctrl)
  expect_equal(nets$models[[1]]$penalty_scale, "correlation")
  expect_equal(nets$models[[1]]$latent_floor, 1e-3)
  expect_true(all(nets$penalties > 0 & nets$penalties <= 1))
  explicit <- PLNnetwork(Abundance ~ 1, trichoptera,
                         control = PLNnetwork_param(trace = 0, n_penalties = 5, penalty_scale = "correlation"))
  expect_identical(nets$criteria$loglik, explicit$criteria$loglik)
  ## the former behavior
  former <- PLNnetwork(Abundance ~ 1, trichoptera,
                       control = PLNnetwork_param(trace = 0, n_penalties = 5, penalty_scale = "covariance"))
  expect_equal(former$models[[1]]$penalty_scale, "covariance")
  expect_gt(max(former$penalties), 1)

  expect_error(PLNnetwork_param(latent_floor = -1), "latent_floor")
  expect_error(PLNnetwork_param(latent_floor = c(1, 2)), "latent_floor")
  expect_error(PLNnetwork_param(penalty_scale = "nawak"))
})

test_that("penalties given by the user are handled according to the scale", {
  f <- Abundance ~ 1
  ## (fitted to convergence: a fit stopped by maxit_out raises a warning)
  quiet <- function(...) PLNnetwork_param(trace = 0, config_optim = list(maxit_out = 500), ...)
  ## a scale chosen explicitly: the penalties are used as they are, silently
  expect_no_warning(expect_no_message(
    a <- PLNnetwork(f, trichoptera, penalties = c(3, 0.3), control = quiet(penalty_scale = "covariance"))))
  expect_equal(a$penalties, c(3, 0.3))
  expect_no_warning(expect_no_message(
    b <- PLNnetwork(f, trichoptera, penalties = c(3, 0.3), control = quiet(penalty_scale = "correlation"))))
  expect_equal(b$penalties, c(3, 0.3))
  expect_equal(b$models[[1]]$n_edges, 0) # no correlation is above 1

  ## the scale left to its default, penalties below 1: taken on the correlation
  ## scale, with a message (once per session) on how to get the former behavior
  rlang::reset_message_verbosity("PLNmodels_penalty_scale")
  expect_message(d <- PLNnetwork(f, trichoptera, penalties = c(0.5, 0.1), control = quiet()),
                 "penalty_scale = \"covariance\"")
  expect_equal(d$penalties, c(0.5, 0.1))
  expect_no_message(PLNnetwork(f, trichoptera, penalties = c(0.5, 0.1), control = quiet()))

  ## penalties above 1 cannot be on the correlation scale: they are converted
  ## from the covariance scale, with a warning
  expect_warning(e <- PLNnetwork(f, trichoptera, penalties = c(3, 1, 0.3), control = quiet()),
                 "covariance scale")
  expect_true(all(e$penalties < c(3, 1, 0.3)))
  expect_equal(e$penalties / c(3, 1, 0.3), rep(e$penalties[1] / 3, 3)) # a single factor
  expect_gt(max(e$criteria$n_edges), 0)
  ## the stability selection keeps the penalties of the collection as they are
  subs <- replicate(2, sample.int(nrow(trichoptera), 30), simplify = FALSE)
  expect_no_warning(capture.output(e$stability_selection(subsamples = subs)))

  ## the same for ZIPLNnetwork, and for the penalty of a sparse ZIPLN fit
  expect_warning(ZIPLNnetwork(f, trichoptera, penalties = c(3, 0.3), control = ZIPLNnetwork_param(trace = 0)),
                 "covariance scale")
  expect_warning(ZIPLN_param(penalty = 2), "network will be empty")
  expect_no_warning(ZIPLN_param(penalty = 2, penalty_scale = "covariance"))
})

test_that("the penalty on the correlation scale is the graphical Lasso on the correlation matrix", {
  set.seed(1)
  p <- 8
  S <- crossprod(matrix(rnorm(30 * p), 30, p)) / 30 * tcrossprod(10^runif(p, -1, 1))
  W <- matrix(1, p, p); diag(W) <- 0
  rho <- PLNmodels:::glasso_penalty(0.2, W, S, "correlation")
  expect_equal(rho, 0.2 * W * tcrossprod(sqrt(diag(S))))
  expect_equal(PLNmodels:::glasso_penalty(0.2, W, S, "covariance"), 0.2 * W)
  ## Omega = D^-1/2 Theta D^-1/2, with Theta the solution on the correlation matrix
  d <- sqrt(diag(S))
  expect_equal(graphical_lasso(S, rho)$wi, graphical_lasso(cov2cor(S), 0.2 * W)$wi / tcrossprod(d),
               tolerance = 1e-8)
})

test_that("pen_loglik is the criterion that the alternating optimization maximizes, on both scales", {
  n <- nrow(trichoptera)
  for (scale in c("correlation", "covariance")) {
    nets <- PLNnetwork(Abundance ~ 1, trichoptera,
                       control = PLNnetwork_param(trace = 0, n_penalties = 4, penalty_scale = scale))
    for (m in nets$models) {
      expect_equal(m$pen_loglik, -tail(m$optim_par$pen_objective, 1))
      expect_lte(m$pen_loglik, m$loglik)
    }
    expect_equal(nets$criteria$pen_loglik, vapply(nets$models, function(m) m$pen_loglik, numeric(1)))
    ## on the covariance scale, the penalty does not depend on S
    if (scale == "covariance") for (m in nets$models) {
      rho <- PLNmodels:::glasso_penalty(m$penalty, m$penalty_weights, m$model_par$Sigma, scale)
      expect_equal(m$pen_loglik, m$loglik - .5 * n * sum(abs(rho * as.matrix(m$model_par$Omega))))
    }
    ## for a sparse ZIPLN fit, it is the objective of the optimization
    zi <- ZIPLNnetwork(Abundance ~ 1, trichoptera,
                       control = ZIPLNnetwork_param(trace = 0, n_penalties = 3, penalty_scale = scale))
    for (m in zi$models) expect_equal(m$pen_loglik, -tail(m$optim_par$objective, 1))
  }
})

test_that("the scale of the penalty is fixed along a fit, so that the alternating optimization is an ascent (#203)", {
  ## without the floor, whose projection is not an ascent step; the VE step is partial
  ## (maxit_ve = 1) but its line search makes it an ascent
  nets <- PLNnetwork(Abundance ~ 1, trichoptera,
                     control = PLNnetwork_param(trace = 0, n_penalties = 6, latent_floor = NULL))
  zi <- suppressWarnings(ZIPLNnetwork(Abundance ~ 1, trichoptera,
                                      control = ZIPLNnetwork_param(trace = 0, n_penalties = 3, latent_floor = NULL)))
  increases <- function(obj) if (length(obj) < 2) 0 else max(diff(obj) / abs(obj[-1]))
  for (m in nets$models) expect_lte(increases(m$optim_par$pen_objective), 1e-10)
  for (m in zi$models)   expect_lte(increases(m$optim_par$objective), 1e-10)
})

test_that("PLNnetwork: on the correlation scale the penalties are between 0 and 1, from the empty network", {
  nets <- PLNnetwork(Abundance ~ 1, trichoptera,
                     control = PLNnetwork_param(trace = 0, penalty_scale = "correlation"))
  expect_true(all(nets$penalties > 0 & nets$penalties <= 1))
  expect_true(all(vapply(nets$models, function(m) m$penalty_scale, character(1)) == "correlation"))
  edges <- nets$criteria$n_edges[order(nets$criteria$param, decreasing = TRUE)]
  expect_lte(edges[1], 1)
  expect_gt(max(edges), 10)
  expect_true(all(is.finite(nets$criteria$loglik)))
  expect_is(getBestModel(nets, "BIC"), "PLNnetworkfit")
})

test_that("PLNnetwork: the floor bounds the degenerate species, and only them", {
  O <- log(trichoptera$Offset)
  X <- model.matrix(~ 1, trichoptera)
  f <- Abundance ~ 1 + offset(log(Offset))
  floor <- 1e-1 # high enough to bind on these data

  ## no degenerate species on these data: the floor leaves the fit exactly as it is
  free  <- PLNnetwork(f, trichoptera, control = PLNnetwork_param(trace = 0, n_penalties = 5, latent_floor = NULL))
  quiet <- PLNnetwork(f, trichoptera, control = PLNnetwork_param(trace = 0, n_penalties = 5, latent_floor = floor))
  expect_equal(vapply(quiet$models, function(m) m$optim_par$n_floor, numeric(1)), rep(0, 5))
  expect_true(all(lengths(lapply(quiet$models, function(m) m$floored_species)) == 0))
  expect_identical(quiet$criteria$n_edges, free$criteria$n_edges)
  expect_identical(quiet$criteria$loglik, free$criteria$loglik)
  expect_null(free$models[[1]]$latent_floor)
  expect_length(free$models[[1]]$floored_species, 0)

  ## a low threshold of the floor stands for degenerate species
  nets <- suppressWarnings( # the floored species are reported in a warning
    PLNnetwork(f, trichoptera, control = PLNnetwork_param(trace = 0, n_penalties = 5, latent_floor = floor,
                                                          config_optim = list(floor_threshold = 3)))
  )
  floored <- lapply(nets$models, function(m) m$floored_species)
  expect_gt(length(floored[[5]]), 0)
  expect_lt(length(floored[[5]]), nets$models[[5]]$p)
  ## a species bounded at a penalty stays so down the path
  for (k in 2:5) expect_true(all(floored[[k - 1]] %in% floored[[k]]))
  for (m in nets$models) {
    expect_equal(m$latent_floor, floor)
    counts <- exp(O + m$var_par$M)
    bounded <- colnames(trichoptera$Abundance) %in% m$floored_species
    ## the bounded species are above the floor, the others are free to go below
    if (any(bounded)) expect_gte(min(counts[, bounded]), floor * (1 - 1e-10))
    expect_equal(m$optim_par$n_floor, sum(counts[, bounded] <= floor * (1 + 1e-10)))
    ## the lower bound is the one of the parameters returned
    expect_equal(m$loglik, sum(PLNmodels:::elbo_fixed_precision(
      as.matrix(trichoptera$Abundance), X, matrix(O, nrow(X), m$p), m$model_par$B,
      m$var_par$M, m$var_par$S2, m$model_par$Omega)), tolerance = 1e-8)
  }
  last <- nets$models[[5]]
  expect_gt(last$optim_par$n_floor, 0)
  expect_lt(min(exp(O + last$var_par$M)[, !colnames(trichoptera$Abundance) %in% last$floored_species]), floor)
})

test_that("the projection on the floor sets the variance of the bounded cells to its optimum", {
  set.seed(2)
  n <- 12; p <- 4
  data <- list(Y = matrix(rpois(n * p, 2), n, p), X = matrix(1, n, 1), O = matrix(0, n, p), w = rep(1, n))
  Omega <- diag(runif(p, 0.5, 2))
  out <- list(M = matrix(rnorm(n * p, -3, 2), n, p), S2 = matrix(0.5, n, p), B = matrix(0, 1, p))
  out$Z <- data$O + out$M; out$A <- exp(out$Z + out$S2 / 2); out$Sigma <- diag(p)
  floor <- 0.05
  below <- out$M < log(floor)
  proj <- PLNmodels:::project_latent_floor(out, data, Omega, floor)
  expect_equal(proj$n_floor, sum(below))
  expect_true(all(proj$M >= log(floor)))
  expect_equal(proj$M[!below], out$M[!below])
  expect_equal(proj$S2[!below], out$S2[!below])
  ## 1 / S2 = Omega_jj + exp(O + M + S2 / 2) on the bounded cells
  om <- matrix(diag(Omega), n, p, byrow = TRUE)
  expect_equal(1 / proj$S2[below], (om + exp(proj$M + proj$S2 / 2))[below], tolerance = 1e-8)
  ## B, Z, A and the bound are those of the projected parameters; Sigma is dropped
  expect_equal(as.vector(proj$B), colMeans(proj$M))
  expect_equal(proj$Z, data$O + proj$M)
  expect_equal(proj$A, exp(proj$Z + proj$S2 / 2))
  expect_null(proj$Sigma)
  expect_equal(proj$Ji, PLNmodels:::elbo_fixed_precision(data$Y, data$X, data$O, proj$B, proj$M, proj$S2, Omega))

  ## restricted to some species, the others are left as they are
  some <- c(TRUE, FALSE, TRUE, FALSE)
  part <- PLNmodels:::project_latent_floor(out, data, Omega, floor, some)
  expect_equal(part$M[, !some], out$M[, !some])
  expect_equal(part$S2[, !some], out$S2[, !some])
  expect_true(all(part$M[, some] >= log(floor)))
  expect_equal(part$n_floor, sum(below[, some]))
})

test_that("the optimal variational variance solves its equation, for PLN and ZIPLN", {
  z <- c(-5, -1, 0, 2); omega <- c(0.5, 2, 0.01, 1)
  ## 1 / s = omega + weight * exp(z + s / 2)
  s1 <- PLNmodels:::optimal_variational_variance(z, omega)
  expect_equal(1 / s1, omega + exp(z + s1 / 2), tolerance = 1e-8)
  weight <- c(0.3, 1, 0.9, 0.05)
  s2 <- PLNmodels:::optimal_variational_variance(z, omega, weight)
  expect_equal(1 / s2, omega + weight * exp(z + s2 / 2), tolerance = 1e-8)
  ## a null weight (a cell that is a structural zero for sure) gives 1 / omega
  expect_equal(PLNmodels:::optimal_variational_variance(z, omega, rep(0, 4)), 1 / omega, tolerance = 1e-8)
})

test_that("ZIPLNnetwork: the floor bounds the degenerate species, and only them", {
  expect_equal(ZIPLNnetwork_param()$latent_floor, 1e-3)
  expect_equal(ZIPLN_param()$latent_floor, 1e-3)
  expect_null(ZIPLNnetwork_param(latent_floor = NULL)$latent_floor)
  expect_error(ZIPLNnetwork_param(latent_floor = 0), "latent_floor")
  O <- log(trichoptera$Offset)
  f <- Abundance ~ 1 + offset(log(Offset))
  floor <- 1e-1

  ## no degenerate species on these data: the floor leaves the fit exactly as it is
  free  <- ZIPLNnetwork(f, trichoptera, control = ZIPLNnetwork_param(trace = 0, n_penalties = 4, latent_floor = NULL))
  quiet <- ZIPLNnetwork(f, trichoptera, control = ZIPLNnetwork_param(trace = 0, n_penalties = 4, latent_floor = floor))
  expect_identical(quiet$criteria$loglik, free$criteria$loglik)
  expect_identical(quiet$criteria$n_edges, free$criteria$n_edges)
  expect_true(all(lengths(lapply(quiet$models, function(m) m$floored_species)) == 0))
  expect_null(free$models[[1]]$latent_floor)

  ## a low threshold stands for degenerate species
  old <- options(PLNmodels.latent_variance_threshold = 3)
  on.exit(options(old))
  nets <- suppressWarnings( # the degenerate species are reported in a warning
    ZIPLNnetwork(f, trichoptera, control = ZIPLNnetwork_param(trace = 0, n_penalties = 4, latent_floor = floor))
  )
  floored <- lapply(nets$models, function(m) m$floored_species)
  expect_gt(length(floored[[4]]), 0)
  expect_lt(length(floored[[4]]), nets$models[[4]]$p)
  for (k in 2:4) expect_true(all(floored[[k - 1]] %in% floored[[k]]))
  for (m in nets$models) {
    expect_equal(m$latent_floor, floor)
    counts <- exp(O + m$var_par$M)
    bounded <- colnames(trichoptera$Abundance) %in% m$floored_species
    if (any(bounded)) expect_gte(min(counts[, bounded]), floor * (1 - 1e-10))
    expect_true(all(is.finite(m$var_par$S2)) && all(m$var_par$R >= 0 & m$var_par$R <= 1))
    expect_true(is.finite(m$loglik))
  }
  ## a single sparse ZIPLN fit takes the floor too
  one <- suppressWarnings(ZIPLN(f, trichoptera, control = ZIPLN_param(trace = 0, penalty = 0.3, latent_floor = floor)))
  expect_equal(one$latent_floor, floor)
  bounded <- colnames(trichoptera$Abundance) %in% one$floored_species
  if (any(bounded)) expect_gte(min(exp(O + one$var_par$M)[, bounded]), floor * (1 - 1e-10))
})

test_that("ZIPLNnetwork and stability selection follow the scale of the penalty", {
  tri <- trichoptera[1:25, ]
  tri$Abundance <- tri$Abundance[, 1:6]
  zi <- ZIPLNnetwork(Abundance ~ 1, tri, control = ZIPLNnetwork_param(trace = 0, n_penalties = 4, penalty_scale = "correlation"))
  expect_true(all(zi$penalties > 0 & zi$penalties <= 1))
  expect_equal(zi$models[[1]]$penalty_scale, "correlation")
  expect_true(all(is.finite(zi$criteria$loglik)))

  nets <- PLNnetwork(Abundance ~ 1, tri,
                     control = PLNnetwork_param(trace = 0, n_penalties = 4, penalty_scale = "correlation", latent_floor = 1e-3))
  subs <- replicate(2, sample.int(nrow(tri), 15), simplify = FALSE)
  capture.output(nets$stability_selection(subsamples = subs))
  expect_false(is.null(nets$stability_path))
})

test_that("a species absent from a group of samples is not a hub on the correlation scale", {
  skip_on_cran()
  ## a sparse network on 20 species, 60 samples; two species are then made
  ## absent from 65 % of the samples, and the model is fitted without the
  ## covariate that would explain it
  set.seed(3)
  n <- 60; p <- 20
  A <- matrix(0, p, p); A[upper.tri(A)] <- rbinom(p * (p - 1) / 2, 1, 0.1); A <- A + t(A)
  Omega <- 0.5 * A; diag(Omega) <- rowSums(abs(Omega)) + 0.1
  Z <- matrix(rnorm(n * p), n, p) %*% chol(cov2cor(solve(Omega))) + matrix(runif(p, 2, 4), n, p, byrow = TRUE)
  Y <- matrix(rpois(n * p, exp(Z)), n, p, dimnames = list(paste0("s", 1:n), paste0("sp", 1:p)))
  contaminated <- c(3, 11)
  for (j in contaminated) Y[sample(n, round(0.65 * n)), j] <- 0
  dat <- suppressMessages(prepare_data(Y, data.frame(id = 1:n, row.names = rownames(Y)), offset = "none"))

  ## share of the edges touching a contaminated species, in the model with the true number of edges
  contaminated_share <- function(nets) {
    n_edges <- vapply(nets$models, function(m) m$n_edges, numeric(1))
    net <- as.matrix(nets$models[[which.min(abs(n_edges - sum(A) / 2))]]$latent_network("support"))
    (sum(net) / 2 - sum(net[-contaminated, -contaminated]) / 2) / (sum(net) / 2)
  }
  covariance  <- suppressWarnings(PLNnetwork(Abundance ~ 1, dat, control = PLNnetwork_param(trace = 0, min_ratio = 0.05, penalty_scale = "covariance")))
  correlation <- suppressWarnings(PLNnetwork(Abundance ~ 1, dat, control = PLNnetwork_param(trace = 0, min_ratio = 0.05, penalty_scale = "correlation")))
  ## 2 species out of 20: about 20 % of the edges would touch them by chance
  expect_gt(contaminated_share(covariance), 0.5)
  expect_lt(contaminated_share(correlation), 0.3)
})

test_that("the ratchet bounds the scale of the semi-degenerate species only", {
  s <- c(1, 2, 3)
  expect_equal(ratchet_scale_min(s, 5), c(0, 0, 3))
  expect_equal(ratchet_scale_min(s, 0), s)
  expect_equal(ratchet_scale_min(s), s)
  expect_null(ratchet_scale_min(NULL, 5))
  expect_equal(penalty_scale_of(diag(c(4, 1, 1)), c(0, 0, 3)), c(2, 1, 3))
})

test_that("a fit is made again when the scale of a semi-degenerate species jumped during it", {
  expect_true(scale_jumps(list(scale = c(1, 2, 3), end_scale = c(1, 4, 3)), 5)[2])
  expect_false(any(scale_jumps(list(scale = c(1, 2, 3), end_scale = c(1, 2.5, 3)), 5)))   # below 1.5 times
  expect_false(any(scale_jumps(list(scale = c(1, 1, 3), end_scale = c(1, 2, 3)), 5)))     # variance below 5
  expect_false(any(scale_jumps(list(scale = NULL, end_scale = NULL), 5)))                 # covariance scale
  for (cfg in list(PLNnetwork_param()$config_optim, ZIPLNnetwork_param()$config_optim)) expect_true(cfg$scale_refit)

  ## without offsets, a species of trichoptera jumps at the fifth penalty
  f <- Abundance ~ 1
  fits <- list(
    suppressWarnings(PLNnetwork(f, trichoptera, control = PLNnetwork_param(trace = 0, n_penalties = 8))),
    suppressWarnings(ZIPLNnetwork(f, trichoptera[1:30, ], control = ZIPLNnetwork_param(trace = 0, n_penalties = 5)))
  )
  for (nets in fits) {
    refits <- vapply(nets$models, function(m) m$optim_par$refits, integer(1))
    expect_true(all(refits >= 0 & refits <= 5))
    ## after the refits, no species has jumped any more, unless the refits ran out
    for (m in nets$models[refits < 5]) expect_false(any(scale_jumps(m$optim_par, 5)))
  }
  expect_gt(sum(vapply(fits[[1]]$models, function(m) m$optim_par$refits, integer(1))), 0)
  ## without refit, the count is zero
  none <- suppressWarnings(PLNnetwork(f, trichoptera, control = PLNnetwork_param(trace = 0, n_penalties = 8,
                                                                                 config_optim = list(scale_refit = FALSE))))
  expect_true(all(vapply(none$models, function(m) m$optim_par$refits, integer(1)) == 0))
})

test_that("with scale_ratchet, the scale of the penalty of a semi-degenerate species never decreases along the path", {
  f <- Abundance ~ 1 + offset(log(Offset))
  for (cfg in list(PLNnetwork_param()$config_optim, ZIPLNnetwork_param()$config_optim)) {
    expect_true(cfg$scale_ratchet)
    expect_equal(cfg$ratchet_threshold, 5)
    expect_equal(cfg$maxit_out, 200)
  }
  expect_equal(PLNnetwork_param()$config_optim$floor_threshold, 30)

  scales <- function(nets) sapply(nets$models, function(m) m$optim_par$scale)
  ## once its latent variance has exceeded the threshold, the scale of a species never decreases
  ratcheted <- function(s, threshold) {
    latched <- t(apply(s^2 > threshold, 1, cumsum)) > 0
    all(diff(t(s))[t(latched[, -ncol(s)])] >= 0)
  }
  low <- PLNnetwork(f, trichoptera, control = PLNnetwork_param(trace = 0, n_penalties = 8,
                                                               config_optim = list(ratchet_threshold = 1)))
  s <- scales(low)
  expect_equal(dim(s), c(low$models[[1]]$p, 8))
  expect_true(any(s^2 > 1))
  expect_true(ratcheted(s, 1))
  ## a null threshold applies the ratchet to all the species
  all_species <- PLNnetwork(f, trichoptera, control = PLNnetwork_param(trace = 0, n_penalties = 8,
                                                                       config_optim = list(ratchet_threshold = 0)))
  expect_true(all(diff(t(scales(all_species))) >= 0))
  ## without the ratchet, the scale is that of the starting point of each fit
  free <- PLNnetwork(f, trichoptera, control = PLNnetwork_param(trace = 0, n_penalties = 8,
                                                                config_optim = list(scale_ratchet = FALSE)))
  expect_equal(scales(free)[, 1], s[, 1])

  ## ZIPLNnetwork
  tri <- trichoptera[1:30, ]
  zi <- suppressWarnings(ZIPLNnetwork(Abundance ~ 1, tri, control = ZIPLNnetwork_param(trace = 0, n_penalties = 5,
                                                                      config_optim = list(ratchet_threshold = 0))))
  expect_true(all(diff(t(scales(zi))) >= 0))
})
