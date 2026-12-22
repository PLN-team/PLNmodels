## Missing counts (NA), assumed missing at random: left out of the Poisson part of
## the bound, the Gaussian part keeping the whole latent vector.

data(trichoptera)
tr <- suppressMessages(prepare_data(trichoptera$Abundance, trichoptera$Covariate))
set.seed(42)
Y_na <- as.matrix(tr$Abundance)
miss <- sample(length(Y_na), round(0.1 * length(Y_na)))
Y_na[miss] <- NA
tr_na <- tr; tr_na$Abundance <- Y_na

test_that("the VE step leaves the missing counts out: diagonal Omega, cells independent", {
  ## at fixed (B, Omega) diagonal, each cell solves its own problem: the observed ones as
  ## without missing counts, the missing ones at the prior (M = XB, S2 = sigma2)
  Y <- as.matrix(tr$Abundance); n <- nrow(Y); p <- ncol(Y)
  X <- matrix(1, n, 1); O <- log(tr$Offset) %o% rep(1, p)
  B <- matrix(colMeans(log(1 + Y) - O), 1); sigma2 <- seq(0.5, 2, length.out = p)
  params <- list(M = log(1 + Y), S2 = matrix(.1, n, p), B = B, Omega = diag(1 / sigma2))
  cfg <- list(ftol_in = 1e-14, maxeval = 10000L)
  for (backend in c("builtin", "nlopt")) {
    ve <- get(paste0(backend, "_optimize_vestep_diagonal"), envir = asNamespace("PLNmodels"))
    cfg_b <- if (backend == "nlopt")
      modifyList(PLN_param(backend = "nlopt")$config_optim, list(ftol_rel = 1e-14, xtol_rel = 1e-14, maxeval = 10000L)) else cfg
    full <- ve(list(Y = Y,    X = X, O = O, w = rep(1, n)), params, cfg_b)
    na   <- ve(list(Y = Y_na, X = X, O = O, w = rep(1, n)), params, cfg_b)
    expect_equal(na$M[-miss],  full$M[-miss],  tolerance = 1e-5)
    expect_equal(na$S2[-miss], full$S2[-miss], tolerance = 1e-5)
    expect_equal(na$M[miss],  (X %*% B)[miss], tolerance = 1e-5)
    expect_equal(na$S2[miss], (matrix(1, n, 1) %*% sigma2)[miss], tolerance = 1e-5)
    ## the bound of a sample only counts its observed cells
    expect_true(all(is.finite(na$Ji)))
  }
})

test_that("PLN with missing counts: stationary on the missing cells, bound of the observed ones", {
  for (cov in c("full", "diagonal", "spherical")) for (backend in c("builtin", "nlopt")) {
    fit <- suppressMessages(PLN(Abundance ~ 1 + offset(log(Offset)), data = tr_na,
               control = PLN_param(covariance = cov, backend = backend, trace = 0,
                                   config_optim = list(ftol_rel = 1e-12, ftol_em = 1e-12, ftol_in = 1e-12))))
    expect_false(anyNA(fit$fitted))
    expect_false(anyNA(coef(fit)))
    expect_true(is.finite(fit$loglik))
    Omega <- as.matrix(fit$model_par$Omega)
    M <- fit$var_par$M; S2 <- fit$var_par$S2
    ## missing cells: no Poisson term, the gradient in (M, S2) is the Gaussian one
    R <- M - matrix(1, nrow(M), 1) %*% coef(fit)
    ## nlopt (full) stops at maxeval before reaching these tolerances, at a point that depends
    ## on the BLAS: looser checks
    if (cov == "full")
      expect_lt(max(abs((R %*% Omega)[miss])), if (backend == "builtin") 1e-3 else 0.1)
    expect_equal(S2[miss], (matrix(1, nrow(M), 1) %*% diag(Omega))[miss]^-1,
                 tolerance = if (backend == "builtin") 1e-3 else 2e-2)
    ## the bound computed in R (observed cells only) matches the one of the optimizer
    Ji <- PLNmodels:::elbo_fixed_precision(Y_na, matrix(1, nrow(M), 1), log(tr$Offset) %o% rep(1, ncol(M)),
                                           coef(fit), M, S2, Omega)
    expect_equal(sum(Ji), fit$loglik, tolerance = 1e-6)
  }
})

test_that("missing counts: the bound and the Poisson log-likelihood only count the observed cells", {
  Y <- as.matrix(tr$Abundance)
  lambda <- log(1 + Y)
  Y1 <- Y; Y1[miss] <- NA
  ll_full <- PLNmodels:::logLikPoisson(Y, lambda)
  ll_na   <- PLNmodels:::logLikPoisson(Y1, lambda)
  ll_cells <- dpois(Y, exp(lambda), log = TRUE)
  expect_equal(ll_full - ll_na, sum(ll_cells[miss]), tolerance = 1e-3)
})

test_that("missing counts: R2, variances, tests and predictions are defined", {
  fit <- suppressMessages(PLN(Abundance ~ 1 + Temperature + offset(log(Offset)), data = tr_na,
                              control = PLN_param(trace = 0)))
  expect_true(is.finite(fit$R_squared))
  expect_false(anyNA(standard_error(fit, "sandwich")))
  expect_false(anyNA(confint(fit)))
  expect_true(all(fit$nb_nonzero <= colSums(tr$Abundance > 0)))
  ## the latent positions of new samples with missing counts
  pred <- predict(fit, newdata = tr_na, responses = tr_na$Abundance, type = "response")
  expect_false(anyNA(pred))
})

test_that("missing counts in the models built on PLN, and an error for PLNPCA and torch", {
  expect_no_error(suppressMessages(
    PLNnetwork(Abundance ~ 1 + offset(log(Offset)), data = tr_na, control = PLNnetwork_param(trace = 0, n_penalties = 3))))
  expect_no_error(suppressMessages(
    PLNLDA(Abundance ~ 0 + offset(log(Offset)), grouping = Group, data = tr_na, control = PLNLDA_param(trace = 0))))
  expect_error(PLNPCA(Abundance ~ 1, data = tr_na, ranks = 1), "missing counts")
  expect_error(PLN(Abundance ~ 1, data = tr_na, control = PLN_param(backend = "torch")), "torch")
})

test_that("no missing count: the mask changes nothing", {
  fit <- PLN(Abundance ~ 1 + offset(log(Offset)), data = tr, control = PLN_param(trace = 0))
  expect_null(PLNmodels:::observed_mask(as.matrix(tr$Abundance)))
  expect_identical(PLNmodels:::fill_missing(as.matrix(tr$Abundance)), as.matrix(tr$Abundance))
  expect_true(is.finite(fit$loglik))
})

## PLNmixture ---------------------------------------------------------------------

test_that("PLNmixture with missing counts: one component is PLN, absent species and predictions", {
  ## a single component is the PLN model: same bound on the observed counts
  for (cov in c("full", "spherical")) {
    mix <- suppressMessages(PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = tr_na, clusters = 1,
                                       control = PLNmixture_param(covariance = cov, trace = 0,
                                                                  config_optim = list(ftol_out = 1e-10, maxit_out = 500))))
    pln <- suppressMessages(PLN(Abundance ~ 1 + offset(log(Offset)), data = tr_na,
                                control = PLN_param(covariance = cov, trace = 0)))
    expect_equal(mix$models[[1]]$loglik, pln$loglik, tolerance = 1e-4)
  }
  ## tied covariances, the species absent from a group, the posterior of new samples
  mix <- suppressMessages(PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = tr_na, clusters = 2,
                                     control = PLNmixture_param(covariance = "diagonal_shared", trace = 0)))
  fit <- mix$models[[1]]
  expect_false(anyNA(fit$absent_species))
  expect_false(anyNA(fitted(fit)))
  expect_true(all(is.finite(mix$criteria$ICL)))
  pred <- predict(fit, newdata = tr_na, type = "posterior")
  expect_false(anyNA(pred))
  expect_equal(unname(rowSums(pred)), rep(1, nrow(pred)))
})

## ZIPLN --------------------------------------------------------------------------

test_that("ZIPLN VE step: a missing count is neither a zero nor a count (diagonal Omega)", {
  ## at fixed (Omega, Pi), Omega diagonal, each cell solves its own problem: the observed
  ## ones as without missing counts, the missing ones at the prior (M = 0, S2 = sigma2,
  ## R = Pi). No covariate: the builtin VE step profiles B, which couples the cells; the
  ## means of the species go into the offsets.
  Y <- as.matrix(tr$Abundance); n <- nrow(Y); p <- ncol(Y)
  O <- log(tr$Offset) %o% rep(1, p)
  O <- O + matrix(colMeans(log(1 + Y) - O), n, p, byrow = TRUE)
  X <- matrix(0, n, 0); B <- matrix(0, 0, p); sigma2 <- seq(0.5, 2, length.out = p)
  Pi <- matrix(seq(0.05, 0.4, length.out = p), n, p, byrow = TRUE)
  params <- list(M = log(1 + Y) - O, S2 = matrix(.1, n, p), B = B, Omega = diag(1 / sigma2), Pi = Pi)
  for (backend in c("builtin", "nlopt")) {
    ve <- PLNmodels:::zipln_MS_fn(backend, "diagonal")
    cfg <- if (backend == "nlopt")
      modifyList(ZIPLN_param(backend = "nlopt")$config_optim, list(ftol_rel = 1e-14, xtol_rel = 1e-14, maxeval = 10000L))
    else list(ftol_in = 1e-14, maxeval = 10000L)
    ## nlopt fixes R at the starting point: a few VE steps from the previous output
    run <- function(Y) {
      out <- ve(list(Y = Y, X = X, O = O, w = rep(1, n)), params, cfg)
      if (backend == "nlopt") for (k in 1:30)
        out <- ve(list(Y = Y, X = X, O = O, w = rep(1, n)), modifyList(params, out[c("M", "S2")]), cfg)
      out
    }
    full <- run(Y); na <- run(Y_na)
    expect_equal(na$M[-miss],  full$M[-miss],  tolerance = 1e-4)
    expect_equal(na$S2[-miss], full$S2[-miss], tolerance = 1e-4)
    expect_equal(na$R[-miss],  full$R[-miss],  tolerance = 1e-4)
    expect_equal(na$M[miss],  rep(0, length(miss)), tolerance = 1e-4)
    expect_equal(na$S2[miss], (matrix(1, n, 1) %*% sigma2)[miss], tolerance = 1e-4)
    expect_equal(na$R[miss],  Pi[miss])
  }
})

test_that("ZIPLN with missing counts: R = Pi on them, left out of the bound and of the ZI M step", {
  for (zi in c("single", "col", "covar")) for (backend in c("builtin", "nlopt")) {
    fit <- suppressMessages(
      if (zi == "covar") ZIPLN(Abundance ~ 1 + offset(log(Offset)) | 1 + Wind, data = tr_na,
                               control = ZIPLN_param(backend = backend, trace = 0))
      else ZIPLN(Abundance ~ 1 + offset(log(Offset)), data = tr_na, zi = zi,
                 control = ZIPLN_param(backend = backend, trace = 0)))
    R <- fit$var_par$R; Pi <- fit$model_par$Pi
    expect_equal(R[miss], Pi[miss])
    expect_false(anyNA(fitted(fit)))
    expect_true(all(is.finite(c(fit$loglik, fit$BIC, fit$ICL))))
    ## the bound does not depend on the missing counts: changing Pi on them changes nothing
    vloglik <- function(Pi, R) PLNmodels:::zipln_vloglik(
      Y_na, fit$.__enclos_env__$private$X, log(tr$Offset) %o% rep(1, ncol(R)), Pi,
      as.matrix(fit$model_par$Omega), fit$model_par$B, R, fit$var_par$M, fit$var_par$S2,
      PLNmodels:::pln_constants(Y_na)$logfact_Y)
    Pi2 <- Pi; R2 <- R; Pi2[miss] <- R2[miss] <- 0.9
    expect_equal(sum(vloglik(Pi2, R2)), sum(vloglik(Pi, R)))
    expect_equal(sum(vloglik(Pi, R)), fit$loglik)
  }
  ## the means of the M step only count the observed cells
  R <- matrix(c(.1, .2, .3, .4), 2); obs <- matrix(c(1, 0, 1, 1), 2)
  expect_equal(PLNmodels:::zi_means(R, obs, "single"), (.1 + .3 + .4) / 3)
  expect_equal(PLNmodels:::zi_means(R, obs, "col"), c(.1, .35))
  expect_equal(PLNmodels:::zi_means(R, obs, "row"), c(.2, .4))
  expect_equal(PLNmodels:::zi_means(R, NULL, "col"), colMeans(R))
})

test_that("ZIPLNnetwork and the predictions of ZIPLN with missing counts", {
  nets <- suppressMessages(ZIPLNnetwork(Abundance ~ 1 + offset(log(Offset)), data = tr_na,
                                        control = ZIPLNnetwork_param(trace = 0, n_penalties = 3)))
  expect_true(all(is.finite(nets$criteria$loglik)))
  fit <- suppressMessages(ZIPLN(Abundance ~ 1 + offset(log(Offset)), data = tr_na, control = ZIPLN_param(trace = 0)))
  pred <- predict(fit, newdata = tr_na, responses = tr_na$Abundance, type = "response")
  expect_false(anyNA(pred))
})

## Offsets ------------------------------------------------------------------------

test_that("offsets with missing counts: only the observed counts are used", {
  Y <- as.matrix(tr$Abundance)
  ## without missing counts, nothing changes
  expect_identical(PLNmodels:::offset_tss(Y), rowSums(Y))
  ## TSS: maximum likelihood estimate of the totals N in Y_ij ~ P(N_i p_j), unbiased by
  ## the abundant species missing in a sample
  set.seed(3); n <- 50; p <- 30
  N <- round(exp(rnorm(n, 8, .5))); prop <- rexp(p)^2; prop <- prop / sum(prop)
  Ysim <- matrix(rpois(n * p, N %o% prop), n, p)
  Ymiss <- Ysim; Ymiss[1:10, which.max(prop)] <- NA
  error_mle <- mean(abs(PLNmodels:::offset_tss(Ymiss) / N - 1)[1:10])
  error_sum <- mean(abs(rowSums(Ymiss, na.rm = TRUE) / N - 1)[1:10])
  expect_lt(error_mle, error_sum / 3)
  ## the estimate reduces to the row sums without missing counts
  expect_equal(PLNmodels:::total_counts_missing(Ysim), rowSums(Ysim), tolerance = 1e-8)
  ## the other schemes run and give positive offsets
  for (scheme in c("GMPR", "RLE", "CSS", "TMM")) {
    off <- suppressWarnings(compute_offset(Ymiss, scheme))
    expect_true(all(is.finite(off) & off > 0), info = scheme)
  }
  expect_error(compute_offset(Ymiss, "Wrench"), "missing counts")
})
