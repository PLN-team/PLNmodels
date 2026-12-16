context("test-standard-error")

data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)

## Error messages ---------------------
test_that("Variational Fisher: Check that fisher and standard_error return objects with proper dimensions and sign",  {

  myPLN_cov <- suppressWarnings(PLN(Abundance ~ Wind + offset(log(Offset)), data = trichoptera, control = PLN_param(config_post = list(variational_var = TRUE))))
  expect_is(myPLN_cov, "PLNfit")
  p <- myPLN_cov$p
  d <- myPLN_cov$d


  sem <- standard_error(myPLN_cov, "variational")
  ## Dimensions
  expect_equal(dim(sem), c(d, p))

  ## Names
  expect_equal(rownames(sem), rownames(coef(myPLN_cov)))
  expect_equal(colnames(sem), colnames(coef(myPLN_cov)))

  ## Standard errors are all positive
  for (i in 1:(p*d)) {
    expect_gte(sem[i], 0)
  }

})

## Fit model without covariates
myPLN <- suppressWarnings(PLN(Abundance ~ 1 + offset(log(Offset)), data = trichoptera, control = PLN_param(config_post = list(variational_var = TRUE))))

## Consistency -----------------------
test_that("Variational Fisher: Check internal consistency of Fisher matrix for PLN models with no covariates",  {
  tol <- 1e-8

  n <- nrow(myPLN$fitted)
  ## Consistency of the standard error matrix
  sem <- (sqrt(n) * standard_error(myPLN, "variational")) %>% as.numeric()
  manual.sem <- 1/colMeans(myPLN$fitted) %>% sqrt()

  ## Internal consistency
  expect_equal(sem, manual.sem, tolerance = tol)

})

test_that("Check temporal consistency of Fisher matrix for PLN models with no covariates",  {
  tol <- 1e-2

  n <- nrow(myPLN$fitted)
  ## Consistency of the diagonal of the fisher matrix
  fim.diag <- 1/(n * standard_error(myPLN, "variational")^2)
  ## Values computed on the 2018/12/11 with PLNmodels version 0.5.9601)
  expected.fim.diag <- c(0.0612123698810698, 0.0612384161054906, 3.73462487824109, 0.122467107738817,
                         122.19280897578, 2.2230572191967, 0.285741065637069, 0.285687659219944,
                         0.142744327711051, 2.36736421753514, 3.85859113231971, 1.06111199011525,
                         3.90356517005791, 2.72098275756987, 9.59722821630398, 0.183645852556891,
                         5.93888146445577)

  ## Consistency of the standard error matrix
  sem <- standard_error(myPLN, "variational") %>% as.numeric()
  ## Values computed on the 2018/12/11 with PLNmodels version 0.5.9601)
  expected.sem <-
    c(0.577407423403546, 0.577284617461014, 0.0739228099688871, 0.40821807394677,
      0.0129234699024801, 0.0958134855472534, 0.267248717630853, 0.267273696185322,
      0.378113801869815, 0.0928473302527288, 0.072725644559697, 0.138682400064212,
      0.0723054848787022, 0.0866042221012381, 0.0461136022101119, 0.333358395876535,
      0.058620515251328)

  ## Temporal consistency (with previous fits of the PLN model, here fitted on the 2018/12/11 with PLNmodels version 0.5.9601)
  expect_equal(sem             , expected.sem     , tolerance = tol)

})


## Error messages ---------------------
test_that("Sandwich: check that fisher and standard_error return objects with proper dimensions and sign",  {

  myPLN_cov <- PLN(Abundance ~ Wind + offset(log(Offset)), data = trichoptera, control = PLN_param(config_post = list(sandwich_var = TRUE)))
  expect_is(myPLN_cov, "PLNfit")
  p <- myPLN_cov$p
  d <- myPLN_cov$d


  sem <- standard_error(myPLN_cov)
  ## Dimensions
  expect_equal(dim(sem), c(d, p))

  ## Names
  expect_equal(rownames(sem), rownames(coef(myPLN_cov)))
  expect_equal(colnames(sem), colnames(coef(myPLN_cov)))

  ## Standard errors are all positive
  for (i in 1:(p*d)) {
    expect_gte(sem[i], 0)
  }

})

params <- PLNmodels:::create_parameters(n = 30, p = 3, d = 1, depths = 1e3)
B <- params$B
X <- as.matrix(params$X)
Y <- rPLN(n = nrow(X), mu = X %*% B, Sigma = params$Sigma, depths = params$depths)
log_O <- attr(Y, "offsets")
rownames(Y) <- rownames(X) <- rownames(log_O) <-1:nrow(X)
data <- prepare_data(Y, X, offset = exp(log_O))

test_that("Check that variance estimation are coherent in PLNfit",  {

  ## using postTreatments function to compute variances a posteriori
  myPLN <- PLN(Y ~ X + 0 + offset(log_O))

  config_post <-
    list(
      jackknife       = TRUE,
      bootstrap       = 50L,
      variational_var = TRUE,
      sandwich_var    = TRUE,
      rsquared        = FALSE,
      trace           = 2
    )

  config_optim <- PLNmodels:::config_default_nlopt
  suppressWarnings(myPLN$postTreatment(Y, X, log_O, config_post = config_post, config_optim = config_optim))


  tr_variational <- sum(standard_error(myPLN, "variational")^2)
  tr_bootstrap   <- sum(standard_error(myPLN, "bootstrap")^2)
  tr_jackknife   <- sum(standard_error(myPLN, "jackknife")^2)
  tr_sandwich    <- sum(standard_error(myPLN, "sandwich")^2)

  expect_gt(tr_variational, 0)
  expect_gt(tr_jackknife  , 0)
  expect_gt(tr_bootstrap  , 0)
  expect_gt(tr_sandwich   , 0)

  ## using control parameters
  myPLN_prime <- suppressWarnings(PLN(Abundance ~ Var_1 + 0 + offset(log(Offset)), data = data, control = PLN_param(config_post = config_post)))

  tr_variational <- sum(standard_error(myPLN_prime, "variational")^2)
  tr_bootstrap   <- sum(standard_error(myPLN_prime, "bootstrap")^2)
  tr_jackknife   <- sum(standard_error(myPLN_prime, "jackknife")^2)
  tr_sandwich    <- sum(standard_error(myPLN_prime, "sandwich")^2)

  expect_gt(tr_variational, 0)
  expect_gt(tr_jackknife  , 0)
  expect_gt(tr_bootstrap  , 0)
  expect_gt(tr_sandwich  , 0)
})

test_that("Resampling works with a fixed or a genpop covariance",  {
  p <- ncol(data$Abundance)
  config_post <- list(jackknife = TRUE, bootstrap = 5L)
  for (control in list(
    PLN_param(covariance = "fixed" , Omega = diag(p), trace = 0, config_post = config_post),
    PLN_param(covariance = "genpop", C = diag(p)    , trace = 0, config_post = config_post)
  )) {
    myPLN <- PLN(Abundance ~ Var_1 + 0 + offset(log(Offset)), data = data, control = control)
    expect_gt(sum(standard_error(myPLN, "jackknife")^2), 0)
    expect_gt(sum(standard_error(myPLN, "bootstrap")^2), 0)
    expect_equal(dim(attr(coef(myPLN), "vcov_jackknife")), c(p, p))
  }
  ## the precision matrix is not estimated when the covariance is fixed
  expect_null(attr(myPLN$model_par$Sigma, "variance_jackknife"))
})

test_that("Check that variance estimation are coherent in PLNPCA",  {
  myPCAs <- PLNPCA(Abundance ~ Var_1 + 0 + offset(log(Offset)), data = data, ranks = 1:3)
  myPCA <- myPCAs$models[[2]]
  B <- coef(myPCA); B[ , ] <- NA
  expect_equal(suppressWarnings(standard_error(myPCA)), B)
  expect_warning(standard_error(myPCA))
})

test_that("Check that variance estimation are coherent in PLNnetwork",  {
  myNetworks <- PLNnetwork(Abundance ~ Var_1 + 0 + offset(log(Offset)), data = data)
  myNet <- myNetworks$models[[1]]
  B <- coef(myNet); B[ , ] <- NA
  expect_equal(suppressWarnings(standard_error(myNet)), B)
  expect_warning(standard_error(myNet))
})

test_that("Check that variance estimation are coherent in PLNmixture",  {
  myModels <- PLNmixture(Abundance ~ Var_1 + 0 + offset(log(Offset)), data = data, clusters = 1:3, control = PLNmixture_param(smoothing = "none"))
  myModel <- myModels$models[[1]]
  B <- coef(myModel); B[ , ] <- NA
  expect_equal(suppressWarnings(standard_error(myModel)), B)
  expect_warning(standard_error(myModel))
})

## Exact and approximate sandwich ---------------------
sandwich_data <- local({
  set.seed(1); n <- 40; p <- 4
  X <- cbind(1, x1 = rnorm(n)); Sigma <- 0.5^abs(outer(1:p, 1:p, "-"))
  Y <- matrix(rpois(n * p, exp(X %*% rbind(rep(0.5, p), rnorm(p, 0, 0.3)) +
                                 matrix(rnorm(n * p), n) %*% chol(Sigma))), n, p)
  list(Y = Y, X = X, O = matrix(0, n, p), x1 = X[, 2], w = runif(n, 0.5, 2))
})
sandwich_fit <- function(covariance, weights = NULL, ...) {
  PLN(Y ~ 1 + x1, data = sandwich_data, weights = weights,
      control = PLN_param(covariance = covariance, trace = 0, ...,
                          config_optim = list(ftol_em = 1e-12, ftol_in = 1e-10, maxit_em = 5000),
                          config_post = list(sandwich_var = TRUE)))
}

test_that("Exact and approximate sandwich estimators match the dense reference",  {
  for (covariance in c("full", "diagonal", "spherical")) {
    for (weights in list(NULL, sandwich_data$w)) {
      fit <- sandwich_fit(covariance, weights)
      wt  <- if (is.null(weights)) rep(1, nrow(sandwich_data$Y)) else weights
      ref <- with(sandwich_data, sandwich_reference(fit, Y, X, O, wt, covariance))
      expect_equal(unname(vcov(fit, estimator = "sandwich")), ref$exact, tolerance = 1e-6)
      expect_equal(sandwich_cpp(fit)$approx, ref$approx, tolerance = 1e-8)
    }
  }
})

test_that("The exact sandwich accounts for sigma2 and rho with the genpop covariance",  {
  p <- 4; Cmat <- 0.6^abs(outer(1:p, 1:p, "-"))
  for (weights in list(NULL, sandwich_data$w)) {
    fit <- sandwich_fit("genpop", weights, C = Cmat)
    wt  <- if (is.null(weights)) rep(1, nrow(sandwich_data$Y)) else weights
    ## derivatives of Omega(sigma2, rho) by central finite differences
    eta <- unlist(fit$gen_par)
    expect_true(eta[2] > 0.01 && eta[2] < 0.99)
    Omega_of <- function(e) solve(e[1] * (e[2] * Cmat + (1 - e[2]) * diag(p)))
    h <- 1e-4; u <- diag(2)
    Eb <- lapply(1:2, function(k) (Omega_of(eta + h * u[, k]) - Omega_of(eta - h * u[, k])) / (2 * h))
    E2 <- matrix(list(), 2, 2)
    for (k in 1:2) for (l in 1:2)
      E2[[k, l]] <- (Omega_of(eta + h * (u[, k] + u[, l])) - Omega_of(eta + h * (u[, k] - u[, l])) -
                     Omega_of(eta - h * (u[, k] - u[, l])) + Omega_of(eta - h * (u[, k] + u[, l]))) / (4 * h^2)
    ref <- with(sandwich_data, sandwich_reference(fit, Y, X, O, wt, Eb = Eb, E2 = E2))
    expect_equal(unname(vcov(fit, estimator = "sandwich")), ref$exact, tolerance = 1e-5)
    expect_gt(max(abs(ref$exact - ref$approx) / abs(ref$exact)), 1e-3)  # the cross terms matter
  }
})

test_that("The exact sandwich is the approximate one when Omega is fixed",  {
  fit <- sandwich_fit("fixed", Omega = diag(4))
  sand <- sandwich_cpp(fit)
  expect_equal(sand$exact, sand$approx)
  expect_equal(unname(vcov(fit, estimator = "sandwich")), sand$exact)
})

test_that("The sandwich estimators are invariant to a common rescaling of the weights",  {
  fit1 <- sandwich_fit("full")
  fit2 <- sandwich_fit("full", weights = rep(2, nrow(sandwich_data$Y)))
  expect_equal(vcov(fit1), vcov(fit2), tolerance = 1e-6)
})

test_that("vcov, confint and the tests are consistent with the standard errors",  {
  fit <- sandwich_fit("full")
  se  <- standard_error(fit)
  expect_equal(sqrt(diag(vcov(fit))), setNames(as.vector(se), rownames(vcov(fit))))
  expect_equal(fit$vcov_coef, vcov(fit))
  expect_error(standard_error(fit, "sandwich", parameter = "Omega"), "only available for B")
  expect_error(vcov(fit, estimator = "jackknife", compute = FALSE), "has not been computed")

  ci <- confint(fit, level = 0.9)
  expect_equal(dim(ci), c(length(se), 2L))
  expect_equal(colnames(ci), c("5 %", "95 %"))
  expect_equal(unname(ci[, 2] - ci[, 1]), 2 * qnorm(0.95) * as.vector(se))
  expect_equal(rownames(confint(fit, parm = "Y1_x1")), "Y1_x1")

  tc <- test_coefficients(fit)
  expect_equal(tc$std.error, as.vector(se))
  expect_equal(tc$p.value, 2 * pnorm(-abs(as.vector(coef(fit)) / as.vector(se))))
  expect_true(all(tc$p.adjusted >= tc$p.value))

  tv <- lapply(c("simes", "bonferroni", "cauchy"), function(m) test_covariates(fit, method = m))
  expect_equal(tv[[1]]$covariate, rownames(coef(fit)))
  for (t in tv) expect_true(all(t$p.value >= 0 & t$p.value <= 1))
  expect_true(all(tv[[1]]$p.value <= tv[[2]]$p.value))  # Simes is less conservative than Bonferroni
  expect_equal(tv[[2]]$p.value[2], min(1, 4 * min(tc$p.value[tc$covariate == "x1"])))
})

test_that("Variances are computed on demand, after the fit, and stored",  {
  fit <- PLN(Y ~ 1 + x1, data = sandwich_data, control = PLN_param(trace = 0))
  expect_null(attr(coef(fit), "vcov_sandwich"))
  expect_null(fit$vcov_coef)
  expect_error(vcov(fit, compute = FALSE), "has not been computed")
  V <- vcov(fit)                                   # computes the sandwich
  expect_equal(attr(coef(fit), "vcov_sandwich"), V)
  expect_equal(fit$vcov_coef, V)
  ref <- sandwich_fit("full")
  expect_equal(V, vcov(ref), tolerance = 1e-4)     # same as with config_post (tolerances differ)
  expect_message(se_jack <- standard_error(fit, "jackknife"), "jackknife")
  expect_equal(sqrt(diag(vcov(fit, estimator = "jackknife"))), setNames(as.vector(se_jack), rownames(V)))
  se_boot <- suppressMessages(standard_error(fit, "bootstrap"))
  expect_equal(sqrt(diag(vcov(fit, estimator = "bootstrap"))), setNames(as.vector(se_boot), rownames(V)))
  expect_equal(vcov(fit), V)                       # the sandwich stays the default
  expect_equal(unname(fit$nb_nonzero), colSums(sandwich_data$Y > 0))
})

test_that("A fit without its stored data cannot compute a variance",  {
  fit <- sandwich_fit("diagonal")
  fit$.__enclos_env__$private$post_data <- NULL   # as a fit saved by an older version
  expect_error(fit$compute_variance("sandwich"), "refit the model")
})

test_that("The warm-started jackknife matches the cold-started one",  {
  fit <- sandwich_fit("full")
  priv <- fit$.__enclos_env__$private
  dat  <- priv$post_data
  jack <- function(warm) {
    fits <- priv$resample_fits(dat$Y, dat$X, dat$O, dat$w, lapply(seq_len(fit$n), function(i) -i),
                               dat$config_optim, warm = warm)
    Bs <- sapply(fits, function(f) as.vector(f$B))
    sqrt((fit$n - 1) / fit$n * rowSums((Bs - rowMeans(Bs))^2))
  }
  expect_equal(jack(TRUE), jack(FALSE), tolerance = 1e-3)
})

test_that("Rare species are flagged and left out of the combined tests",  {
  dat <- sandwich_data
  dat$Y[-(1:5), 1] <- 0                            # species 1 observed in at most 5 samples
  fit <- PLN(Y ~ 1 + x1, data = dat, control = PLN_param(trace = 0))
  tc <- test_coefficients(fit)
  expect_equal(tc$n_nonzero, rep(as.integer(colSums(dat$Y > 0)), each = 2))
  expect_message(tv <- test_covariates(fit), "1 species")
  expect_equal(tv$n_species, c(3L, 3L))
  expect_equal(tv$p.value[2], min(sort(tc$p.value[tc$covariate == "x1"][-1]) * 3 / 1:3))
  expect_equal(test_covariates(fit, min_nonzero = 0)$n_species, c(4L, 4L))
})
