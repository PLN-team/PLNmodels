context("test-plnfit")

data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)

test_that("PLN fit: check classes, getters and field access",  {

  expect_output(model <- PLN(Abundance ~ 1, data = trichoptera,
                             control = PLN_param(trace = 1)),
"
 Initialization...
 Adjusting a full covariance PLN model with builtin optimizer
 Post-treatments...
 DONE!"
  )

  expect_output(model <- PLN(Abundance ~ 1, data = trichoptera,
                             control = PLN_param(trace = 1, inception = model)),
"
 Initialization...
 Adjusting a full covariance PLN model with builtin optimizer
 Post-treatments...
 DONE!"
  )


  expect_is(model, "PLNfit")

  expect_equal(model$n, nrow(trichoptera$Abundance))
  expect_equal(model$p, ncol(trichoptera$Abundance))
  expect_equal(model$d, 1)

  ## S3 methods: values
  expect_equal(coef(model), model$model_par$B)
  expect_equal(coef(model, type = "covariance"), sigma(model))
  expect_equal(sigma(model), model$model_par$Sigma)
  # expect_equal(vcov(model), model$vcov_coef)

  ## S3 methods: class
  expect_true(inherits(coef(model), "matrix"))
  expect_true(inherits(sigma(model), "matrix"))
  # expect_true(inherits(vcov(model), "dsCMatrix"))

  ## S3 methods: dimensions
  ## expect_equal(dim(vcov(model)), c(model$d * model$p, model$d * model$p))

  ## R6 bindings
  expect_is(model$latent, "matrix")
  expect_true(is.numeric(model$latent))
  expect_equal(dim(model$latent), c(model$n, model$p))

})

test_that("PLN fit: check print message",  {

  expect_output(model <- PLN(Abundance ~ 1, data = trichoptera))

  output <- paste(
"A multivariate Poisson Lognormal fit with full covariance model.
==================================================================",
capture_output(print(as.data.frame(round(model$criteria, digits = 3), row.names = ""))),
"==================================================================
* Useful fields
    $model_par, $latent, $latent_pos, $var_par, $optim_par
    $loglik, $BIC, $ICL, $loglik_vec, $nb_param, $criteria
* Useful S3 methods
    print(), coef(), sigma(), vcov(), fitted()
    predict(), predict_cond(), standard_error()",
    sep = "\n")

  expect_output(model$show(),
                output,
                fixed = TRUE)
  ## show and print are equivalent
  expect_equal(capture_output(model$show()),
               capture_output(model$print()))
})

test_that("PLN fit: Check prediction",  {

  model1     <- PLN(Abundance ~ 1, data = trichoptera, subset = 1:30)
  model1_off <- PLN(Abundance ~ 1 + offset(log(Offset)), data = trichoptera, subset = 1:30)
  model2     <- PLN(Abundance ~ Pressure, data = trichoptera, subset = 1:30)

  newdata <- trichoptera[31:49, ]
  # newdata$Abundance <- NULL

  pred1     <- predict(model1, newdata = newdata, type = "response")
  pred1_off <- predict(model1_off, newdata = newdata, type = "response")
  pred2     <- predict(model2, newdata = newdata, type = "response")
  pred2_ve  <- predict(model2, newdata = newdata, type = "response",
                      responses = newdata$Abundance)

  ## predict returns fitted values if no data is provided
  expect_equal(model2$predict(), model2$fitted)

  ## Adding covariates improves fit
  expect_gt(
    mean((newdata$Abundance - pred1)^2),
    mean((newdata$Abundance - pred2)^2)
  )

  ## Doing one VE step improves fit
  expect_gt(
    mean((newdata$Abundance - pred2)^2),
    mean((newdata$Abundance - pred2_ve)^2)
  )

  ## R6 methods
  ## with offset, predictions should vary across samples
  expect_gte(min(apply(pred1_off, 2, sd)), .Machine$double.eps)
  newdata$Offset <- NULL
  ## without offsets, predictions should be the same for all samples
  expect_equal(unname(apply(pred1, 2, sd)), rep(0, ncol(pred1)))

  ## Unequal factor levels in train and prediction datasets
  suppressWarnings(
    toy_data <- prepare_data(
    counts     = matrix(c(1, 3, 1, 1), ncol = 1),
    covariates = data.frame(Cov = c("A", "B", "A", "A")),
    offset     = rep(1, 4))
  )
  model <- PLN(Abundance ~ Cov + offset(log(Offset)), data = toy_data[1:2,])
  expect_length(predict(model, newdata = toy_data[3:4, ], type = "r"), 2L)
})

test_that("PLN fit: Check conditional prediction",  {

  n_cond = 10
  p_cond = 2
  p <- ncol(trichoptera$Abundance)

  myPLN <- PLN(Abundance ~ Temperature, trichoptera)
  Yc <- trichoptera$Abundance[1:n_cond, 1:p_cond, drop=FALSE]

  newX <- data.frame(1, Temperature = trichoptera$Temperature[1:n_cond])

  pred <- predict_cond(myPLN, newX, Yc, type = "response")

  # check dimensions of the predictions (#TODO: modify pred$pred if we decide not to return M,S)
  expect_equal(dim(pred), c(n_cond,p-p_cond))

  # check if the RMSE of conditional predictions are greater than the marginal ones
  expect_gt(
    mean((trichoptera$Abundance[1:n_cond, (p_cond+1):p] -
            predict(myPLN, newdata = newX, type = "response")[1:n_cond, (p_cond+1):p])^2),
    mean((trichoptera$Abundance[1:n_cond, (p_cond+1):p] - pred)^2)
  )

  # check the dimension of the variational parameters when sent back
  pred <- predict_cond(myPLN, newX, Yc, type = "response", var_par = TRUE)
  expect_equal(dim(attr(pred, "M")), dim(pred))
  expect_equal(dim(attr(pred, "S")), c(p-p_cond, p-p_cond, n_cond))

})

test_that("PLN fit: Check conditional prediction with sparse covariance models", {

  n_cond <- 10
  p_cond <- 2
  p <- ncol(trichoptera$Abundance)
  Yc <- trichoptera$Abundance[1:n_cond, 1:p_cond, drop = FALSE]
  newdata <- trichoptera[1:n_cond, , drop = FALSE]

  for (covariance in c("diagonal", "spherical")) {
    model <- PLN(
      Abundance ~ 1,
      data = trichoptera,
      control = PLN_param(covariance = covariance, trace = 0)
    )

    pred <- predict_cond(model, newdata, Yc, type = "response", var_par = TRUE)
    expect_equal(dim(pred), c(n_cond, p - p_cond))
    expect_equal(dim(attr(pred, "M")), dim(pred))
    expect_equal(dim(attr(pred, "S")), c(p - p_cond, p - p_cond, n_cond))
    expect_true(is.array(attr(pred, "S")))
    expect_true(is.numeric(attr(pred, "S")))
  }
})

test_that("PLN fit: S3 methods logLik, AIC, BIC, ICL", {

  model <- PLN(Abundance ~ 1, data = trichoptera)

  ## logLik returns a proper "logLik" S3 object
  ll <- logLik(model)
  expect_s3_class(ll, "logLik")
  expect_equal(as.numeric(ll), model$loglik)
  expect_equal(attr(ll, "df"),   model$nb_param)
  expect_equal(attr(ll, "nobs"), model$n)

  ## AIC and BIC match the active bindings (maximization convention: larger is better)
  expect_equal(AIC(model), model$AIC)
  expect_equal(BIC(model), model$BIC)
  expect_equal(ICL(model), model$ICL)

  ## Numeric scalars
  expect_true(is.numeric(AIC(model)) && length(AIC(model)) == 1L)
  expect_true(is.numeric(BIC(model)) && length(BIC(model)) == 1L)
  expect_true(is.numeric(ICL(model)) && length(ICL(model)) == 1L)

  ## BIC ≤ AIC (stronger penalty) and ICL ≤ BIC (additional entropy term)
  expect_lte(BIC(model), AIC(model))
  expect_lte(ICL(model), BIC(model))

  ## Consistency across covariance structures
  for (cov in c("diagonal", "spherical")) {
    m <- PLN(Abundance ~ 1, data = trichoptera,
             control = PLN_param(covariance = cov, trace = 0))
    ll_m <- logLik(m)
    expect_s3_class(ll_m, "logLik")
    expect_equal(as.numeric(ll_m), m$loglik)
    expect_equal(attr(ll_m, "df"), m$nb_param)
    expect_equal(AIC(m), m$AIC)
    expect_equal(BIC(m), m$BIC)
    expect_equal(ICL(m), m$ICL)
  }
})

test_that("PLN fit: Check number of parameters",  {

  p <- ncol(trichoptera$Abundance)

  model <- PLN(Abundance ~ 1, data = trichoptera)
  expect_equal(model$nb_param, p*(p+1)/2 + p * 1)

  model <- PLN(Abundance ~ 1 + Wind, data = trichoptera)
  expect_equal(model$nb_param, p*(p+1)/2 + p * 2)

  model <- PLN(Abundance ~ Group + 0 , data = trichoptera)
  expect_equal(model$nb_param, p*(p+1)/2 + p * nlevels(trichoptera$Group))

  modelS <- PLN(Abundance ~ 1, data = trichoptera, control = PLN_param(covariance = "spherical"))
  expect_equal(modelS$nb_param, 1 + p * 1)
  expect_equal(modelS$vcov_model, "spherical")

  modelD <- PLN(Abundance ~ 1, data = trichoptera, control = PLN_param(covariance = "diagonal"))
  expect_equal(modelD$nb_param, p + p * 1)
  expect_equal(modelD$vcov_model, "diagonal")

  model <- PLN(Abundance ~ 1, data = trichoptera, control = PLN_param(covariance = "fixed", Omega = as.matrix(modelD$model_par$Omega)))
  expect_equal(model$nb_param, 0 + p * 1)
  expect_equal(model$vcov_model, "fixed")

})

test_that("PLN fit: ridge penalty on the regression coefficients (builtin backend)", {
  ## a factor with species absent from some of its levels: B -> -Inf without penalty
  data_ <- trichoptera
  formula <- Abundance ~ 0 + Group + offset(log(Offset))
  X  <- model.matrix(~ 0 + Group, data_)
  expect_gt(sum(crossprod(X, as.matrix(data_$Abundance)) == 0), 0)
  xi <- matrix(-3, ncol(X), ncol(data_$Abundance))
  for (covariance in c("diagonal", "full")) {
    control <- PLN_param(covariance = covariance, trace = 0)
    free  <- PLN(formula, data = data_, control = control)
    control$config_optim$ridge_kappa <- 0.5
    control$config_optim$ridge_xi    <- xi
    ridge <- PLN(formula, data = data_, control = control)
    M <- ridge$var_par$M; S2 <- ridge$var_par$S2; B <- ridge$model_par$B; K <- diag(0.5, ncol(X))
    ## B: ridge regression of M on X, towards xi
    expect_equal(unname(B), unname(solve(crossprod(X) + K, crossprod(X, M) + K %*% xi)), tolerance = 1e-8)
    expect_gt(min(B), min(free$model_par$B))
    ## Sigma: M step of the residuals augmented by sqrt(K) (B - xi)
    R <- M - X %*% B
    Sigma <- (crossprod(R) + diag(colSums(S2)) + t(B - xi) %*% K %*% (B - xi)) / nrow(M)
    if (covariance == "diagonal") Sigma <- diag(diag(Sigma))
    expect_equal(unname(as.matrix(ridge$model_par$Sigma)), unname(Sigma), tolerance = 1e-8)
    ## same optimum from another start
    control$inception <- free
    expect_equal(PLN(formula, data = data_, control = control)$loglik, ridge$loglik, tolerance = 1e-4)
  }
  ## a null penalty is no penalty
  control <- PLN_param(covariance = "diagonal", trace = 0, config_optim = list(ridge_kappa = 0))
  expect_identical(PLN(formula, data = data_, control = control)$loglik,
                   PLN(formula, data = data_, control = PLN_param(covariance = "diagonal", trace = 0))$loglik)
  ## builtin backend only
  expect_error(PLN(formula, data = data_, control = PLN_param(backend = "nlopt", trace = 0, config_optim = list(ridge_kappa = 1))),
               "builtin")
})
