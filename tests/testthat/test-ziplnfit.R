context("test-ziplnfit")

data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)

test_that("ZIPLN fit: check classes, getters and field access",  {

  model <- ZIPLN(Abundance ~ 1, data = trichoptera, control = ZIPLN_param(trace = 1))
  expect_is(model, "ZIPLNfit")

  expect_equal(model$n, nrow(trichoptera$Abundance))
  expect_equal(model$p, ncol(trichoptera$Abundance))
  expect_equal(model$d, 1)
  expect_equal(model$d0, 0)

  ## S3 methods: values
  expect_equal(coef(model), model$model_par$B)
  expect_equal(coef(model, type = "count"), model$model_par$B)
  expect_equal(coef(model, type = "zero"), model$model_par$B0)
  expect_equal(coef(model, type = "precision"), model$model_par$Omega)
  expect_equal(coef(model, type = "covariance"), model$model_par$Sigma)
  expect_equal(sigma(model), model$model_par$Sigma)

  ## S3 methods: class
  expect_true(inherits(coef(model), "matrix"))
  expect_true(inherits(sigma(model), "matrix"))

  ## R6 bindings
  expect_is(model$latent, "matrix")
  expect_true(is.numeric(model$latent))
  expect_equal(dim(model$latent), c(model$n, model$p))

})

test_that("ZIPLN fit: check print message",  {

  expect_output(model <- ZIPLN(Abundance ~ 1, data = trichoptera))

  ## show and print are equivalent
  expect_equal(capture_output(model$show()),
               capture_output(model$print()))
})

test_that("PLN fit: Check prediction",  {

  model1     <- ZIPLN(Abundance ~ 1, data = trichoptera, subset = 1:30)
  model1_off <- ZIPLN(Abundance ~ 1 + offset(log(Offset)), data = trichoptera, subset = 1:30)
  model2     <- ZIPLN(Abundance ~ 1 + Pressure , data = trichoptera, subset = 1:30)
  model3     <- ZIPLN(Abundance ~ 1 + Pressure + offset(log(Offset)) | Wind , data = trichoptera, subset = 1:30)

  newdata <- trichoptera[31:49, ]
  # newdata$Abundance <- NULL

  pred1     <- predict(model1, newdata = newdata, type = "response")
  pred1_off <- predict(model1_off, newdata = newdata, type = "response")
  pred2     <- predict(model2, newdata = newdata, type = "response")
  pred2_def <- predict(model2, newdata = newdata, type = "deflated")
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

  ## Removing zero-inflation leads to higher predicted values
  expect_gt(min(pred2_ve, pred2_def), 0)

  ## R6 methods
  ## without offsets, predictions should be the same for all samples
  expect_equal(unname(apply(pred1, 2, sd)), rep(0, ncol(pred1)))

  ## Unequal factor levels in train and prediction datasets
  suppressWarnings(
    toy_data <- prepare_data(
    counts     = matrix(c(1, 3, 1, 1), ncol = 1),
    covariates = data.frame(Cov = c("A", "B", "A", "A")),
    offset     = rep(1, 4))
  )
  model <- ZIPLN(Abundance ~ Cov + offset(log(Offset)), data = toy_data[1:2,])
  expect_length(predict(model, newdata = toy_data[3:4, ], type = "r"), 2L)
})

test_that("ZIPLN fit: S3 methods logLik, AIC, BIC, ICL", {

  model <- ZIPLN(Abundance ~ 1, data = trichoptera)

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
    m <- ZIPLN(Abundance ~ 1, data = trichoptera,
               control = ZIPLN_param(covariance = cov, trace = 0))
    ll_m <- logLik(m)
    expect_s3_class(ll_m, "logLik")
    expect_equal(as.numeric(ll_m), m$loglik)
    expect_equal(attr(ll_m, "df"), m$nb_param)
    expect_equal(AIC(m), m$AIC)
    expect_equal(BIC(m), m$BIC)
    expect_equal(ICL(m), m$ICL)
  }
})

test_that("ZIPLN fit: Check number of parameters",  {

  p <- ncol(trichoptera$Abundance)

  model <- ZIPLN(Abundance ~ 1, data = trichoptera)
  expect_equal(model$nb_param, p*(p+1)/2 + p * 1 + 1)

  model <- ZIPLN(Abundance ~ 1 + Wind, data = trichoptera)
  expect_equal(model$nb_param, p*(p+1)/2 + p * 2 + 1)

  model <- ZIPLN(Abundance ~ Group + 0 , data = trichoptera)
  expect_equal(model$nb_param, p*(p+1)/2 + p * nlevels(trichoptera$Group) + 1)

  modelS <- ZIPLN(Abundance ~ 1, data = trichoptera, control = ZIPLN_param(covariance = "spherical"))
  expect_equal(modelS$nb_param, 1 + p * 1 + 1)
  expect_equal(modelS$vcov_model, "spherical")

  modelD <- ZIPLN(Abundance ~ 1, data = trichoptera, control = ZIPLN_param(covariance = "diagonal"))
  expect_equal(modelD$nb_param, p + p * 1 + 1)
  expect_equal(modelD$vcov_model, "diagonal")

  model <- ZIPLN(Abundance ~ 1, data = trichoptera, control = ZIPLN_param(covariance = "fixed", Omega = as.matrix(modelD$model_par$Omega)))
  expect_equal(model$nb_param, 0 + p * 1 + 1)
  expect_equal(model$model_par$Omega, modelD$model_par$Omega)
  expect_equal(model$vcov_model, "fixed")

})

test_that("ZIPLN fit: check sparse output and plot",  {

  myPLNfit <- ZIPLN(Abundance ~ 1, data = trichoptera, control = ZIPLN_param(trace = 1, penalty = 0.1))

  expect_is(myPLNfit, "ZIPLNfit_sparse")
  expect_is(myPLNfit, "ZIPLNfit")

  expect_equal(myPLNfit$vcov_model, "sparse")
  expect_true(igraph::is_igraph(myPLNfit$plot_network(output = "igraph", plot = FALSE)))
  expect_true(inherits(myPLNfit$plot_network(output = "corrplot", plot = FALSE), "Matrix"))

  ## the S3 method forwards every argument by name, edge.alpha included
  G <- plot(myPLNfit, output = "igraph", edge.alpha = 1, plot = FALSE)
  expect_true(igraph::is_igraph(G))
  expect_equal(unique(substr(igraph::E(G)$color, 8, 9)), "FF")
  expect_true(inherits(plot(myPLNfit, output = "corrplot", plot = FALSE), "Matrix"))

})

test_that("the M step of Omega of a clone works on the clone, not on the original", {
  ## sparse: the graphical Lasso writes its penalty in the fit it belongs to
  fit <- ZIPLN(Abundance ~ 1, data = trichoptera,
               control = ZIPLN_param(penalty = 0.3, penalty_scale = "covariance", trace = 0))
  cl  <- fit$clone()
  po  <- fit$.__enclos_env__$private
  pc  <- cl$.__enclos_env__$private
  rho0 <- po$rho_glasso
  pc$rho_glasso <- NULL
  pc$lambda     <- 0.9
  X <- matrix(1, fit$n, 1)
  pc$optimizer_fn("Omega")(M = pc$M, X = X, B = pc$B, S2 = pc$S2)
  expect_identical(po$rho_glasso, rho0)
  expect_false(isTRUE(all.equal(pc$rho_glasso, rho0)))

  ## fixed: the clone returns its own Omega
  p <- ncol(trichoptera$Abundance)
  fit <- ZIPLN(Abundance ~ 1, data = trichoptera,
               control = ZIPLN_param(Omega = diag(p), trace = 0))
  cl  <- fit$clone()
  pc  <- cl$.__enclos_env__$private
  pc$Omega <- 2 * diag(p)
  expect_equal(pc$optimizer_fn("Omega")(M = pc$M, X = X, B = pc$B, S2 = pc$S2), 2 * diag(p))
  expect_equal(unname(as.matrix(fit$.__enclos_env__$private$optimizer_fn("Omega")(M = pc$M, X = X, B = pc$B, S2 = pc$S2))), diag(p))
})

test_that("the optimizer of the zero-inflation parameters does not keep the initialization alive", {
  ## its environment holds the dimensions only, evaluated: not the data, nor the control
  ## list and its inception fit
  fits <- list(single = ZIPLN(Abundance ~ 1, data = trichoptera, zi = "single", control = ZIPLN_param(trace = 0)),
               col    = ZIPLN(Abundance ~ 1, data = trichoptera, zi = "col", control = ZIPLN_param(trace = 0)),
               covar  = ZIPLN(Abundance ~ 1 | 1, data = trichoptera, control = ZIPLN_param(trace = 0)))
  for (fit in fits) {
    env <- environment(fit$.__enclos_env__$private$optimizer$zi)
    expect_setequal(ls(env), c("ziparam", "p", "d0", "backend"))
    expect_lt(length(serialize(as.list(env), NULL)), 2000)
  }
})

test_that("ZIPLN predictions use the zero inflation of the model", {
  for (zi in c("single", "row", "col")) {
    model <- ZIPLN(Abundance ~ 1 + offset(log(Offset)), zi = zi, data = trichoptera, control = ZIPLN_param(trace = 0))
    ## with the responses of the training samples, their fitted values
    pred <- predict(model, newdata = trichoptera, responses = trichoptera$Abundance, type = "response")
    expect_equal(as.vector(pred), as.vector(model$fitted), tolerance = 1e-2)
    ## without responses, more samples than in the training set
    big <- trichoptera[rep(seq_len(nrow(trichoptera)), 2), ]
    expect_equal(dim(predict(model, newdata = big, type = "response")), c(2 * nrow(trichoptera), model$p))
  }
  ## zero inflation depending on covariates: the probabilities of the new samples
  model <- ZIPLN(Abundance ~ 1 | 1 + Wind, data = trichoptera, control = ZIPLN_param(trace = 0))
  new <- trichoptera[1:3, ]; new$Wind <- c(-5, 0, 5)
  pred0 <- predict(model, newdata = new, type = "response")
  pi0   <- plogis(cbind(1, new$Wind) %*% model$model_par$B0)
  expect_equal(as.vector(pred0), as.vector((1 - pi0) * predict(model, newdata = new, type = "deflated")), tolerance = 1e-8)
})
