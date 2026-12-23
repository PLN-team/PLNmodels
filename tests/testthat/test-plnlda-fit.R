context("test-plnldafit")

data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
model0 <- PLNLDA(Abundance ~ 0 + offset(log(Offset)),
                 grouping = Group, data = trichoptera)
model  <- PLNLDA(Abundance ~ 1 + offset(log(Offset)),
                 grouping = Group, data = trichoptera)

test_that("PLNLDA fit: check classes, getters and field access",  {

  n <- nrow(trichoptera$Abundance)
  p <- ncol(trichoptera$Abundance)
  g <- length(unique(trichoptera$Group))

  expect_is(model, "PLNLDAfit")
  expect_equal(model$n, n)
  expect_equal(model$p, p)
  expect_equal(model$d, g)
  expect_equal(model$rank, g - 1)

  expect_null(coef(model))
  expect_lt(sum((model$group_means - model$model_par$Theta)^2), .Machine$double.eps)
  expect_equal(sigma(model), model$model_par$Sigma)
  expect_error(vcov(model))
  expect_null(model$vcov_coef)

  expect_true(inherits(model$group_means, "matrix"))
  expect_true(inherits(sigma(model), "matrix"))
  # expect_true(inherits(vcov(model), "dsCMatrix"))
  # expect_equal(dim(vcov(model)), c(model$d * model$p, model$d * model$p))

  ## fields and active bindings
  expect_equal(dim(model$model_par$C), c(p, p))
  expect_equal(dim(model$model_par$Sigma), c(p, p))
  expect_equal(dim(model$var_par$M), c(n, p))
  expect_equal(dim(model$var_par$S), c(n, p))
  expect_equal(sum(model$loglik_vec), model$loglik)
  expect_lt(model$BIC, model$loglik)
  ## the entropy of the Gaussian variational distribution may be negative (small variational
  ## variances), and the ICL above the loglik
  expect_equal(model$ICL, model$BIC - model$entropy)
  expect_gt(model$R_squared, 0)
  expect_equal(model$nb_param, p * g + p * (p + 1)/2)
  expect_equal(dim(model$group_means), c(p, g))
  expect_equal(dim(model$scores), c(n, model$rank))
  expect_true(all(model$percent_var >= 0))
  expect_equal(dim(model$corr_map), c(p, model$rank))

  ## S3 methods
  expect_equal(dim(fitted(model)), c(n, p))
  expect_equal(sigma(model), model$model_par$Sigma)
  expect_error(vcov(model, "main"))
  expect_null(model$vcov_coef)

  expect_equal(vcov(model, "covariance"), model$model_par$Sigma)
  expect_equal(vcov(model, "covariance"), sigma(model))

  expect_true(inherits(plot(model, map = "variable", plot = FALSE), "ggplot"))
  expect_true(inherits(plot(model, map = "individual", plot = FALSE), "ggplot"))
  expect_true(inherits(plot(model, map = "both", plot = FALSE), "grob"))

  ## R6 methods
  expect_true(inherits(model$plot_correlation_map(plot = FALSE), "ggplot"))
  expect_true(inherits(model$plot_individual_map(plot = FALSE), "ggplot"))
  expect_true(inherits(model$plot_LDA(plot = FALSE), "grob"))
})

test_that("PLNLDA fit: check print message",  {

  output <- paste(
"Linear Discriminant Analysis for Poisson Lognormal distribution
==================================================================",
capture_output(print(as.data.frame(round(model$criteria, digits = 3), row.names = ""))),
"==================================================================
* Useful fields
    $model_par, $latent, $latent_pos, $var_par, $optim_par
    $loglik, $BIC, $ICL, $loglik_vec, $nb_param, $criteria
* Useful S3 methods
    print(), coef(), sigma(), vcov(), fitted()
    predict(), predict_cond(), standard_error()
* Proportion of trace (first 5 of 11 axes)",
paste0("    ", paste0("LD", 1:5, ": ", sprintf("%.3f", model$percent_var[1:5]), collapse = ", "), " "),
"* Additional fields for LDA
    $percent_var, $corr_map, $scores, $group_means
* Additional S3 methods for LDA
    plot.PLNLDAfit(), predict.PLNLDAfit()",
sep = "\n"
)

  expect_output(model$show(),
                output,
                fixed = TRUE)
})

test_that("plot_LDA works for binary groups:", {
  trichoptera$custom_group <- ifelse(trichoptera$Cloudiness <= 50, "Sunny", "Cloudy")

  ## One axis only
  expect_true(inherits(model$plot_LDA(plot = FALSE), "grob"))
})

test_that("PLNLDA plots: the axes are labelled LD1, LD2, without a percentage of variance", {
  ind <- model$plot_individual_map(axes = 2:3, plot = FALSE)
  cor <- model$plot_correlation_map(plot = FALSE)
  expect_equal(c(ind$labels$x, ind$labels$y), c("LD2", "LD3"))
  expect_equal(c(cor$labels$x, cor$labels$y), c("LD1", "LD2"))
  ## the summary grid gives the proportions of trace
  text <- unlist(lapply(model$plot_LDA(plot = FALSE)$grobs, function(g) g$label))
  trace <- paste0("LD", 1:3, ": ", sprintf("%.3f", model$percent_var[1:3]), collapse = "\n")
  expect_match(text, paste("Proportion of trace\n\n", trace), fixed = TRUE, all = FALSE)
  expect_false(any(grepl("%", text, fixed = TRUE)))
})

test_that("plot_LDA works for 4 or more axes:", {
  expect_true(inherits(model$plot_LDA(nb_axes = 4, plot = FALSE), "grob"))
})

test_that("PLNLDA fit: Check number of parameters",  {

  p <- ncol(trichoptera$Abundance)
  g <- nlevels(trichoptera$Group)

  ## no extra covariate: Sigma (p*(p+1)/2) + group means (p*g)
  mdl0 <- PLNLDA(Abundance ~ 0 + offset(log(Offset)), grouping = Group, data = trichoptera)
  expect_equal(mdl0$nb_param, p * (p + 1) / 2 + p * g)

  ## one extra covariate: adds p regression coefficients
  mdl1 <- PLNLDA(Abundance ~ Wind + offset(log(Offset)), grouping = Group, data = trichoptera)
  expect_equal(mdl1$nb_param, p * (p + 1) / 2 + p * g + p * 1)

})

## add tests for predictions, tests for fit --------------------------------------------
test_that("Predictions have the right dimensions.", {
  predictions_response <- predict(model, newdata = trichoptera, type = "response")
  predictions_post <- predict(model, newdata = trichoptera)
  predictions_prob <- predict(model, newdata = trichoptera, scale = "prob")
  predictions_score <- predict(model, newdata = trichoptera)
  ## Train = Test
  expect_length(predictions_response, nrow(trichoptera))
  expect_is(predictions_response, "factor")
  expect_equal(dim(predictions_post),
               c(nrow(trichoptera), length(levels(trichoptera$Group))))
  expect_equal(dim(predictions_score),
               c(nrow(trichoptera), length(levels(trichoptera$Group))))
  ## log-posterior probabilities are nonpositive
  expect_lt(max(predictions_post), 0)
  ## Posterior probabilities are between 0 and 1
  expect_lte(max(predictions_prob), 1)
  expect_gte(min(predictions_prob), 0)
  ## Train != Test

  ## test failing due to core dump
  test <- 1:nrow(trichoptera) < (nrow(trichoptera)/2)
  expect_equal(dim(predict(model, newdata = trichoptera[test, ], type = "scores")),
                c(sum(test), model$rank))


})

test_that("Predictions are not affected by inclusion of an intercept.", {
  expect_equal(predict(model0, newdata = trichoptera),
               predict(model , newdata = trichoptera))
})

test_that("Predictions works when train and test data have different factor levels.", {
  sample_names <- paste0("S", 1:4)
  species_names <- paste0("Y", 1:2)
  toy_data <- prepare_data(
    counts     = matrix(c(1, 4, 2, 1,
                          1, 8, 2, 1),
                        ncol = 2,
                        dimnames = list(sample_names, species_names)),
    covariates = data.frame(Cov   = c("A", "B", "B", "A"),
                            Group = c("a", "b", "a", "a"),
                            row.names = sample_names),
    offset     = matrix(rep(1, 8), ncol = 2,
                        dimnames = list(sample_names, species_names))
  )
  model <- PLNLDA(Abundance ~ Cov + offset(log(Offset)),
                    grouping = Group,
                    data     = toy_data[1:4,])
  expect_length(predict(model, newdata = toy_data[c(1,4), ], type = "r"),
                2L)
  expect_identical(predict(model, newdata = toy_data[c(1,4), ], type = "r"),
                   factor(c(`S1` = "a", `S4` = "a"), levels = c("a", "b")))
})


test_that("Prediction fails for non positive prior probabilities.", {
  nb_groups <- length(levels(trichoptera$Group))
  expect_error(predict(model, newdata = trichoptera, type = "response", prior = rep(0, nb_groups)),
               "Prior group proportions should be positive.")
  expect_error(predict(model, newdata = trichoptera, type = "response", prior = rep(NA, nb_groups)),
               "Prior group proportions should be positive.")
})

test_that("PLNLDA fit: the scores are the latent positions without covariate effects", {
  ## the latent residuals average to zero in each group: the mean score of a group is the score
  ## of its group mean (the group effect counted once), with or without covariates
  model_cov <- PLNLDA(Abundance ~ 1 + Wind + offset(log(Offset)), grouping = Group, data = trichoptera,
                      control = PLNLDA_param(trace = 0))
  for (fit in list(model, model_cov)) {
    priv   <- fit$.__enclos_env__$private
    n_k    <- tabulate(trichoptera$Group)
    axes   <- priv$axesLDA$vectors
    centre <- attr(priv$P, "scaled:center")
    expect_equal(unname(rowsum(fit$scores, trichoptera$Group) / n_k),
                 unname(sweep(t(fit$group_means), 2, centre) %*% axes), tolerance = 1e-6)
  }
  ## the group means do not depend much on an irrelevant covariate
  ratio <- abs(scale(t(model_cov$group_means), scale = FALSE)) / abs(scale(t(model$group_means), scale = FALSE))
  expect_lt(abs(median(ratio) - 1), .2)
})

test_that("PLNLDA fit: the axes solve the LDA problem", {
  fits <- lapply(c("full", "diagonal", "spherical"), function(covariance)
    PLNLDA(Abundance ~ 1 + offset(log(Offset)), grouping = Group, data = trichoptera,
           control = PLNLDA_param(covariance = covariance, trace = 0)))
  for (fit in fits) {
    axes   <- fit$.__enclos_env__$private$axesLDA
    V      <- axes$vectors
    Sigma  <- as.matrix(sigma(fit))
    C      <- fit$model_par$C
    ## unit within-group variance, no within-group correlation
    expect_equal(crossprod(V, Sigma %*% V), diag(fit$rank), tolerance = 1e-6)
    ## C v = lambda Sigma v: no between-group correlation, variances in decreasing order
    expect_equal(crossprod(V, C %*% V), diag(axes$values), tolerance = 1e-6)
    expect_false(is.unsorted(rev(axes$values)))
    ## all the between-group variance lies in the axes
    expect_equal(sum(axes$values), sum(diag(solve(Sigma, C))), tolerance = 1e-6)
    expect_equal(sum(fit$percent_var), 1, tolerance = 1e-3)
  }
})

test_that("PLNLDA fit: the axes match those of MASS::lda() for the same covariances", {
  x <- as.matrix(iris[, 1:4])
  group_mean <- apply(x, 2, ave, iris$Species)
  fit  <- PLNLDA(Abundance ~ 1, grouping = Species, control = PLNLDA_param(trace = 0),
                 data = data.frame(Species = iris$Species, Abundance = I(round(10 * x))))
  priv <- fit$.__enclos_env__$private
  priv$Sigma <- crossprod(x - group_mean) / nrow(x)
  priv$C     <- crossprod(scale(group_mean, scale = FALSE)) / nrow(x)
  fit$setVisualization()
  ref <- MASS::lda(x, iris$Species)
  expect_equal(abs(unname(cor(x %*% priv$axesLDA$vectors, predict(ref)$x))), diag(2), tolerance = 1e-6)
  expect_equal(unname(fit$percent_var), ref$svd^2 / sum(ref$svd^2), tolerance = 1e-3)
})

test_that("PLNLDA fit: predicted scores agree with the scores of the training samples", {
  ## the predicted scores of the training samples are close to their scores
  scores <- predict(model, newdata = trichoptera, type = "scores")
  right  <- predict(model, newdata = trichoptera, type = "response") == trichoptera$Group
  expect_gt(mean(right), .8)
  expect_gt(min(diag(cor(scores[right, ], model$scores[right, ]))[1:3]), .95)
})
