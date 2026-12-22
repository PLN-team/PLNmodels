## =========================================================================================
##
## PUBLIC S3 METHODS FOR PLNfit
##
## =========================================================================================

## Auxiliary functions to check the given class of an objet
isPLNfit <- function(Robject) {inherits(Robject, "PLNfit"          )}

#' Predict counts of a new sample
#'
#' @name predict.PLNfit
#'
#' @param object an R6 object with class [`PLNfit`]
#' @param newdata A data frame in which to look for variables and offsets with which to predict
#' @param responses Optional data frame containing the counts of the new samples (with the names of the variables
#'   of the fit), to predict them from their own variational parameters. Missing counts (`NA`) are allowed.
#' @param type The type of prediction required. The default is on the scale of the linear predictors (i.e. log average count)
#' @param level Optional integer value the level to be used in obtaining the predictions. Level zero corresponds to the
#'   population predictions (always used if `responses` is not provided) while level one (default) corresponds to
#'   predictions after evaluating the variational parameters for the new data.
#' @param ... additional parameters for S3 compatibility. Not used
#' @return A matrix of predicted log-counts (if `type = "link"`) or predicted counts (if `type = "response"`).
#' @export
predict.PLNfit <- function(object, newdata, responses = NULL, level = 1, type = c("link", "response"), ...) {
  stopifnot(isPLNfit(object))
  object$predict(newdata = newdata, type = type, envir = parent.frame(), level = level, responses = responses)
}

#' Predict counts conditionally
#'
#' @name predict_cond
#' @description Predict counts of a new sample conditionally on a (set of) observed variables
#' @param object an R6 object with class [`PLNfit`]
#' @param cond_responses a data frame containing the counts of the observed variables (matching the names provided as data in the PLN function)
#' @param newdata A data frame in which to look for variables and offsets with which to predict
#' @param var_par Boolean. Should new estimations of the variational parameters of mean and variance be sent back, as attributes of the matrix of predictions. Default to \code{FALSE}.
#' @param type The type of prediction required. The default is on the scale of the linear predictors (i.e. log average count)
#' @return A matrix of predicted log-counts (if `type = "link"`) or predicted counts (if `type = "response"`) of the
#'   variables that are not observed. With `var_par = TRUE`, it has two additional attributes:
#' \item{M}{a matrix containing E(Z_uncond | Y_c) for each given site;}
#' \item{S}{an array containing Var(Z_uncond | Y_c) for each given site (sites are the third dimension of the array).}
#' @export
#' @examples
#' data(trichoptera)
#' trichoptera_prep <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPLN <- PLN(Abundance ~ Temperature + Wind, trichoptera_prep)
#' #Condition on the set of the first two species in the dataset (Hym, Hys) at the ten first sites
#' Yc <- trichoptera$Abundance[1:10, c(1, 2), drop=FALSE]
#' newX <- cbind(1, trichoptera$Covariate[1:10, c("Temperature", "Wind")])
#' pred <- predict_cond(myPLN, newX, Yc, type = "response")
predict_cond <- function(object, newdata, cond_responses, type = c("link", "response"), var_par = FALSE) {
  UseMethod("predict_cond", object)
}

#' @describeIn predict_cond Predict counts of a new sample conditionally on a (set of) observed variables for a [`PLNfit`]
#' @export
predict_cond.PLNfit = function(object, newdata, cond_responses, type = c("link", "response"), var_par = FALSE){
  stopifnot(isPLNfit(object))
  object$predict_cond(newdata, cond_responses, type, var_par, parent.frame())
}

#' Extract model coefficients
#'
#' @description Extracts model coefficients from objects returned by [PLN()] and its variants
#'
#' @name coef.PLNfit
#'
#' @param object an R6 object with class [`PLNfit`]
#' @param type type of parameter that should be extracted. Either "main" (default) for \deqn{B} or "covariance" for \deqn{\Sigma}
#' @param ... additional parameters for S3 compatibility. Not used
#' @return A matrix of coefficients extracted from the PLNfit model.
#'
#' @seealso [sigma.PLNfit()], [vcov.PLNfit()], [standard_error.PLNfit()]
#'
#' @export
#' @examples
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPLN <- PLN(Abundance ~ 1 + offset(log(Offset)), data = trichoptera)
#' coef(myPLN) ## B
#' coef(myPLN, type = "covariance") ## Sigma
coef.PLNfit <- function(object, type = c("main", "covariance"), ...) {
  stopifnot(isPLNfit(object))
  switch(match.arg(type),
         main       = object$model_par$B,
         covariance = object$model_par$Sigma)
}

#' Extracts model fitted values from objects returned by [PLN()] and its variants
#'
#' @name fitted.PLNfit
#'
#' @inheritParams coef.PLNfit
#' @return A matrix of fitted values (the expected counts), also given where the count is missing (`NA`).
#'
#' @export
fitted.PLNfit <- function(object, ...) {
  stopifnot(isPLNfit(object))
  object$fitted
}

#' Calculate Variance-Covariance Matrix for a fitted [PLN()] model object
#'
#' @name vcov.PLNfit
#'
#' @description Returns the variance-covariance matrix of the main parameters of a fitted [PLN()] model object. The main parameters of the model correspond to \deqn{B}, as returned by [coef.PLNfit()]. The function can also be used to return the variance-covariance matrix of the residuals. The latter matrix can also be accessed via [sigma.PLNfit()]
#'
#' @inheritParams coef.PLNfit
#' @param estimator estimator of the variance of B: `"sandwich"`, `"jackknife"`, `"bootstrap"` or `"variational"` (see [standard_error()]). It is computed now if it was not yet (see `PLNfit$compute_variance()`). By default, the first one already computed in this order, else the sandwich.
#' @param compute if `FALSE`, an estimator not computed yet gives an error instead of being computed.
#' @return A matrix of variance/covariance extracted from the PLNfit model. If type="main" and \eqn{B} is a matrix of size d * p, the result is a matrix of size dp indexed by vec(B) (species varying slowest), block-diagonal for the jackknife and the bootstrap. If type="covariance", it is a symmetric matrix of size p.
#'
#' @seealso [sigma.PLNfit()], [coef.PLNfit()], [standard_error.PLNfit()], [confint.PLNfit()]
#'
#' @export
#'
#' @examples
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPLN <- PLN(Abundance ~ 1 + offset(log(Offset)), data = trichoptera)
#' vcov(myPLN, type = "covariance") ## Sigma
vcov.PLNfit <- function(object, type = c("main", "covariance"), estimator = NULL, compute = TRUE, ...) {
  stopifnot(isPLNfit(object))
  if (match.arg(type) == "covariance") return(object$model_par$Sigma)
  estimator <- variance_estimator(object, estimator, compute)  # before reading B: may compute it
  as.matrix(attr(object$model_par$B, paste0("vcov_", estimator)))  # the resampling ones are sparse
}

## Estimator of the variance of B to use: the requested one, computed now if it
## was not yet (unless compute = FALSE); by default, the first one already
## computed, else the sandwich
variance_estimator <- function(object, estimator = NULL, compute = TRUE) {
  estimators <- c("sandwich", "jackknife", "bootstrap", "variational")
  available <- estimators[!vapply(estimators, function(e)
    is.null(attr(object$model_par$B, paste0("variance_", e))), logical(1))]
  if (is.null(estimator)) {
    if (length(available) > 0) return(available[1])
    estimator <- "sandwich"
  }
  estimator <- match.arg(estimator, estimators)
  if (!estimator %in% available) {
    if (!compute) stop("The ", estimator, " estimator of the variance of B has not been computed.")
    ## on demand for the PLN fits only (not for the PCA, LDA, mixture or network fits)
    if (!class(object)[1] %in% c("PLNfit", "PLNfit_diagonal", "PLNfit_spherical", "PLNfit_fixedcov", "PLNfit_genpop"))
      stop("The ", estimator, " estimator of the variance of B is not available for a ", class(object)[1], ".")
    if (estimator == "variational") warn_variational_var()
    if (estimator %in% c("jackknife", "bootstrap"))
      message("Computing the ", estimator, " estimator of the variance (",
              if (estimator == "jackknife") object$n else 100, " fits)...")
    object$compute_variance(estimator)
  }
  estimator
}

## Estimates, standard errors and Wald statistics of the entries of B, in vec(B) order
coefficient_estimates <- function(object, estimator = NULL) {
  estimator <- variance_estimator(object, estimator)
  B  <- object$model_par$B
  se <- sqrt(attr(B, paste0("variance_", estimator)))
  covariates <- if (is.null(rownames(B))) paste0("X", seq_len(nrow(B))) else rownames(B)
  species    <- if (is.null(colnames(B))) paste0("Y", seq_len(ncol(B))) else colnames(B)
  data.frame(species   = rep(species, each = nrow(B)),
             covariate = rep(covariates, times = ncol(B)),
             estimate  = as.vector(B),
             std.error = as.vector(se),
             statistic = as.vector(B) / as.vector(se),
             n_nonzero = if (is.null(object$nb_nonzero)) NA_integer_ else
                           rep(as.integer(object$nb_nonzero), each = nrow(B)),
             row.names = paste(rep(species, each = nrow(B)), rep(covariates, times = ncol(B)), sep = "_"),
             stringsAsFactors = FALSE)
}

#' Confidence intervals for the regression coefficients of a fitted [PLN()] model
#'
#' @name confint.PLNfit
#' @description Wald confidence intervals for the entries of B, based on an estimator of their
#' variance (the sandwich by default, see [standard_error()]). The intervals are marginal: they
#' are not corrected for multiplicity.
#'
#' @param object an R6 object with class [`PLNfit`]
#' @param parm the coefficients, given by names (`"species_covariate"`) or by indices in vec(B)
#' (species varying slowest). All of them by default.
#' @param level the confidence level.
#' @inheritParams vcov.PLNfit
#' @param ... additional parameters for S3 compatibility. Not used
#' @return A matrix with one row per coefficient and two columns, the lower and upper bounds.
#'
#' @seealso [test_coefficients()], [standard_error()]
#' @importFrom stats confint qnorm
#' @export
#' @examples
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPLN <- PLN(Abundance ~ 1 + Temperature + offset(log(Offset)), data = trichoptera)
#' confint(myPLN, parm = c("Hym_Temperature", "Hys_Temperature"))
confint.PLNfit <- function(object, parm, level = 0.95, estimator = NULL, ...) {
  stopifnot(isPLNfit(object))
  est <- coefficient_estimates(object, estimator)
  if (!missing(parm)) est <- est[parm, , drop = FALSE]
  alpha <- (1 - level) / 2
  ci <- est$estimate + outer(est$std.error, qnorm(c(alpha, 1 - alpha)))
  dimnames(ci) <- list(rownames(est), paste(format(100 * c(alpha, 1 - alpha), trim = TRUE, scientific = FALSE, digits = 3), "%"))
  ci
}

#' Tests of the regression coefficients of a fitted [PLN()] model
#'
#' @name test_coefficients
#' @description `test_coefficients()` gives, for each entry of B, the estimate, its standard error
#' and the Wald test of its nullity. `test_covariates()` tests, for each covariate, that its
#' coefficients are null for all species, by combining the per-species tests.
#'
#' @details The per-species tests of a covariate are combined by the procedure of Simes (the
#' default), Bonferroni or the Cauchy combination (Liu and Xie, 2020), which remain valid when
#' the tests are dependent (positively dependent for Simes). The Wald test of the whole row of B,
#' with the sandwich variance, is not proposed: the sandwich estimate of a p x p covariance
#' matrix is too noisy when p is not small compared to n, and the test is then strongly
#' anti-conservative, whereas the combined tests keep a level close to the nominal one.
#'
#' Species observed in few samples (fewer than `min_nonzero`) are left out of the combined tests:
#' no estimator of the variance is reliable for them, and a single one of them can make the
#' combined test reject. Their coefficients are still given by `test_coefficients()`, with their
#' number of nonzero counts.
#'
#' When p is not small compared to n, the sandwich underestimates the variance: prefer the
#' jackknife (`estimator = "jackknife"`).
#'
#' @param object an R6 object with class [`PLNfit`]
#' @inheritParams vcov.PLNfit
#' @param adjust correction for multiple testing applied to the p-values of the coefficients, see
#' [stats::p.adjust()]. Default `"BH"`.
#' @return `test_coefficients()`: a data frame with one row per coefficient and columns `species`,
#' `covariate`, `estimate`, `std.error`, `statistic` (Wald z statistic), `n_nonzero` (number of
#' samples where the species is observed), `p.value` and `p.adjusted`. `test_covariates()`: a data
#' frame with one row per covariate and columns `covariate`, `p.value` (of the combined test),
#' `method` and `n_species` (number of species combined).
#'
#' @seealso [confint.PLNfit()], [standard_error()]
#' @importFrom stats p.adjust pnorm
#' @export
#' @examples
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPLN <- PLN(Abundance ~ 1 + Temperature + Wind + offset(log(Offset)), data = trichoptera)
#' head(test_coefficients(myPLN))
#' test_covariates(myPLN)
test_coefficients <- function(object, estimator = NULL, adjust = "BH") {
  stopifnot(isPLNfit(object))
  est <- coefficient_estimates(object, estimator)
  est$p.value    <- 2 * pnorm(-abs(est$statistic))
  est$p.adjusted <- p.adjust(est$p.value, method = adjust)
  est
}

#' @rdname test_coefficients
#' @param method procedure combining the per-species tests of a covariate: `"simes"`,
#' `"bonferroni"` or `"cauchy"`.
#' @param covariates the covariates to test, by name. All of them by default.
#' @param min_nonzero species observed in fewer samples are left out of the combined tests.
#' @export
test_covariates <- function(object, estimator = NULL, method = c("simes", "bonferroni", "cauchy"),
                            covariates = NULL, min_nonzero = 10) {
  stopifnot(isPLNfit(object))
  method <- match.arg(method)
  est <- test_coefficients(object, estimator)
  if (is.null(covariates)) covariates <- unique(est$covariate)
  rare <- !is.na(est$n_nonzero) & est$n_nonzero < min_nonzero
  if (any(rare))
    message(length(unique(est$species[rare])), " species observed in fewer than ", min_nonzero,
            " samples are left out of the tests (see `min_nonzero`).")
  est <- est[!rare, ]
  combine <- switch(method,
    simes      = function(p) min(sort(p) * length(p) / seq_along(p)),
    bonferroni = function(p) min(1, length(p) * min(p)),
    cauchy     = function(p) {
      ## tan((0.5 - p) pi) overflows for p close to 0: use 1 / (p pi) there
      t <- ifelse(p < 1e-15, 1 / (p * pi), tan((0.5 - p) * pi))
      0.5 - atan(mean(t)) / pi
    })
  data.frame(covariate = covariates,
             p.value   = vapply(covariates, function(k) combine(est$p.value[est$covariate == k]), numeric(1)),
             method    = method, n_species = length(unique(est$species)),
             row.names = NULL, stringsAsFactors = FALSE)
}


#' Extract variance-covariance of residuals 'Sigma'
#'
#' @name sigma.PLNfit
#' @description Extract the variance-covariance matrix of the residuals, usually noted \deqn{\Sigma} in PLN models. This captures the correlation between the species in the latent space.
#'
#' @inheritParams coef.PLNfit
#'
#' @return A semi definite positive matrix of size p, assuming there are p species in the model.
#'
#' @export
#'
#' @seealso [coef.PLNfit()], [standard_error.PLNfit()] and [vcov.PLNfit()] for other ways to access \deqn{\Sigma}.
#'
#' @importFrom stats sigma
#' @examples
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPLN <- PLN(Abundance ~ 1 + offset(log(Offset)), data = trichoptera)
#' sigma(myPLN) ## Sigma
sigma.PLNfit <- function(object, ...) {
  stopifnot(isPLNfit(object))
  object$model_par$Sigma
}

#' Component-wise standard errors of B
#'
#' @description Extracts univariate standard errors for the estimated coefficient of B.
#'
#' @details The variational estimator of B is an M-estimator: its asymptotic variance is given by
#' a sandwich formula (Westling and McCormick, 2019; Batardière, Chiquet and Mariadassou, 2024).
#' `"sandwich"` is this estimator, computed exactly through the Schur complement of the block of
#' the covariance parameters (`Omega`, or `sigma2` and `rho` for the `genpop` covariance; a `rho`
#' on the boundary of `[0, 1]` is held fixed).
#' `"variational"` (the inverse of the variational Fisher information) severely underestimates the
#' variance and is deprecated. `"jackknife"` and `"bootstrap"` refit the model on resampled data;
#' the jackknife starts each fit from the full one.
#'
#' None of them is computed by [PLN()] by default: the estimator requested is computed on the
#' first call (see `PLNfit$compute_variance()`), then stored in the fit. Its cost may exceed that of
#' the fit: the sandwich with a full covariance costs O(n d p^3) per conjugate gradient iteration,
#' the jackknife n fits started from the full fit. The sandwich relies on asymptotics in n with p
#' fixed: when p is not small compared to n, it underestimates the variance, and the jackknife is
#' preferable. The fits of the jackknife and of the bootstrap are dispatched with
#' [parallel::mclapply()]: set the number of workers with `options(mc.cores = )` (Unix-like systems
#' only), preferably with a single BLAS thread (see the vignette "PLN").
#'
#' @param object an R6 object with class PLNfit
#' @param type string describing the type of variance approximation: "sandwich", "variational", "jackknife" or "bootstrap". Default is "sandwich".
#' @param parameter string describing the target parameter: either B (regression coefficients) or Omega (inverse residual covariance)
#'
#' @seealso [vcov.PLNfit()] for the complete variance covariance estimation of the coefficient
#'
#' @return A p * d positive matrix (same size as \eqn{B}) with standard errors for the coefficients of \eqn{B}
#' @examples
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPLN <- PLN(Abundance ~ 1 + offset(log(Offset)), data = trichoptera)
#' standard_error(myPLN) ## computed now, then stored in myPLN
#' @export
standard_error <- function(object, type = c("sandwich", "variational", "jackknife", "bootstrap"), parameter = c("B", "Omega")) {
  UseMethod("standard_error", object)
}

#' @describeIn standard_error Component-wise standard errors of B in [`PLNfit`]
#' @export
standard_error.PLNfit <- function(object, type = c("sandwich", "variational", "jackknife", "bootstrap"), parameter = c("B", "Omega")) {
  type <- match.arg(type)
  par  <- match.arg(parameter)
  if (type == "sandwich" && par == "Omega")
    stop("The sandwich estimator is only available for B.")
  variance_estimator(object, type)  # computed now if needed
  attr(object$model_par[[par]], paste0("variance_", type)) %>% sqrt()
}

#' Extract log-likelihood of a fitted PLN model
#'
#' @name logLik.PLNfit
#' @description Returns the variational lower bound of the log-likelihood as a `"logLik"` object,
#' compatible with [stats::AIC()] and [stats::BIC()].
#'
#' @param object an R6 object with class [`PLNfit`]
#' @param ... additional parameters for S3 compatibility. Not used
#' @return An object of class `"logLik"`. The numeric value is the variational ELBO.
#' Attributes `df` and `nobs` hold the number of parameters and observations.
#'
#' @importFrom stats logLik
#' @export
#' @examples
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' model <- PLN(Abundance ~ 1, data = trichoptera)
#' logLik(model)
logLik.PLNfit <- function(object, ...) {
  stopifnot(isPLNfit(object))
  structure(object$loglik, class = "logLik", df = object$nb_param, nobs = object$n)
}

#' Akaike Information Criterion for a fitted PLN model
#'
#' @name AIC.PLNfit
#' @description Computes the variational AIC as `loglik - nb_param` (larger is better).
#' This follows the maximization convention used throughout PLNmodels.
#'
#' @param object an R6 object with class [`PLNfit`]
#' @param k not used, present for S3 compatibility.
#' @param ... additional parameters for S3 compatibility. Not used
#' @return A scalar: the variational AIC (larger is better).
#'
#' @importFrom stats AIC
#' @export
#' @examples
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' model <- PLN(Abundance ~ 1, data = trichoptera)
#' AIC(model)
AIC.PLNfit <- function(object, ..., k = 2) {
  stopifnot(isPLNfit(object))
  object$AIC
}

#' Bayesian Information Criterion for a fitted PLN model
#'
#' @name BIC.PLNfit
#' @description Computes the variational BIC as `loglik - 0.5 * log(n) * nb_param` (larger is better).
#' This follows the maximization convention used throughout PLNmodels.
#'
#' @param object an R6 object with class [`PLNfit`]
#' @param ... additional parameters for S3 compatibility. Not used
#' @return A scalar: the variational BIC (larger is better).
#'
#' @importFrom stats BIC
#' @export
#' @examples
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' model <- PLN(Abundance ~ 1, data = trichoptera)
#' BIC(model)
BIC.PLNfit <- function(object, ...) {
  stopifnot(isPLNfit(object))
  object$BIC
}

#' Integrated Classification Likelihood
#'
#' @name ICL
#' @description Generic function to compute the Integrated Classification Likelihood (ICL) of a fitted model.
#' ICL = BIC - entropy of the variational distribution (larger is better).
#'
#' @param object a fitted model object
#' @param ... additional parameters passed to methods
#' @return A scalar: the variational ICL (larger is better).
#' @export
ICL <- function(object, ...) UseMethod("ICL")

#' @rdname ICL
#' @description `ICL.PLNfit`: ICL for a fitted [`PLNfit`].
#' @param object an R6 object with class [`PLNfit`]
#' @export
#' @examples
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' model <- PLN(Abundance ~ 1, data = trichoptera)
#' ICL(model)
ICL.PLNfit <- function(object, ...) {
  stopifnot(isPLNfit(object))
  object$ICL
}

## Standard errors for the models where they are not available: NA for B, an error for Omega
standard_error_not_available <- function(object, parameter, model) {
  if (parameter == "Omega")
    stop("Omega is not estimated as such in ", model, " models")
  warning("Standard error of B is not implemented yet for ", model, " models")
  theta_sd <- coef.PLNfit(object)
  theta_sd[ , ] <- NA
  theta_sd
}

#' @describeIn standard_error Component-wise standard errors of B in [`PLNfit_fixedcov`]
#' @export
standard_error.PLNfit_fixedcov <- function(object, type = c("sandwich", "variational", "jackknife", "bootstrap"), parameter = c("B", "Omega")) {
  if (match.arg(parameter) == "Omega")
    stop("Omega is not estimated for fixed covariance model")
  standard_error.PLNfit(object, type, parameter)
}
