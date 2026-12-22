## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##  CLASS PLNfit #######################################
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#' An R6 Class to represent a PLNfit in a standard, general framework
#'
#' @description The function [PLN()] fit a model which is an instance of a object with class [`PLNfit`].
#' Objects produced by the functions [PLNnetwork()], [PLNPCA()], [PLNmixture()] and [PLNLDA()] also enjoy the methods of [PLNfit()] by inheritance.
#'
#' This class comes with a set of R6 methods, some of them being useful for the user and exported as S3 methods.
#' See the documentation for [coef()], [sigma()], [predict()], [vcov()] and [standard_error()].
#'
#' Fields are accessed via active binding and cannot be changed by the user.
#'
## Parameters common to all PLN-xx-fit methods (shared with PLNfit but inheritance does not work)
#' @param responses the matrix of responses (called Y in the model). Will usually be extracted from the corresponding field in PLNfamily-class
#' @param covariates design matrix (called X in the model). Will usually be extracted from the corresponding field in PLNfamily-class
#' @param offsets offset matrix (called O in the model). Will usually be extracted from the corresponding field in PLNfamily-class
#' @param weights an optional vector of observation weights to be used in the fitting process.
#' @param data an optional data frame, list or environment (or object coercible by as.data.frame to a data frame) containing the variables in the model. If not found in data, the variables are taken from environment(formula), typically the environment from which PLN is called.
#' @param formula model formula used for fitting, extracted from the formula in the upper-level call
#' @param control a list-like structure for controlling the fit, see [PLN_param()].
#' @param config part of the \code{control} argument which configures the optimizer
#' @param nullModel null model used for approximate R2 computations. Defaults to a GLM model with same design matrix but not latent variable.
#' @param B matrix of regression matrix
#' @param Sigma variance-covariance matrix of the latent variables
#' @param Omega precision matrix of the latent variables. Inverse of Sigma.
#'
#' @inherit PLN details
#'
#' @rdname PLNfit
#' @include PLNfit-class.R
#' @importFrom R6 R6Class
#' @import torch
#'
#' @examples
#' \dontrun{
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPLN <- PLN(Abundance ~ 1, data = trichoptera)
#' class(myPLN)
#' print(myPLN)
#' }
PLNfit <- R6Class(
  classname = "PLNfit",
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## PRIVATE MEMBERS ----
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  private = list(
    ## PRIVATE INTERNAL FIELDS
    formula    = NA    , # the formula call for the model as specified by the user
    B          = NA    , # regression parameters of the latent layer
    Sigma      = NA    , # covariance matrix of the latent layer
    Omega      = NA    , # precision matrix of the latent layer. Inverse of Sigma
    S2         = NA    , # variational parameters for the variances
    M          = NA    , # variational parameters for the means
    Z          = NA    , # matrix of latent variable
    A          = NA    , # matrix of expected counts (under variational approximation)
    Ji         = NA    , # element-wise approximated loglikelihood
    R2         = NA    , # approximated goodness of fit criterion
    R2_pending = FALSE , # R2 requested by the post-treatment, computed at its first access
    w          = NULL  , # observation weights, stored at initialization
    X          = NULL  , # design matrix, stored at initialization for latent_pos
    post_data  = NULL  , # list(Y, X, O, w, config_optim) stored by postTreatment() for
                         # the a posteriori variance estimators (see compute_variance())
    optimizer  = list(), # list of links to the functions doing the optimization
    backend    = NULL,   # backend of the optimization
    monitoring = list(), # list with optimization monitoring quantities

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## PRIVATE TORCH METHODS FOR OPTIMIZATION
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    torch_elbo = function(data, params, index=torch_tensor(1:self$n)) {
      S2 <- torch_exp(params$psi[index])
      Z  <- data$O[index] + params$M[index]
      A  <- torch_exp(Z + .5 * S2)
      res <- .5 * sum(data$w[index]) * torch_logdet(private$torch_Sigma(data, params, index)) +
        sum(data$w[index,NULL] * (A - data$Y[index] * Z - .5 * params$psi[index]))
      res
    },

    torch_Sigma = function(data, params, index=torch_tensor(1:self$n)) {
      ws     <- torch_sqrt(data$w[index, NULL])
      M_res  <- params$M[index] - torch_mm(data$X[index], params$B)
      S2_bar <- torch_sum(data$w[index, NULL] * torch_exp(params$psi[index]), 1)
      MtM    <- torch_mm(torch_t(ws * M_res), ws * M_res)
      (MtM + torch_diag(S2_bar)) / sum(ws*ws)
    },

    torch_Omega = function(data, params) {
      torch::torch_inverse(params$Sigma)
    },

    torch_vloglik = function(data, params) {
      S2    <- torch_exp(params$psi)
      M_res <- params$M - torch_mm(data$X, params$B)

      Ji_tmp = .5 * torch_logdet(params$Omega) +
        torch_sum(data$Y * params$Z - params$A + .5 * params$psi, dim = 2) -
        .5 * torch_sum(torch_mm(M_res, params$Omega) * M_res + S2 * torch_diag(params$Omega), dim = 2)
      Ji <- - torch_sum(.logfactorial_torch(data$Y), dim = 2) + Ji_tmp
      Ji <- .5 * self$p + as.numeric(Ji$cpu())
      Ji
    },

    torch_optimize = function(data, params, config) {

      if (config$trace >  1)
        message (paste("optimizing with device: ", config$device))
      ## Conversion of data and parameters to torch tensors (pointers)
      ## X is already column-normalized by optimize() before this call.
      data    <- lapply(data, torch_tensor, dtype = torch_float32(), device = config$device)  # Y, X, O, w
      ## psi = log(S2), unconstrained, replaces S2 (as in the other backends)
      S2_init <- params$S2
      params$S2 <- NULL
      params  <- lapply(params, torch_tensor, dtype = torch_float32(), requires_grad = TRUE, device = config$device)
      params$psi <- torch_tensor(log(S2_init), dtype = torch_float32(), requires_grad = TRUE, device = config$device)

      ## Initialize optimizer
      optimizer <- switch(config$algorithm,
          "RPROP"   = optim_rprop(params  , lr = config$lr, etas = config$etas, step_sizes = config$step_sizes),
          "RMSPROP" = optim_rmsprop(params, lr = config$lr, weight_decay = config$weight_decay, momentum = config$momentum, centered = config$centered),
          "ADAM"    = optim_adam(params   , lr = config$lr, weight_decay = config$weight_decay),
          "ADAGRAD" = optim_adagrad(params, lr = config$lr, weight_decay = config$weight_decay)
      )

      ## Optimization loop
      status <- 5
      num_epoch  <- config$num_epoch
      num_batch  <- config$num_batch
      batch_size <- floor(self$n/num_batch)

      objective <- double(length = config$num_epoch + 1)
      for (iterate in 1:num_epoch) {
        # rearrange the data each epoch
        permute = torch::torch_tensor(sample.int(self$n), dtype = torch_long(), device=config$device)

        for (batch_idx in 1:num_batch) {
          # here index is a vector of the indices in the batch
          index <- permute[(batch_size*(batch_idx - 1) + 1):(batch_idx*batch_size)]

          ## Optimization
          optimizer$zero_grad() # reinitialize gradients
          loss <- private$torch_elbo(data, params, index) # compute current ELBO
          loss$backward()                   # backward propagation
          optimizer$step()                  # optimization
        }

        ## assess convergence
        objective[iterate + 1] <- loss$item()
        delta_f   <- abs(objective[iterate] - objective[iterate + 1]) / abs(objective[iterate + 1])

        ## Error message if objective diverges
        if (!is.finite(loss$item())) {
          stop(sprintf("The ELBO diverged during the optimization procedure.\nConsider using:\n* a different optimizer (current optimizer: %s)\n* a smaller learning rate (current rate: %.3f)\nwith `control = PLN_param(backend = 'torch', config_optim = list(algorithm = ..., lr = ...))`",
                       config$algorithm, config$lr))
        }

        ## display progress
        if (config$trace >  1 && (iterate %% 50 == 1))
          cat('\niteration: ', iterate, 'objective', objective[iterate + 1],
              'delta_f'  , round(delta_f, 6))

        ## Check for convergence
        if (delta_f < config$ftol_rel) status <- 3
        if (status %in% c(3,4)) {
          objective <- objective[1:iterate + 1]
          break
        }
      }

      params$Sigma <- private$torch_Sigma(data, params)
      params$Omega <- private$torch_Omega(data, params)
      params$Z     <- data$O + params$M
      params$A     <- torch_exp(params$Z + torch_exp(params$psi)/2)

      out <- lapply(params, function(x) {
        x = x$cpu()
        as.matrix(x)}
        )
      out$S2  <- exp(out$psi)
      out$psi <- NULL
      out$Ji <- private$torch_vloglik(data, params)
      out$monitoring <- list(
          objective  = objective,
          iterations = iterate,
          status     = status,
          backend = "torch"
        )
      out
    },

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## PRIVATE METHODS FOR VARIANCE OF THE ESTIMATORS
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    variance_variational = function(X, config = config_default_nlopt) {
    ## Variance of B for n data points
      A <- mask_missing(private$A, private$post_data$Y)  # observed counts only
      fisher <- Matrix::bdiag(lapply(1:self$p, function(j) {
        crossprod(X, A[, j] * X) # t(X) %*% diag(A[, j]) %*% X
      }))
      vcov_B <- tryCatch(Matrix::solve(fisher), error = function(e) {e})
      if (is(vcov_B, "error")) {
        warning(paste("Inversion of the Fisher information matrix failed with following error message:",
                      vcov_B$message, "Returning NA", sep = "\n"))
        vcov_B <- matrix(NA, nrow = self$d, ncol = self$p)
        var_B  <- matrix(NA, nrow = self$d, ncol = self$p)
      } else {
        var_B <- vcov_B %>% diag() %>% matrix(nrow = self$d)
      }
      rownames(vcov_B) <- colnames(vcov_B) <- private$coef_names()
      attr(private$B, "vcov_variational") <- vcov_B
      dimnames(var_B) <- dimnames(private$B)
      attr(private$B, "variance_variational") <- var_B

      ## Variance of Omega: inverse Gaussian Fisher information of a symmetric
      ## matrix, (Omega_kk Omega_ll + Omega_kl^2) / n (2 Omega_kk^2 / n on the diagonal)
      Omega <- as.matrix(private$Omega)
      var_Omega <- (outer(diag(Omega), diag(Omega)) + Omega^2) / self$n
      dimnames(var_Omega) <- dimnames(private$Omega)
      attr(private$Omega, "variance_variational") <- var_Omega
      invisible(list(var_B = var_B, var_Omega = var_Omega))
    },

    ## Names of the entries of vec(B): "species_covariate", species varying slowest
    coef_names = function() {
      expand.grid(covariates = rownames(private$B),
                  responses  = colnames(private$B)) %>% rev() %>%
        apply(1, paste0, collapse = "_")
    },

    ## Block-diagonal (one block per species) covariance of the resampled B:
    ## scale * cov(), with scale = (n - 1)^2 / n for the jackknife and
    ## (R - 1) / R for R bootstrap resamples, as for the variances
    compute_vcov_from_resamples = function(resamples, scale){
      B_list = resamples %>% map("B")
      vcov_B = lapply(seq(1, ncol(private$B)), function(B_col){
        param_ests_for_col = B_list %>% map(~.x[, B_col])
        param_ests_for_col = do.call(rbind, param_ests_for_col)
        scale * cov(param_ests_for_col)
      })
      vcov_B <- methods::as(Matrix::bdiag(vcov_B), "generalMatrix")
      dimnames(vcov_B) <- rep(list(private$coef_names()), 2)
      vcov_B
    },

    ## Structure of Omega seen by the sandwich estimator: "full", "diagonal",
    ## "spherical", "parametrized" (Omega = Omega(eta), see omega_parametrization())
    ## or "fixed" (Omega not estimated)
    sandwich_structure = function() {
      switch(self$vcov_model, full = "full", diagonal = "diagonal", spherical = "spherical",
             genpop = "parametrized", "fixed")
    },

    ## For Omega = Omega(eta) with a few parameters eta: list of the derivatives
    ## dOmega/deta_k (dOmega) and matrix (list) of the second derivatives (d2Omega)
    omega_parametrization = function() {NULL},

    ## Sandwich estimators of the variance of vec(B): exact (Schur complement of
    ## the Omega block) and approximate (B-Omega cross terms neglected)
    vcov_sandwich_B = function(Y, X, w = rep(1, nrow(Y))) {
      B <- if (nrow(private$B) == ncol(X)) private$B else
        solve(crossprod(X, w * X), crossprod(X, w * private$M))  # profiled B (augmented designs)
      S2 <- matrix(private$S2, nrow(Y), ncol(Y))
      W <- private$M - X %*% B
      Omega <- as.matrix(private$Omega)
      Edir <- H2 <- matrix(0, 0, 0)
      if (private$sandwich_structure() == "parametrized") {
        par  <- private$omega_parametrization()
        Edir <- vapply(par$dOmega, as.vector, numeric(self$p^2))
        ## second-order term <sum_i w_i dJ_i/dOmega, d2Omega> / n, with
        ## dJ_i/dOmega = (Sigma - w_i w_i' - diag(s_i^2)) / 2
        Gsum <- 0.5 * (sum(w) * solve(Omega) - crossprod(W * sqrt(w)) - diag(colSums(w * S2), self$p))
        H2 <- matrix(vapply(par$d2Omega, function(D) sum(Gsum * D), numeric(1)),
                     length(par$dOmega)) / nrow(Y)
      }
      ## missing counts: their scores and curvature in B vanish (A and Y set to 0)
      sand <- sandwich_variance_B(fill_missing(Y), X, mask_missing(private$A, Y), W, S2, Omega, w,
                                  private$sandwich_structure(), Edir, H2)
      if (sand$singular)
        warning("The curvature of the objective in B is numerically singular (species with almost ",
                "only zeros?): the sandwich estimator uses its pseudo-inverse and is unreliable.")
      if (sand$cg_iterations > 0 && sand$cg_residual > 1e-6)
        warning("The conjugate gradient of the exact sandwich estimator did not converge (relative residual ",
                signif(sand$cg_residual, 2), ").")
      names_B <- if (nrow(private$B) == ncol(X)) private$coef_names() else NULL
      vcov_sand <- sand$exact
      dimnames(vcov_sand) <- list(names_B, names_B)
      attr(private$B, "vcov_sandwich") <- vcov_sand
      attr(private$B, "variance_sandwich") <-
        matrix(diag(vcov_sand), nrow = ncol(X), ncol = self$p,
               dimnames = if (nrow(private$B) == ncol(X)) dimnames(private$B) else NULL)
    },

    ## Parameters held fixed during the optimization, passed to the optimizer
    ## with the others: none here, see PLNfit_fixedcov and PLNfit_genpop
    fixed_params = function() {list()},

    ## Parameters whose bias and variance are estimated by resampling
    resampled_params = c("B", "Omega"),

    ## Estimates of B and Omega on subsets of the samples, started from the
    ## starting point of PLN() or, if warm, from the current fit. A warm start
    ## stops close to the current fit: the tolerances are then tightened to 1e-8.
    resample_fits = function(Y, X, O, w, subsets, config, warm = FALSE) {
      if (warm) {
        for (tol in intersect(c("ftol_em", "ftol_in", "ftol_rel"), names(config)))
          config[[tol]] <- min(config[[tol]], 1e-8)
        S2 <- matrix(private$S2, nrow(Y), ncol(Y))
      }
      parallel::mclapply(subsets, function(subset) {
        data <- list(Y = Y[subset, , drop = FALSE],
                     X = X[subset, , drop = FALSE],
                     O = O[subset, , drop = FALSE],
                     w = w[subset])
        start <- if (warm) {
          list(B = private$B[, , drop = FALSE], M = private$M[subset, , drop = FALSE],
               S2 = S2[subset, , drop = FALSE])
        } else compute_PLN_starting_point(data$Y, data$X, data$O, data$w)
        args <- list(data = data,
                     params = c(start, private$fixed_params()),
                     config = config)
        ## only the resampled parameters are sent back (Omega is p x p)
        do.call(private$optimizer_fn("main"), args)[private$resampled_params]
      }, mc.cores = getOption("mc.cores", 1L))
    },

    variance_jackknife = function(Y, X, O, w, config = config_default_nlopt) {
      jacks <- private$resample_fits(Y, X, O, w, lapply(seq_len(self$n), function(i) -i), config, warm = TRUE)
      for (par in private$resampled_params) {
        estimates <- map(jacks, par)
        mean_jack <- reduce(estimates, `+`) / self$n
        var_jack  <- estimates %>% map(~( (. - mean_jack)^2)) %>% reduce(`+`) %>%
          `dimnames<-`(dimnames(private[[par]]))
        estimate  <- private[[par]][,] ## strips attributes while preserving names
        attr(private[[par]], "bias") <- (self$n - 1) * (mean_jack - estimate)
        attr(private[[par]], "variance_jackknife") <- (self$n - 1) / self$n * var_jack
      }
      attr(private$B, "vcov_jackknife") <- private$compute_vcov_from_resamples(jacks, (self$n - 1)^2 / self$n)
    },

    variance_bootstrap = function(Y, X, O, w, n_resamples = 100, config = config_default_nlopt) {
      resamples <- replicate(n_resamples, sample.int(self$n, replace = TRUE), simplify = FALSE)
      boots <- private$resample_fits(Y, X, O, w, resamples, config)
      for (par in private$resampled_params) {
        estimates <- map(boots, par)
        mean_boot <- reduce(estimates, `+`) / n_resamples
        attr(private[[par]], "variance_bootstrap") <-
          estimates %>% map(~( (. - mean_boot)^2)) %>% reduce(`+`) %>%
          `dimnames<-`(dimnames(private[[par]])) / n_resamples
      }
      attr(private$B, "vcov_bootstrap") <- private$compute_vcov_from_resamples(boots, (n_resamples - 1) / n_resamples)
    },

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## PRIVATE METHOD FOR DEVIANCE/R2
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    approx_r2 = function(responses, covariates, offsets, weights, nullModel = NULL) {
      if (is.null(nullModel)) nullModel <- nullModelPoisson(responses, covariates, offsets, weights)
      loglik <- logLikPoisson(responses, self$latent, weights)
      lmin   <- logLikPoisson(responses, nullModel, weights)
      lmax   <- logLikPoisson(responses, log(responses), weights)
      private$R2 <- (loglik - lmin) / (lmax - lmin)
    },

    ## Set optimizer$main and (optionally) optimizer$vestep according to the backend. A method of
    ## the object is stored by its name, resolved by optimizer_fn(): a function stored in a field
    ## keeps the environment of the original object after a clone
    setup_optimizer = function(backend, nlopt_fn, newton_fn,
                               nlopt_vestep_fn = NULL, newton_vestep_fn = NULL) {
      private$backend <- backend
      private$optimizer$main <- if (backend == "torch") {
        "torch_optimize"
      } else if (backend == "builtin") {
        newton_fn
      } else {
        nlopt_fn
      }
      if (!is.null(nlopt_vestep_fn))
        private$optimizer$vestep <-
          if (backend == "builtin") newton_vestep_fn else nlopt_vestep_fn
    },

    ## The function of the optimizer `which` (a method of the object if stored by its name)
    optimizer_fn = function(which = "main") {
      fn <- private$optimizer[[which]]
      if (is.character(fn)) private[[fn]] else fn
    }

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## END OF PRIVATE METHODS
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

  ),
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## PUBLIC MEMBERS
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  public = list(

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## CONSTRUCTOR
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    #' @description Initialize a [`PLNfit`] model
    #' @importFrom stats lm.wfit lm.fit poisson residuals coefficients runif
    initialize = function(responses, covariates, offsets, weights, formula, control) {
      ## problem dimensions
      n <- nrow(responses); p <- ncol(responses); d <- ncol(covariates)
      ## set up various quantities
      private$formula <- formula # user formula call
      if (identical(control$backend, "torch") && anyNA(responses))
        stop("The torch backend does not handle missing counts: use backend = \"builtin\" or \"nlopt\".", call. = FALSE)
      private$w       <- weights
      private$X       <- covariates
      ## initialize the variational parameters
      if (isPLNfit(control$inception)) {
        if (control$trace > 1) cat("\n User defined inceptive PLN model")
        stopifnot(isTRUE(all.equal(dim(control$inception$model_par$B), c(d,p))))
        private$Sigma <- control$inception$model_par$Sigma
        private$B     <- control$inception$model_par$B
        private$M     <- control$inception$var_par$M
        private$S2    <- control$inception$var_par$S2
      } else {
        if (control$trace > 1) cat("\n Use LM after log transformation to define the inceptive model")
        start_point <- compute_PLN_starting_point(Y = responses, X = covariates, O = offsets, w = weights,
                                                   method = if (is.null(control$init_method)) "LM" else control$init_method)
        private$B  <- start_point$B
        private$M  <- start_point$M
        private$S2 <- start_point$S2
      }
      ## nlopt: B and Omega profiled at every evaluation (default), or EM loop (see PLN_param())
      nlopt_main_fn <- if (isTRUE(control$config_optim$profiled)) nlopt_optimize_full_profiled else nlopt_optimize_full
      private$setup_optimizer(control$backend,
        nlopt_main_fn,                builtin_optimize_full,
        nlopt_optimize_vestep_full,  builtin_optimize_vestep_full)
    },

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## SETTER METHOD
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    #' @description
    #' Update a [`PLNfit`] object
    #' @param M     matrix of variational parameters for the mean
    #' @param S2    matrix of variational parameters for the variance
    #' @param Ji    vector of variational lower bounds of the log-likelihoods (one value per sample)
    #' @param R2    approximate R^2 goodness-of-fit criterion
    #' @param Z     matrix of latent vectors (includes covariates and offset effects)
    #' @param A     matrix of fitted values
    #' @param monitoring a list with optimization monitoring quantities
    #' @return Update the current [`PLNfit`] object
    update = function(B=NA, Sigma=NA, Omega=NA, M=NA, S2=NA, Ji=NA, R2=NA, Z=NA, A=NA, monitoring=NA) {
      if (!identical(B,          NA)) private$B          <- B
      if (!identical(Sigma,      NA)) private$Sigma      <- Sigma
      if (!identical(Omega,      NA)) private$Omega      <- Omega
      if (!identical(M,          NA)) private$M          <- M
      if (!identical(S2,         NA)) private$S2         <- S2
      if (!identical(Z,          NA)) private$Z          <- Z
      if (!identical(A,          NA)) private$A          <- A
      if (!identical(Ji,         NA)) private$Ji         <- Ji
      if (!identical(R2,         NA)) { private$R2 <- R2; private$R2_pending <- FALSE }
      if (!identical(monitoring, NA)) private$monitoring <- monitoring
    },

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## GENERIC OPTIMIZER
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    #' @description Call to the NLopt or TORCH optimizer and update of the relevant fields
    optimize = function(responses, covariates, offsets, weights, config) {
      nrm  <- normalize_covariates(covariates)
      config <- ridge_config(config, nrm, ncol(responses), private$backend)
      args <- list(data   = list(Y = responses, X = nrm$X_sc, O = offsets, w = weights),
                   params = c(list(B = sweep(private$B, 1, nrm$scales, "*"),
                                   M = private$M, S2 = private$S2), private$fixed_params()),
                   config = config)
      optim_out <- do.call(private$optimizer_fn("main"), args)
      optim_out$B <- sweep(optim_out$B, 1, nrm$scales, "/")
      do.call(self$update, optim_out)
    },

    #' @description Result of one call to the VE step of the optimization procedure: optimal variational parameters (M, S2) and corresponding log likelihood values for fixed model parameters (Sigma, B). Intended to position new data in the latent space.
    #' @param B Optional fixed value of the regression parameters
    #' @param Sigma variance-covariance matrix of the latent variables
    #' @return A list with three components:
    #'  * the matrix `M` of variational means,
    #'  * the matrix `S2` of variational variances
    #'  * the vector `log.lik` of (variational) log-likelihood of each new observation
    optimize_vestep = function(covariates, offsets, responses, weights,
                      B = self$model_par$B,
                      Omega = self$model_par$Omega,
                      control = PLN_param(backend = "nlopt")) {
      n <- nrow(responses); p <- ncol(responses)
      ## initialize variational parameters with current value if dimension is the same
      if ((p != self$p) || (n != self$n)) {
        params0 <- list(M = covariates %*% B, S2 = matrix(.01, n, p))
      } else {
        params0 <- list(M = private$M, S2 = private$S2)
      }
      ## B, Omega are fixed and passed alongside the variational parameters
      params0$B     <- as.matrix(B)
      params0$Omega <- as.matrix(Omega)
      args <- list(data = list(Y = responses, X = covariates, O = offsets, w = weights),
                   params = params0,
                   config = control$config_optim)
      optim_out <- do.call(private$optimizer$vestep, args)
      optim_out
    },

    #' @description Update R2, fisher and std_err fields after optimization
    #' @param config_post a list for controlling the post-treatments (optional bootstrap, jackknife, R2, etc.). See details
    #' @param config_optim a list for controlling the optimization (optional bootstrap, jackknife, R2, etc.). See details
    #' @details The list of parameters `config` controls the post-treatment processing, with the following entries:
    #' * jackknife boolean indicating whether jackknife should be performed to evaluate bias and variance of the model parameters. Default is FALSE.
    #' * bootstrap integer indicating the number of bootstrap resamples generated to evaluate the variance of the model parameters. Default is 0 (inactivated).
    #' * variational_var boolean indicating whether the variational Fisher information matrix should be computed to estimate the variance of the model parameters. Deprecated: it severely underestimates the variance of B. Default is FALSE.
    #' * sandwich_var boolean indicating whether the sandwich estimator of the variance of B should be computed (exact, with the approximation neglecting the cross terms between B and Omega also stored). Default is FALSE.
    #' * trace integer for verbosity. should be > 1 to see output in post-treatments
    postTreatment = function(responses, covariates, offsets, weights = rep(1, nrow(responses)), config_post, config_optim, nullModel = NULL) {
      ## PARAMATERS DIMNAMES
      ## Set names according to those of the data matrices. If missing, use sensible defaults
      if (is.null(colnames(responses)))
        colnames(responses) <- paste0("Y", 1:self$p)
      if (self$d > 0) {
        if (is.null(colnames(covariates))) colnames(covariates) <- paste0("X", 1:self$d)
        colnames(private$B) <- colnames(responses)
        rownames(private$B) <- colnames(covariates)
      }
      rownames(private$Sigma) <- colnames(private$Sigma) <- colnames(responses)
      rownames(private$Omega) <- colnames(private$Omega) <- colnames(responses)
      rownames(private$M) <- rownames(responses)
      if (!identical(private$S2, NA) && ncol(private$S2) == self$q) {
        rownames(private$S2) <- rownames(responses)
        colnames(private$S2) <- 1:self$q
      }

      ## OPTIONAL POST-TREATMENT (potentially costly)
      ## 1. approximated R2 with Poisson-based deviance. Without a null model (given by the
      ##    collections), the one GLM per species it needs is only fitted at the first access
      ##    to R_squared, from the data stored below
      private$R2_pending <- FALSE
      if (isTRUE(config_post$rsquared)) {
        if (is.null(nullModel)) private$R2_pending <- TRUE
        else private$approx_r2(responses, covariates, offsets, weights, nullModel)
      }
      ## 2. data kept for the variance estimators, computed now if requested or
      ##    later on demand (compute_variance(), standard_error(), vcov(), ...)
      private$post_data <- list(Y = responses, X = covariates, O = offsets, w = weights,
                                config_optim = if (!missing(config_optim)) config_optim)
      if (config_post$variational_var) warn_variational_var()
      types <- c("variational", "jackknife", "bootstrap", "sandwich")[c(
        config_post$variational_var, config_post$jackknife, config_post$bootstrap > 0, config_post$sandwich_var)]
      for (type in types) {
        if (config_post$trace > 1) cat("\n\tComputing", type, "estimator of the variance...")
        self$compute_variance(type, n_resamples = config_post$bootstrap)
      }
    },

    #' @description Compute an estimator of the variance of the parameters, after the fit. The
    #' result is stored in the fit, and used by [standard_error()], [vcov.PLNfit()],
    #' [confint.PLNfit()], [test_coefficients()] and [test_covariates()], which call this method
    #' themselves when needed.
    #' @param type the estimator: `"sandwich"` (B only; the approximate sandwich is computed at the
    #' same time), `"jackknife"`, `"bootstrap"` or `"variational"` (deprecated), see [standard_error()].
    #' @param n_resamples number of bootstrap resamples.
    #' @return The fit, invisibly.
    compute_variance = function(type = c("sandwich", "jackknife", "bootstrap", "variational"), n_resamples = 100) {
      type <- match.arg(type)
      dat <- private$post_data
      if (is.null(dat))
        stop("The data of the fit are not available: refit the model with PLNmodels >= 1.4.0.")
      switch(type,
        sandwich    = private$vcov_sandwich_B(dat$Y, dat$X, dat$w),
        jackknife   = private$variance_jackknife(dat$Y, dat$X, dat$O, dat$w, config = dat$config_optim),
        bootstrap   = private$variance_bootstrap(dat$Y, dat$X, dat$O, dat$w,
                                                 n_resamples = n_resamples, config = dat$config_optim),
        variational = private$variance_variational(dat$X, config = dat$config_optim))
      invisible(self)
    },

    #' @description Predict position, scores or observations of new data.
    #' @param newdata A data frame in which to look for variables with which to predict. If omitted, the fitted values are used.
    #' @param responses Optional data frame containing the count of the observed variables (matching the names of the provided as data in the PLN function), assuming the interest is in testing the model.
    #' @param type Scale used for the prediction. Either `link` (default, predicted positions in the latent space) or `response` (predicted counts).
    #' @param level Optional integer value the level to be used in obtaining the predictions. Level zero corresponds to the population predictions (default if `responses` is not provided) while level one (default) corresponds to predictions after evaluating the variational parameters for the new data.
    #' @param envir Environment in which the prediction is evaluated
    #'
    #' @details
    #' Note that `level = 1` can only be used if responses are provided,
    #' as the variational parameters can't be estimated otherwise. In the absence of responses, `level` is ignored and the fitted values are returned
    #' @return A matrix with predictions scores or counts.
    predict = function(newdata, responses = NULL, type = c("link", "response"), level = 1, envir = parent.frame()) {

      ## Ignore everything if newdata is not provided
      if (missing(newdata)) {
        return(self$fitted)
      }

      n_new <- nrow(newdata)
      ## Set level to 0 (to bypass VE step) if responses are not provided
      if (is.null(responses)) {
        level <- 0
      }

      ## Extract the model matrices from the new data set with initial formula
      X <- model.matrix(formula(private$formula)[-2], newdata, xlev = attr(private$formula, "xlevels"))
      O <- model.offset(model.frame(formula(private$formula)[-2], newdata))
      if (is.null(O)) O <- matrix(0, n_new, self$p)
      if (is.vector(O)) O <- O %o% rep(1, self$p)  # one offset per sample

      ## Optimize M and S if responses are provided,
      if (level == 1) {
        VE <- self$optimize_vestep(
          covariates = X,
          offsets    = O,
          responses  = as.matrix(responses),
          weights    = rep(1, n_new),
          B          = private$B,
          Omega      = private$Omega
        )
        M <- VE$M          # M_full
        colnames(M) <- colnames(private$B)
        S2 <- VE$S2
      } else {
        # population prediction: M_full = X*B (M_res = 0)
        M <- X %*% private$B
        S2 <- matrix(diag(private$Sigma), nrow = n_new, ncol = self$p, byrow = TRUE)
      }
      rownames(M) <- rownames(newdata)

      type <- match.arg(type)
      results <- switch(
        type,
        link = O + M,
        response = exp(O + M + 0.5 * S2)
      )
      attr(results, "type") <- type
      results
    },

    #' @description Predict position, scores or observations of new data, conditionally on the observation of a (set of) variables
    #' @param cond_responses a data frame containing the count of the observed variables (matching the names of the provided as data in the PLN function)
    #' @param newdata a data frame containing the covariates of the sites where to predict
    #' @param type Scale used for the prediction. Either `link` (default, predicted positions in the latent space) or `response` (predicted counts).
    #' @param var_par Boolean. Should new estimations of the variational parameters of mean and variance be sent back, as attributes of the matrix of predictions. Default to \code{FALSE}.
    #' @param envir Environment in which the prediction is evaluated
    #' @return A matrix with predictions scores or counts.
    predict_cond = function(newdata, cond_responses, type = c("link", "response"), var_par = FALSE, envir = parent.frame()){
      type <- match.arg(type)

      # Checks
      Yc <- as.matrix(cond_responses)
      sp_names <- colnames(self$model_par$B)
      if (!any(colnames(cond_responses) %in% sp_names))
        stop("Yc must be a subset of the species in responses")
      if (!nrow(Yc) == nrow(newdata))
        stop("The number of rows of Yc must match the number of rows in newdata")

      # Dimensions and subsets
      n_new <- nrow(Yc)
      cond <- sp_names %in% colnames(Yc)

      ## Extract the model matrices from the new data set with initial formula
      X <- model.matrix(formula(private$formula)[-2], newdata, xlev = attr(private$formula, "xlevels"))
      O <- model.offset(model.frame(formula(private$formula)[-2], newdata))
      if (is.null(O)) O <- matrix(0, n_new, self$p)
      if (is.vector(O)) O <- O %o% rep(1, self$p)  # one offset per sample

      # Parameters of the conditional law (dense: Sigma is a sparse Matrix for
      # the diagonal and spherical models)
      vcov11 <- as.matrix(private$Sigma[cond ,  cond, drop = FALSE])
      vcov22 <- as.matrix(private$Sigma[!cond, !cond, drop = FALSE])
      vcov12 <- as.matrix(private$Sigma[cond , !cond, drop = FALSE])
      prec11 <- solve(vcov11)
      A <- crossprod(vcov12, prec11)
      Sigma21 <- vcov22 - A %*% vcov12

      # Call to VEstep to obtain M1, S1
      VE <- self$optimize_vestep(
              covariates = X,
              offsets    = O[, cond, drop = FALSE],
              responses  = Yc,
              weights    = rep(1, n_new),
              B          = self$model_par$B[, cond, drop = FALSE],
              Omega      = prec11
          )

      M_res_VE <- VE$M - X %*% self$model_par$B[, cond, drop = FALSE]
      M <- tcrossprod(M_res_VE, A)
      S <- map(1:n_new, ~crossprod(sqrt(VE$S2)[., ] * t(A)) + Sigma21) %>% simplify2array()

      ## mean latent positions in the parameter space
      EZ <- X %*% private$B[, !cond, drop = FALSE] + M + O[, !cond, drop = FALSE]
      colnames(EZ) <- setdiff(sp_names, colnames(Yc))

      # ! We should only add the .5*diag(S2) term only if we want the type="response"
      if (type == "response") {
        if (ncol(EZ) == 1) {
          EZ <- EZ + .5 * S
        } else {
          EZ <- EZ + .5 * t(apply(S, 3, diag))
        }
      }
      results <- switch(type, link = EZ, response = exp(EZ))
      attr(results, "type") <- type
      if (var_par) {
        attr(results, "M") <- M
        attr(results, "S") <- S
      }
      results
    },

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## Print functions -----------------------
    #' @description User friendly print method
    #' @param model First line of the print output
    show = function(model = paste("A multivariate Poisson Lognormal fit with", self$vcov_model, "covariance model.\n")) {
      cat(model)
      cat("==================================================================\n")
      print(as.data.frame(round(self$criteria, digits = 3), row.names = ""))
      cat("==================================================================\n")
      cat("* Useful fields\n")
      cat("    $model_par, $latent, $latent_pos, $var_par, $optim_par\n")
      cat("    $loglik, $BIC, $ICL, $loglik_vec, $nb_param, $criteria\n")
      cat("* Useful S3 methods\n")
      cat("    print(), coef(), sigma(), vcov(), fitted()\n")
      cat("    predict(), predict_cond(), standard_error()\n")
    },

    #' @description User friendly print method
    print = function() { self$show() }

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## Other functions ----------------
  ),

  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ##  ACTIVE BINDINGS ----
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  active = list(
    #' @field n number of samples
    n = function() {nrow(private$M)},
    #' @field q number of dimensions of the latent space
    q = function() {ncol(private$M)},
    #' @field p number of species
    p = function() {ncol(private$B)},
    #' @field d number of covariates
    d = function() {nrow(private$B)},
    #' @field nb_param number of parameters in the current PLN model
    nb_param   = function() {as.integer(self$p * self$d + self$p * (self$p + 1)/2)},
    #' @field model_par a list with the matrices of the model parameters: B (covariates), Sigma (covariance), Omega (precision matrix), plus some others depending on the variant)
    model_par  = function() {list(B = private$B, Sigma = private$Sigma, Omega = private$Omega, Theta = t(private$B))},
    #' @field var_par a list with the matrices of the variational parameters: M (means) and S2 (variances)
    var_par    = function() {list(M = private$M, S2 = private$S2, S = sqrt(private$S2))},
    #' @field optim_par a list with parameters useful for monitoring the optimization
    optim_par  = function() {private$monitoring},
    #' @field degenerate_species names of the species whose latent variance is above 100 (a standard deviation of 10 on the log scale, see `options(PLNmodels.latent_variance_threshold = )`). The zeros of such a species are fitted by latent means going to minus infinity. This happens to species that are often absent but abundant when present, notably those absent from a whole group of samples (see [structural_zeros()]), for which the model lacks the covariate that explains the absences. In a network fit, such a species ends up connected to most of the others: these edges are artefacts.
    degenerate_species = function() {degenerate_species(private$Sigma)},
    #' @field latent a matrix: values of the latent vector (Z in the model)
    latent     = function() {private$Z},
    #' @field latent_pos a matrix: values of the latent position vector (Z) without covariates effects or offset
    latent_pos = function() {private$M - private$X %*% private$B},
    #' @field fitted a matrix: fitted values of the observations (A in the model)
    fitted     = function() {private$A},
    #' @field vcov_coef matrix: estimated variance-covariance of vec(B), from the first estimator already computed among sandwich, jackknife, bootstrap and variational (NULL if none was computed)
    vcov_coef = function() {
      tryCatch(vcov.PLNfit(self, compute = FALSE), error = function(e) NULL)
    },
    #' @field nb_nonzero number of samples in which each species is observed (NULL before the post-treatment)
    nb_nonzero = function() {if (is.null(private$post_data)) NULL else colSums(private$post_data$Y > 0, na.rm = TRUE)},
    #' @field vcov_model character: the model used for the residual covariance
    vcov_model = function() {"full"},
    #' @field weights observational weights
    weights     = function() {private$w},
    #' @field loglik (weighted) variational lower bound of the loglikelihood
    loglik     = function() {
      if (!is.numeric(private$Ji)) return(0)
      w <- self$weights
      sum(w[w > .Machine$double.eps] * private$Ji[w > .Machine$double.eps])
    },
    #' @field loglik_vec element-wise variational lower bound of the loglikelihood
    loglik_vec = function() {private$Ji},
    #' @field AIC variational lower bound of the AIC
    AIC         = function() {self$loglik - self$nb_param},
    #' @field BIC variational lower bound of the BIC
    BIC        = function() {self$loglik - .5 * log(self$n) * self$nb_param},
    #' @field entropy Entropy of the variational distribution
    entropy    = function() {.5 * (self$n * self$q * log(2*pi*exp(1)) + sum(log(private$S2)))},
    #' @field ICL variational lower bound of the ICL
    ICL        = function() {self$BIC - self$entropy},
    #' @field R_squared approximated goodness-of-fit criterion
    R_squared  = function() {
      if (private$R2_pending) {
        dat <- private$post_data
        private$approx_r2(dat$Y, dat$X, dat$O, dat$w)
        private$R2_pending <- FALSE
      }
      private$R2
    },
    #' @field criteria a vector with loglik, BIC, ICL and number of parameters
    criteria    = function() {data.frame(
        nb_param = self$nb_param, loglik = self$loglik,
        BIC = self$BIC, AIC = self$AIC, ICL = self$ICL
      )
    }
  )
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ##  END OF THE CLASS PLNfit
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
)

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##  CLASS PLNfit_diagonal ##############################
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#' An R6 Class to represent a PLNfit in a standard, general framework, with diagonal residual covariance
#'
#' @param responses the matrix of responses (called Y in the model). Will usually be extracted from the corresponding field in PLNfamily-class
#' @param covariates design matrix (called X in the model). Will usually be extracted from the corresponding field in PLNfamily-class
#' @param offsets offset matrix (called O in the model). Will usually be extracted from the corresponding field in PLNfamily-class
#' @param weights an optional vector of observation weights to be used in the fitting process.
#' @param formula model formula used for fitting, extracted from the formula in the upper-level call
#' @param control a list for controlling the optimization. See details.
#'
#' @rdname PLNfit_diagonal
#' @importFrom R6 R6Class
#'
#' @examples
#' \dontrun{
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPLN <- PLN(Abundance ~ 1, data = trichoptera)
#' class(myPLN)
#' print(myPLN)
#' }
PLNfit_diagonal <- R6Class(
  classname = "PLNfit_diagonal",
  inherit = PLNfit,
  public  = list(
    #' @description Initialize a [`PLNfit`] model
    initialize = function(responses, covariates, offsets, weights, formula, control) {
      super$initialize(responses, covariates, offsets, weights, formula, control)
      private$setup_optimizer(control$backend,
        nlopt_optimize_diagonal,         builtin_optimize_diagonal,
        nlopt_optimize_vestep_diagonal,  builtin_optimize_vestep_diagonal)
    }
  ),
  private = list(
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## PRIVATE TORCH METHODS FOR OPTIMIZATION
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    torch_elbo = function(data, params, index=torch_tensor(1:self$n)) {
      S2 <- torch_exp(params$psi[index])
      Z  <- data$O[index] + params$M[index]
      res <- .5 * sum(data$w[index]) * sum(torch_log(private$torch_sigma_diag(data, params, index))) +
        sum(data$w[index,NULL] * (torch_exp(Z + .5 * S2) - data$Y[index] * Z - .5 * params$psi[index]))
      res
    },

    torch_sigma_diag = function(data, params, index=torch_tensor(1:self$n)) {
      M_res <- params$M[index] - torch_mm(data$X[index], params$B)
      torch_sum(data$w[index,NULL] * (torch_square(M_res) + torch_exp(params$psi[index])), 1) / sum(data$w[index])
    },

    torch_Sigma = function(data, params, index=torch_tensor(1:self$n)) {
      torch_diag(private$torch_sigma_diag(data, params, index))
    },

    torch_vloglik = function(data, params) {
      S2    <- torch_exp(params$psi)
      M_res <- params$M - torch_mm(data$X, params$B)
      omega_diag <- torch_pow(private$torch_sigma_diag(data, params), -1)
      Ji <- .5 * self$p - rowSums(.logfactorial(as.matrix(data$Y))) + as.numeric(
        .5 * sum(torch_log(omega_diag)) +
          torch_sum(data$Y * params$Z - params$A + .5 * params$psi -
                      .5 * (torch_square(M_res) + S2) * omega_diag[NULL,], dim = 2)
      )
      Ji
    }

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## END OF TORCH METHODS
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ),
  active = list(
    #' @field nb_param number of parameters in the current PLN model
    nb_param   = function() {as.integer(self$p * self$d + self$p)},
    #' @field vcov_model character: the model used for the residual covariance
    vcov_model = function() {"diagonal"}
  )
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ##  END OF THE CLASS PLNfit_diagonal
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
)

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##  CLASS PLNfit_spherical  ############################
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#' An R6 Class to represent a PLNfit in a standard, general framework, with spherical residual covariance
#'
#' @param responses the matrix of responses (called Y in the model). Will usually be extracted from the corresponding field in PLNfamily-class
#' @param covariates design matrix (called X in the model). Will usually be extracted from the corresponding field in PLNfamily-class
#' @param offsets offset matrix (called O in the model). Will usually be extracted from the corresponding field in PLNfamily-class
#' @param weights an optional vector of observation weights to be used in the fitting process.
#' @param formula model formula used for fitting, extracted from the formula in the upper-level call
#' @param control a list for controlling the optimization. See details.
#'
#' @rdname PLNfit_spherical
#' @importFrom R6 R6Class
#'
#' @examples
#' \dontrun{
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPLN <- PLN(Abundance ~ 1, data = trichoptera)
#' class(myPLN)
#' print(myPLN)
#' }
PLNfit_spherical <- R6Class(
  classname = "PLNfit_spherical",
  inherit = PLNfit,
  public  = list(
    #' @description Initialize a [`PLNfit`] model
    initialize = function(responses, covariates, offsets, weights, formula, control) {
      super$initialize(responses, covariates, offsets, weights, formula, control)
      private$setup_optimizer(control$backend,
        nlopt_optimize_spherical,         builtin_optimize_spherical,
        nlopt_optimize_vestep_spherical,  builtin_optimize_vestep_spherical)
    }
  ),
  private = list(

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## PRIVATE TORCH METHODS FOR OPTIMIZATION
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    torch_elbo = function(data, params, index=torch_tensor(1:self$n)) {
      S2 <- torch_exp(params$psi[index])
      Z  <- data$O[index] + params$M[index]
      res <- .5 * sum(data$w[index]) * self$p * torch_log(private$torch_sigma2(data, params, index)) -
        sum(data$w[index,NULL] * (data$Y[index] * Z - torch_exp(Z + .5 * S2) + .5 * params$psi[index]))
      res
    },

    torch_sigma2 = function(data, params, index=torch_tensor(1:self$n)) {
      M_res <- params$M[index] - torch_mm(data$X[index], params$B)
      sum(data$w[index, NULL] * (torch_square(M_res) + torch_exp(params$psi[index]))) / (sum(data$w[index]) * self$p)
    },

    torch_Sigma = function(data, params, index=torch_tensor(1:self$n)) {
      torch_eye(self$p) * private$torch_sigma2(data, params, index)
    },

    torch_vloglik = function(data, params) {
      S2    <- torch_exp(params$psi)
      M_res <- params$M - torch_mm(data$X, params$B)
      sigma2 <- private$torch_sigma2(data, params)
      Ji <- .5 * self$p - rowSums(.logfactorial(as.matrix(data$Y))) + as.numeric(
        torch_sum(data$Y * params$Z - params$A + .5 * (params$psi - torch_log(sigma2)) -
                    .5 * (torch_pow(M_res, 2) + S2)/sigma2, dim = 2)
      )
      Ji
    }

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## END OF TORCH METHODS FOR OPTIMIZATION
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ),
  active = list(
    #' @field nb_param number of parameters in the current PLN model
    nb_param   = function() {as.integer(self$p * self$d + 1)},
    #' @field vcov_model character: the model used for the residual covariance
    vcov_model = function() {"spherical"}
  )
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ##  END OF THE CLASS PLNfit_spherical
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
)

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##  CLASS PLNfit_fixedcov  #############################
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#' An R6 Class to represent a PLNfit in a standard, general framework, with fixed (inverse) residual covariance
#'
#' @param responses the matrix of responses (called Y in the model). Will usually be extracted from the corresponding field in PLNfamily-class
#' @param covariates design matrix (called X in the model). Will usually be extracted from the corresponding field in PLNfamily-class
#' @param offsets offset matrix (called O in the model). Will usually be extracted from the corresponding field in PLNfamily-class
#' @param data an optional data frame, list or environment (or object coercible by as.data.frame to a data frame) containing the variables in the model. If not found in data, the variables are taken from environment(formula), typically the environment from which PLN is called.
#' @param weights an optional vector of observation weights to be used in the fitting process.
#' @param nullModel null model used for approximate R2 computations. Defaults to a GLM model with same design matrix but not latent variable.
#' @param formula model formula used for fitting, extracted from the formula in the upper-level call
#' @param control a list for controlling the optimization. See details.
#' @param config part of the \code{control} argument which configures the optimizer
#'
#' @rdname PLNfit_fixedcov
#' @importFrom R6 R6Class
#'
#' @examples
#' \dontrun{
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPLN <- PLN(Abundance ~ 1, data = trichoptera)
#' class(myPLN)
#' print(myPLN)
#' }
PLNfit_fixedcov <- R6Class(
  classname = "PLNfit_fixedcov",
  inherit = PLNfit,
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## PUBLIC MEMBERS ----
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  public  = list(
    #' @description Initialize a [`PLNfit`] model
    initialize = function(responses, covariates, offsets, weights, formula, control) {
      super$initialize(responses, covariates, offsets, weights, formula, control)
      private$setup_optimizer(control$backend, nlopt_optimize_fixed, builtin_optimize_fixed,
                              nlopt_optimize_vestep_full, builtin_optimize_vestep_full)
      private$Omega <- control$Omega
    },
    #' @description Call to the NLopt or TORCH optimizer and update of the relevant fields
    optimize = function(responses, covariates, offsets, weights, config) {
      super$optimize(responses, covariates, offsets, weights, config)
      private$Sigma <- solve(private$Omega)
    }

  ),
  private = list(
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## PRIVATE TORCH METHODS FOR OPTIMIZATION
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    torch_elbo = function(data, params, index=torch_tensor(1:self$n)) {
      S2 <- torch_exp(params$psi[index])
      Z  <- data$O[index] + params$M[index]
      # 0.5 factor: KL term is (1/2)*tr(Omega * Sigma_q); Sigma here is the empirical mean cov
      res <- 0.5 * sum(data$w[index]) * torch_trace(torch_mm(private$torch_Sigma(data, params, index), private$torch_Omega(data, params))) +
        sum(data$w[index,NULL] * (torch_exp(Z + .5 * S2) - data$Y[index] * Z - .5 * params$psi[index]))
      res
    },

    torch_Omega = function(data, params) {
      params$Omega <- torch_tensor(private$Omega, dtype = params$B$dtype, device = params$B$device)
    },

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## END OF TORCH METHODS FOR OPTIMIZATION
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    fixed_params     = function() {list(Omega = private$Omega)},
    resampled_params = "B"
  ),
  active = list(
    #' @field nb_param number of parameters in the current PLN model
    nb_param   = function() {as.integer(self$p * self$d)},
    #' @field vcov_model character: the model used for the residual covariance
    vcov_model = function() {"fixed"}
  )
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ##  END OF THE CLASS PLNfit_fixedcov
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
)

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##  CLASS PLNfit_genpop ############################
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#' An R6 Class to represent a PLNfit with a residual covariance structured by a fixed
#' correlation matrix (e.g. a genetic relationship matrix), motivated by population genetics
#'
#' @description Sigma = sigma2 * (rho * C + (1 - rho) * I_p), where C is a fixed p x p
#' correlation matrix supplied by the user (`control$C`) and (sigma2, rho) are estimated.
#' See `GeneticCovTraits` in `src/covariance_pln.h` for the C++ side.
#'
#' @param responses the matrix of responses (called Y in the model). Will usually be extracted from the corresponding field in PLNfamily-class
#' @param covariates design matrix (called X in the model). Will usually be extracted from the corresponding field in PLNfamily-class
#' @param offsets offset matrix (called O in the model). Will usually be extracted from the corresponding field in PLNfamily-class
#' @param weights an optional vector of observation weights to be used in the fitting process.
#' @param formula model formula used for fitting, extracted from the formula in the upper-level call
#' @param control a list for controlling the optimization, must include a field `C` (the fixed p x p correlation matrix). See details.
#'
#' @rdname PLNfit_genpop
#' @importFrom R6 R6Class
#'
#' @examples
#' \dontrun{
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' p <- ncol(trichoptera$Abundance)
#' C <- 0.5^abs(outer(1:p, 1:p, "-")); diag(C) <- 1
#' myPLN <- PLN(Abundance ~ 1, data = trichoptera, control = PLN_param(covariance = "genpop", C = C))
#' class(myPLN)
#' print(myPLN)
#' }
PLNfit_genpop <- R6Class(
  classname = "PLNfit_genpop",
  inherit = PLNfit,
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## PUBLIC MEMBERS ----
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  public  = list(
    #' @description Initialize a [`PLNfit_genpop`] model
    initialize = function(responses, covariates, offsets, weights, formula, control) {
      super$initialize(responses, covariates, offsets, weights, formula, control)
      stopifnot(!is.null(control$C), nrow(control$C) == ncol(responses), ncol(control$C) == ncol(responses))
      private$C <- as.matrix(control$C)
      private$setup_optimizer(control$backend, nlopt_optimize_genetic, builtin_optimize_genetic,
                              nlopt_optimize_vestep_genetic, builtin_optimize_vestep_genetic)
    }
  ),
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## PRIVATE MEMBERS ----
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  private = list(
    C = NULL, # fixed p x p correlation matrix (e.g. genetic relationship matrix)
    fixed_params = function() {list(C = private$C)},

    ## Omega = Sigma^-1 with Sigma = sigma2 (rho C + (1 - rho) I): derivatives in
    ## eta = (sigma2, rho), dOmega_k = -Omega dSigma_k Omega and
    ## d2Omega_kl = Omega dSigma_k Omega dSigma_l Omega + (k <-> l) - Omega d2Sigma_kl Omega.
    ## A rho on the boundary of [0, 1] is held fixed.
    omega_parametrization = function() {
      gp <- self$gen_par; I <- diag(self$p); Omega <- as.matrix(private$Omega)
      dSigma  <- list(sigma2 = gp$rho * private$C + (1 - gp$rho) * I, rho = gp$sigma2 * (private$C - I))
      d2Sigma <- list(0 * I, private$C - I, private$C - I, 0 * I)       # (sigma2, rho) x (sigma2, rho)
      keep <- if (gp$rho > 1e-6 && gp$rho < 1 - 1e-6) 1:2 else 1
      d2 <- matrix(list(), 2, 2)
      for (k in 1:2) for (l in 1:2) {
        OkO <- Omega %*% dSigma[[k]] %*% Omega; OlO <- Omega %*% dSigma[[l]] %*% Omega
        d2[[k, l]] <- OkO %*% dSigma[[l]] %*% Omega + OlO %*% dSigma[[k]] %*% Omega -
          Omega %*% d2Sigma[[(l - 1) * 2 + k]] %*% Omega
      }
      list(dOmega  = lapply(dSigma[keep], function(D) -Omega %*% D %*% Omega),
           d2Omega = d2[keep, keep, drop = FALSE])
    }
  ),
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## ACTIVE BINDINGS ----
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  active = list(
    #' @field nb_param number of parameters in the current PLN model
    nb_param   = function() {as.integer(self$p * self$d + 2)},
    #' @field vcov_model character: the model used for the residual covariance
    vcov_model = function() {"genpop"},
    #' @field gen_par a list with the two extra parameters of the genpop covariance model:
    #' sigma2 (variance scale) and rho (mixing weight / heritability), decoded from Sigma and C.
    gen_par    = function() {
      Xd <- cbind(as.vector(private$C), as.vector(diag(self$p)))
      cf <- qr.solve(Xd, as.vector(private$Sigma))
      list(sigma2 = cf[1] + cf[2], rho = cf[1] / (cf[1] + cf[2]))
    }
  )
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ##  END OF THE CLASS PLNfit_genpop
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
)
