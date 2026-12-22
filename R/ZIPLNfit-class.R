## Optimizer of the zero-inflation parameters of a ZIPLN fit. Built outside of
## ZIPLNfit$initialize(): a function created there would keep its frame (the data, the
## starting point, the control list and its inception fit) alive with the fit.
## `observed` (n x p, 1 observed, 0 missing, NULL if no count is missing): the missing
## counts are left out of the M step of the zero inflation, their R being Pi.
zipln_zi_optimizer <- function(ziparam, p, d0, backend) {
  ## forced: an unevaluated argument would keep the frame of the caller alive
  force(p); force(d0); force(backend)
  switch(
    ziparam,
    "single" = function(R, observed = NULL, ...) list(Pi = matrix(zi_means(R, observed, "single"), nrow(R), p)              , B0 = matrix(NA, d0, p)),
    "row"    = function(R, observed = NULL, ...) list(Pi = matrix(zi_means(R, observed, "row")   , nrow(R), p)              , B0 = matrix(NA, d0, p)),
    "col"    = function(R, observed = NULL, ...) list(Pi = matrix(zi_means(R, observed, "col")   , nrow(R), p, byrow = TRUE), B0 = matrix(NA, d0, p)),
    "covar"  = function(R, init_B0, X0, config, observed = NULL) {
      # optim_zipln_zipar_covar is always nlopt-based
      if (backend == "builtin") config <- config_default_nlopt
      optim_zipln_zipar_covar(R, init_B0, X0, config, if (is.null(observed)) matrix(0, 0, 0) else observed)
    }
  )
}

## Means of the posterior probabilities R of the zero inflation, overall ("single"), by
## sample ("row") or by species ("col"), over the observed counts. A sample or a species
## without any observed count gets the overall mean.
zi_means <- function(R, observed = NULL, by = c("single", "row", "col")) {
  by <- match.arg(by)
  if (is.null(observed)) return(switch(by, single = mean(R), row = rowMeans(R), col = colMeans(R)))
  RO <- R * observed
  s <- switch(by, single = sum(RO), row = rowSums(RO), col = colSums(RO))
  k <- switch(by, single = sum(observed), row = rowSums(observed), col = colSums(observed))
  ifelse(k > 0, s / pmax(k, 1), sum(RO) / sum(observed))
}

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
## CLASS ZIPLNfit -----
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#' An R6 Class to represent a ZIPLNfit
#'
#' @description The function [ZIPLN()] fits a model which is an instance of an object with class [`ZIPLNfit`].
#'
#' This class comes with a set of R6 methods, some of which are useful for the end-user and exported as S3 methods.
#' See the documentation for [coef()], [sigma()], [predict()].
#'
#' Fields are accessed via active binding and cannot be changed by the user.
#'
#' @param data a named list used internally to carry the data matrices
#' @param control a list for controlling the optimization. See details.
#'
#' @inherit ZIPLN details
#'
#' @importFrom R6 R6Class
#'
#' @examples
#' \dontrun{
#' # See other examples in function ZIPLN
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPLN <- ZIPLN(Abundance ~ 1, data = trichoptera)
#' class(myPLN)
#' print(myPLN)
#' }
#'
ZIPLNfit <- R6Class(
  classname = "ZIPLNfit",
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## PUBLIC MEMBERS
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  public = list(
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## Creation functions ----------------
    #' @description
    #' Update a [`ZIPLNfit`] object
    #' @param B     matrix of regression parameters in the Poisson lognormal component
    #' @param B0    matrix of regression parameters in the zero inflated component
    #' @param Pi    Zero inflated probability parameter (either scalar, row-vector, col-vector or matrix)
    #' @param Omega precision matrix of the latent variables
    #' @param Sigma covariance matrix of the latent variables
    #' @param M     matrix of mean vectors for the variational approximation
    #' @param S2    matrix of variance parameters for the variational approximation
    #' @param R     matrix of probabilities for the variational approximation
    #' @param Ji    vector of variational lower bounds of the log-likelihoods (one value per sample)
    #' @param Z     matrix of latent vectors (includes covariates and offset effects)
    #' @param A     matrix of fitted values
    #' @param monitoring a list with optimization monitoring quantities
    #' @return Update the current [`ZIPLNfit`] object
    update = function(B=NA, B0=NA, Pi=NA, Omega=NA, Sigma=NA, M=NA, S2=NA, R=NA, Ji=NA, Z=NA, A=NA, monitoring=NA) {
      if (!anyNA(B))          private$B          <- B
      if (!anyNA(B0))         private$B0         <- B0
      if (!anyNA(Pi))         private$Pi         <- Pi
      if (!anyNA(Omega))      private$Omega      <- Omega
      if (!anyNA(Sigma))      private$Sigma      <- Sigma
      if (!anyNA(M))          private$M          <- M
      if (!identical(S2, NA)) private$S2         <- S2
      if (!anyNA(R))          private$R          <- R
      if (!anyNA(Z))          private$Z          <- Z
      if (!anyNA(A))          private$A          <- A
      if (!anyNA(Ji))         private$Ji         <- Ji
      if (!anyNA(monitoring)) private$monitoring <- monitoring
    },

    #' @description Initialize a [`ZIPLNfit`] model
    #' @importFrom stats glm.fit fitted coef
    initialize = function(data, control) {
      ## problem dimensions
      n <- nrow(data$Y); p <- ncol(data$Y); d0 <- ncol(data$X0)

      ## save the formula call as specified by the user
      private$formula <- data$formula
      private$X       <- data$X
      private$X0      <- data$X0
      ## initialize the covariance model
      private$covariance <- control$covariance
      private$ziparam    <- control$ziparam
      if (isZIPLNfit(control$inception)) {
        private$R  <- control$inception$var_par$R
        private$M  <- control$inception$var_par$M
        private$S2 <- control$inception$var_par$S2
        private$B  <- control$inception$model_par$B
        private$B0 <- control$inception$model_par$B0
      } else {
        method <- if (isTRUE(control$init %in% c("lm", "positive"))) control$init else "lm"
        sp <- compute_ZIPLN_starting_point(data$Y, data$X, data$X0, data$O, data$w, method = method)
        private$B  <- sp$B
        private$B0 <- sp$B0
        private$M  <- sp$M
        private$S2 <- sp$S2
        private$R  <- sp$R
      }
      private$observed <- observed_mask(data$Y)
      private$Pi <- switch(control$ziparam,
                           "single" = matrix(zi_means(private$R, private$observed, "single"), n, p)              ,
                           "row"    = matrix(zi_means(private$R, private$observed, "row")   , n, p)              ,
                           "col"    = matrix(zi_means(private$R, private$observed, "col")   , n, p, byrow = TRUE),
                           "covar"  = private$R)
      private$zeros <- 1 * (!is.na(data$Y) & data$Y == 0)

      ## Link to functions performing the optimization
      private$optimizer$B     <- optim_zipln_B_dense
      private$optimizer$zi    <- zipln_zi_optimizer(control$ziparam, p, d0, control$backend)
      private$optimizer$Omega <- optim_zipln_Omega_full
      private$setup_MS_optimizer(control$backend, "full")

    },

    #' @description Call to the Cpp optimizer and update of the relevant fields
    #' @param control a list for controlling the optimization. See details.
    optimize = function(data, control) {
      nrm    <- normalize_covariates(data$X)
      data$X <- nrm$X_sc
      ## ZIPLN has no observation weights: unit ones for the C++ VE step; the constants
      ## of Y are computed once for all the iterations
      consts  <- pln_constants(data$Y)
      ve_data <- list(Y = data$Y, X = data$X, O = data$O, w = rep(1, nrow(data$Y)), lgamma_Y1 = consts$lgamma_Y1)
      ## maxit_ve caps the Newton iterations of the builtin VE step
      ve_config <- control
      if (control$backend == "builtin" && !is.null(control$maxit_ve))
        ve_config$maxeval <- as.integer(control$maxit_ve)

      parameters <-
        list(Omega = NA, B0 = private$B0, B = sweep(private$B, 1, nrm$scales, "*"),
             Pi = private$Pi, M = private$M, S2 = private$S2, R = private$R)

      ## One outer iteration (M step, then VE step joint in (M, S2, R)) from the
      ## variational parameters M, S2, R and the ZI regression parameters B0
      step <- function(parameters) {
        ### M Step
        # PLN part: B = P_X M is optimal whatever Omega, which is then computed with it
        new_B <- private$optimizer$B(M = parameters$M, X = data$X)
        new_Omega <- private$optimizer_fn("Omega")(
          M = parameters$M, X = data$X, B = new_B, S2 = parameters$S2
        )
        # ZI part
        optim_new_zipar <- private$optimizer$zi(
          R = parameters$R, init_B0 = parameters$B0, X0 = data$X0, config = control,
          observed = private$observed
        )
        new_B0 <- optim_new_zipar$B0
        new_Pi <- optim_new_zipar$Pi

        ### VE Step, joint in (M, S2, R)
        MS_out <- do.call(private$optimizer$MS, list(
          data   = ve_data,
          params = list(M = parameters$M, S2 = parameters$S2, Pi = new_Pi, B = new_B, Omega = new_Omega),
          config = ve_config
        ))
        new_M  <- MS_out$M
        new_S2 <- MS_out$S2
        new_R  <- MS_out$R
        ## latent floor, if any (sparse fits only)
        projected <- private$project_floor(new_M, new_S2, new_R, new_Pi, new_Omega, data)
        if (!is.null(projected)) {
          new_M <- projected$M; new_S2 <- projected$S2; new_R <- projected$R
        }
        ## the builtin VE step profiles B = P_X M: the objective is evaluated at this B
        if (control$backend == "builtin")
          new_B <- private$optimizer$B(M = new_M, X = data$X)

        vloglik <- zipln_vloglik(
          data$Y, data$X, data$O, new_Pi, new_Omega, new_B, new_R, new_M, new_S2, consts$logfact_Y
        )
        list(
          parameters = list(Omega = new_Omega, B = new_B, B0 = new_B0, Pi = new_Pi,
                            R = new_R, M = new_M, S2 = new_S2),
          vloglik    = vloglik,
          objective  = -sum(vloglik) + private$objective_penalty(new_Omega, nrow(data$Y))
        )
      }

      ## SQUAREM acceleration of the outer loop (see squarem_cycle())
      accelerate <- isTRUE(control$accelerate) && private$accelerable
      squarem_state <- if (accelerate) squarem_zipln_state(!is.na(data$Y) & data$Y == 0, !anyNA(parameters$B0))
      step_max <- 1

      nb_iter <- 0L  # outer iterations, i.e. VE steps
      criterion   <- numeric(0)
      convergence <- numeric(0)
      new_floor   <- logical(0)  # a new species bounded by the floor (sparse fits)

      vloglik <- -Inf; objective <- Inf
      nb_increase <- 0L
      best <- list(parameters = parameters, objective = Inf, vloglik = vloglik)
      repeat {
        if (control$maxit_out >= 0 && nb_iter >= control$maxit_out) {
          stop_reason <- "maximum number of iterations reached"
          break
        }

        if (accelerate && nb_iter > 0) {
          cycle <- squarem_cycle(step, parameters, objective, squarem_state, step_max)
          new <- cycle$new; step_max <- cycle$step_max
          nb_iter <- nb_iter + cycle$evaluations
        } else {
          new <- step(parameters)
          nb_iter <- nb_iter + 1L
        }
        new_parameters <- new$parameters
        vloglik        <- new$vloglik
        new_objective  <- new$objective
        criterion   <- c(criterion, new_objective)
        convergence <- c(convergence, abs(new_objective - objective)/abs(new_objective))

        ## A non-finite objective ends the optimization, on the best iterate so far
        if (!is.finite(new_objective)) {
          if (!is.finite(best$objective))
            stop("The objective is not finite at the first iteration of the optimization.",
                 call. = FALSE)
          stop_reason <- "non-finite objective"
          criterion   <- utils::head(criterion, -1)
          convergence <- utils::head(convergence, -1)
          warning("The optimization stopped at iteration ", nb_iter,
                  ": the objective is not finite. The fit is the best iterate so far.",
                  call. = FALSE)
          break
        }

        ## An increase of the objective is counted, not taken as convergence, and
        ## the best iterate is returned. When the objective cannot be compared with
        ## the previous ones (see ZIPLNfit_sparse), the current iterate is kept.
        comparable <- private$objective_is_comparable()
        new_floor  <- c(new_floor, !comparable)
        delta <- objective - new_objective
        objective_converged <-
          abs(delta) <= control$ftol_out |
          abs(delta)/abs(new_objective) <= control$ftol_out
        if (comparable && delta < 0 && !objective_converged) nb_increase <- nb_increase + 1L
        if (!comparable || new_objective < best$objective)
          best <- list(parameters = new_parameters, objective = new_objective, vloglik = vloglik)

        parameters_converged <- parameter_list_converged(
          parameters, new_parameters,
          xtol_abs = control$xtol_abs, xtol_rel = control$xtol_rel
        )

        parameters <- new_parameters
        objective  <- new_objective

        if (parameters_converged | objective_converged) {
          stop_reason <- "converged"
          break
        }

        ## competing with a fit from another starting point (see fit_ZIPLN_multistart()):
        ## the budget left is counted in iterations of the trajectory (cycles if accelerated)
        if (!is.null(control$objective_to_beat) && comparable) {
          budget <- length(criterion) +
            max(control$maxit_out - nb_iter, 0) * length(criterion) / nb_iter
          if (cannot_beat(criterion, control$objective_to_beat, budget)) {
            stop_reason <- "abandoned"
            break
          }
        }
      }
      parameters <- best$parameters
      vloglik    <- best$vloglik

      self$update(
        B      = sweep(parameters$B, 1, nrm$scales, "/"),
        B0     = parameters$B0,
        Pi     = parameters$Pi,
        Omega  = parameters$Omega,
        Sigma =  tryCatch(Matrix::solve(symmpart(parameters$Omega)), error = function(e)
          stop("The estimated precision matrix is not invertible: ", conditionMessage(e), call. = FALSE)),
        M      = parameters$M,
        S2     = parameters$S2,
        R      = parameters$R,
        Z      = data$O + parameters$M,
        A      = exp(data$O + parameters$M + .5 * parameters$S2),
        Ji     = vloglik,
        monitoring = list(
          iterations  = nb_iter,
          message     = stop_reason,
          objective   = criterion,
          convergence = convergence,
          objective_increases = nb_increase,
          new_floor   = new_floor,
          converged   = stop_reason == "converged")
      )

      ### TODO: Should be in post-treatment
      colnames_Y <- colnames(data$Y)
      if (is.null(colnames_Y)) colnames_Y <- paste0("Y", 1:self$p)
      colnames(private$B0) <- colnames(private$B) <- colnames_Y
      rownames(private$B)  <- colnames(data$X)
      rownames(private$B0) <- colnames(data$X0)
      rownames(private$Omega)  <- colnames(private$Omega) <- colnames(private$Pi) <- colnames_Y
      dimnames(private$Sigma)  <- dimnames(private$Omega)
      rownames(private$M) <- rownames(private$S2) <- rownames(private$R) <- rownames(private$Pi) <- rownames(data$Y)

    },

    #' @description Result of one call to the VE step of the optimization procedure: optimal variational parameters (M, S2, R) and corresponding log likelihood values for fixed model parameters (Sigma, B, B0). Intended to position new data in the latent space.
    #' @param B Optional fixed value of the regression parameters in the PLN component
    #' @param B0 Optional fixed value of the regression parameters in the ZI component
    #' @param Omega inverse variance-covariance matrix of the latent variables
    #' @return A list with three components:
    #'  * the matrix `M` of variational means,
    #'  * the matrix `S2` of variational variances
    #'  * the matrix `R` of variational ZI probabilities
    #'  * the vector `Ji` of (variational) log-likelihood of each new observation
    #'  * a list `monitoring` with information about convergence status
    optimize_vestep = function(data,
                               B = self$model_par$B,
                               B0 = self$model_par$B0,
                               Omega = self$model_par$Omega,
                               control = ZIPLN_param(backend = "nlopt")$config_optim) {
      n <- nrow(data$Y)
      observed <- observed_mask(data$Y)
      consts  <- pln_constants(data$Y)
      ve_data <- list(Y = data$Y, X = data$X, O = data$O, w = rep(1, n), lgamma_Y1 = consts$lgamma_Y1)
      ve_config <- control
      if (control$backend == "builtin" && !is.null(control$maxit_ve))
        ve_config$maxeval <- as.integer(control$maxit_ve)

      parameters <-
        list(M = data$X %*% B, S2 = matrix(.01, n, self$p), R = matrix(0, n, self$p))
      ## the zero inflation of the model, except with one probability per sample ("row"),
      ## a parameter of the new samples estimated in the loop, from the mean of the model
      Pi <- private$zi_prob(n, data$X0, B0)
      zero <- !is.na(data$Y) & data$Y == 0
      parameters$R[zero] <- Pi[zero]

      nb_iter <- 0
      criterion   <- numeric(control$maxit_out)
      convergence <- numeric(control$maxit_out)

      vloglik <- -Inf; objective <- Inf

      repeat {

        if (control$maxit_out >= 0 && nb_iter >= control$maxit_out) {
          stop_reason <- "maximum number of iterations reached"
          criterion   <- criterion[seq_len(nb_iter)]
          convergence <- convergence[seq_len(nb_iter)]
          break
        }

        if (nb_iter > 0 && private$ziparam == "row")
          Pi <- private$optimizer$zi(R = parameters$R, observed = observed)$Pi

        # VE Step, joint in (M, S2, R)
        MS_out <- do.call(private$optimizer$MS, list(
          data   = ve_data,
          params = list(M = parameters$M, S2 = parameters$S2, Pi = Pi, B = B, Omega = Omega),
          config = ve_config
        ))
        new_M  <- MS_out$M
        new_S2 <- MS_out$S2
        new_R  <- MS_out$R
        new_parameters <- list(R = new_R, M = new_M, S2 = new_S2)
        nb_iter <- nb_iter + 1

        vloglik <- zipln_vloglik(
          data$Y, data$X, data$O, Pi, Omega, B, new_R, new_M, new_S2, consts$logfact_Y
        )

        criterion[nb_iter] <- new_objective <- -sum(vloglik)
        convergence[nb_iter]  <- abs(new_objective - objective)/abs(new_objective)
        if (!is.finite(new_objective))
          stop("The objective of the VE step is not finite at iteration ", nb_iter, ".", call. = FALSE)

        objective_converged <-
          abs(objective - new_objective) <= control$ftol_out |
          abs(objective - new_objective)/abs(new_objective) <= control$ftol_out

        parameters_converged <- parameter_list_converged(
          parameters, new_parameters,
          xtol_abs = control$xtol_abs, xtol_rel = control$xtol_rel
        )

        parameters <- new_parameters
        objective <- new_objective

        if (parameters_converged | objective_converged) {
          stop_reason <- "converged"
          criterion   <- criterion[seq_len(nb_iter)]
          convergence <- convergence[seq_len(nb_iter)]
          break
        }

      }

      list(
        M      = parameters$M,
        S2     = parameters$S2,
        S      = sqrt(parameters$S2),
        R      = parameters$R,
        Ji     = vloglik,
        monitoring = list(
          iterations  = nb_iter,
          message     = stop_reason,
          objective   = criterion,
          convergence = convergence)
      )
    },

    #' @description Predict position, scores or observations of new data. See [predict.ZIPLNfit()] for the S3 method and additional details
    #' @param newdata A data frame in which to look for variables with which to predict. If omitted, the fitted values are used.
    #' @param responses Optional data frame containing the count of the observed variables (matching the names of the provided as data in the PLN function), assuming the interest in in testing the model.
    #' @param type Scale used for the prediction. Either `"link"` (default, predicted positions in the latent space), `"response"` (predicted average counts, accounting for zero-inflation) or `"deflated"` (predicted average counts, not accounting for zero-inflation and using only the PLN part of the model).
    #' @param level Optional integer value the level to be used in obtaining the predictions. Level zero corresponds to the population predictions (default if `responses` is not provided) while level one (default) corresponds to predictions after evaluating the variational parameters for the new data. The zero inflation of the new samples is that of the model; with one probability per sample (`zi = "row"`), it is estimated from their counts at level one, and is the mean probability of the model at level zero.
    #' @param envir Environment in which the prediction is evaluated
    #'
    #' @return A matrix with predictions scores or counts.
    predict = function(newdata, responses = NULL, type = c("link", "response", "deflated"), level = 1, envir = parent.frame()) {

      ## Ignore everything if newdata is not provided
      if (missing(newdata)) {
        return(self$fitted)
      }

      n_new <- nrow(newdata)
      ## Set level to 0 (to bypass VE step) if responses are not provided
      if (is.null(responses)) {
        level <- 0
      }

      terms <- .extract_terms_zi(as.formula(private$formula))

      ## Extract the model matrices from the new data set with initial formula, without
      ## its response: the responses are given apart, and their missing values (NA) would
      ## drop rows of the model frame
      # PLN part
      pln_formula <- update(as.formula(terms$PLN), NULL ~ .)
      X <- model.matrix(pln_formula, newdata, xlev = attr(private$formula, "xlevels")$PLN)

      # ZI part
      if (!is.null(terms$ZI)) {
        zi_formula <- update(as.formula(terms$ZI), NULL ~ .)
        X0 <- model.matrix(zi_formula, newdata, xlev = attr(private$formula, "xlevels")$ZI)
      } else {
        X0 <- matrix(NA,0,0)
      }

      O <- model.offset(model.frame(pln_formula, newdata))
      if (is.null(O)) O <- 0
      O <- matrix(O, n_new, self$p)

      ## Optimize M and S if responses are provided,
      if (level == 1) {
        VE <- self$optimize_vestep(
          data = list(
            Y = as.matrix(responses), X = X, X0 = X0, O = O, w = rep(1, n_new)
          ),
          B          = private$B,
          B0         = private$B0,
          Omega      = private$Omega
        )
        R <- VE$R
        M <- VE$M
        S2 <- VE$S2
      } else {
        # otherwise set R to Pi, M to XB and S2 to diag(Sigma)
        R <- private$zi_prob(n_new, X0)
        M <- X %*% private$B
        S2 <- matrix(diag(private$Sigma), nrow = n_new, ncol = self$p, byrow = TRUE)
      }

      ## mean latent positions in the parameter space (covariates/offset only)
      EZ <- O + M
      rownames(EZ) <- rownames(newdata)
      colnames(EZ) <- colnames(private$Sigma)

      type <- match.arg(type)
      results <- switch(
        type,
        link     = EZ,
        response = (1 - R) * exp(EZ + .5 * S2),
        deflated = exp(EZ + .5 * S2),
      )
      attr(results, "type") <- type
      results
    },

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## Print functions -----------------------
    #' @description User friendly print method
    #' @param model First line of the print output
    show = function(model = paste("A multivariate Zero Inflated Poisson Lognormal fit with", self$vcov_model, "covariance model.\n")) {
      cat(model)
      cat("================================================================================\n")
      print(as.data.frame(round(self$criteria, digits = 3), row.names = ""))
      cat("================================================================================\n")
      cat("* Useful fields\n")
      cat("    $model_par, $var_par, $optim_par, $nb_param\n")
      cat("    $loglik, $BIC, $ICL, $loglik_vec, $criteria\n")
      cat("* Useful S3 methods\n")
      cat("    print(), coef(), sigma(), fitted()\n")
    },

    #' @description User friendly print method
    print = function() { self$show() }

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## Other functions ----------------
  ),

  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## PRIVATE MEMBERS ----
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  private = list(
    formula    = NA, # the formula call for the model as specified by the user
    X          = NA, # design matrix for the PLN component
    X0         = NA, # design matrix for the ZI component
    B          = NA, # the model parameters for the covariate effects (PLN part)
    B0         = NA, # the model parameters for the covariate effects (ZI part)
    Pi         = NA, # the probability parameters for the ZI part
    Omega      = NA, # the precision matrix
    Sigma      = NA, # the covariance matrix
    S2         = NA, # the variational parameters for the variance
    M          = NA, # the variational parameters for the means
    Z          = NA, # the matrix of latent variable
    P          = NA, # the matrix of latent variable without covariates effect
    zeros      = NA, # an indicator of the (observed) zeros
    observed   = NULL, # 1 for the observed counts, 0 for the missing ones; NULL if none is missing
    A          = NA, # the matrix of expected counts
    R          = NA, # probabilities for being observed
    Ji         = NA, # element-wise approximated loglikelihood
    covariance = NA, # a string describing the covariance model
    ziparam    = NA, # a string describing the ZI model (single, col, row, covar)
    optimizer  = list(), # list of links to the functions doing the optimization
    ## zero-inflation probabilities of n new samples under the model, the design X0 of their
    ## zero-inflation part given ("covar"); with one probability per sample ("row"), the mean one
    zi_prob = function(n, X0, B0 = private$B0) {
      switch(private$ziparam,
             "single" = matrix(private$Pi[1, 1], n, self$p),
             "row"    = matrix(mean(private$Pi), n, self$p),
             "col"    = matrix(private$Pi[1, ], n, self$p, byrow = TRUE),
             "covar"  = plogis(X0 %*% B0))
    },
    monitoring = list(), # list with optimization monitoring quantities

    ## Set optimizer$MS to the C++ VE step of the backend and covariance structure
    setup_MS_optimizer = function(backend, suffix) {
      private$optimizer$MS <- zipln_MS_fn(backend, suffix)
    },

    ## The function of the optimizer `which`: a method of the object is stored by its name, as a
    ## function stored in a field keeps the environment of the original object after a clone
    optimizer_fn = function(which) {
      fn <- private$optimizer[[which]]
      if (is.character(fn)) private[[fn]] else fn
    },

    ## Penalty added to the negative ELBO in the objective minimized by optimize():
    ## none here, the l1 penalty of the graphical Lasso for ZIPLNfit_sparse
    objective_penalty = function(Omega, n) {0},

    ## Projection of a VE step on the latent floor: none here, see ZIPLNfit_sparse
    project_floor = function(M, S2, R, Pi, Omega, data) {NULL},

    ## Can the objective of an iterate be compared with the previous ones?
    objective_is_comparable = function() {TRUE},

    ## Can the outer loop be accelerated by SQUAREM? Not for ZIPLNfit_sparse
    accelerable = TRUE
  ),
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ##  ACTIVE BINDINGS ----
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  active = list(
    #' @field n number of samples/sites
    n = function() {nrow(private$M)},
    #' @field q number of dimensions of the latent space
    q = function() {ncol(private$M)},
    #' @field p number of variables/species
    p = function() {ncol(private$B)},
    #' @field d number of covariates in the PLN part
    d = function() {nrow(private$B)},
    #' @field d0 number of covariates in the ZI part
    d0 = function() {nrow(private$B0)},
    #' @field nb_param_zi number of parameters in the ZI part of the model
    nb_param_zi   = function() {
      as.integer(switch(private$ziparam,
                        "single" = 1L,
                        "row"    = self$n,
                        "col"    =  self$p,
                        "covar"  =  self$p * self$d0))
    },
    #' @field nb_param_pln number of parameters in the PLN part of the model
    nb_param_pln   = function() {
      as.integer(self$p * self$d + self$p * (self$p + 1L) / 2L)
    },
    #' @field nb_param number of parameters in the ZIPLN model
    nb_param   = function() {
      self$nb_param_zi + self$nb_param_pln
    },
    #' @field model_par a list with the matrices of parameters found in the model (B, Sigma, plus some others depending on the variant)
    model_par  = function() {list(B = private$B, B0 = private$B0, Pi = private$Pi, Omega = private$Omega, Sigma = private$Sigma)},
    #' @field var_par a list with two matrices, M and S2, which are the estimated parameters in the variational approximation
    var_par    = function() {list(M = private$M, S2 = private$S2, S = sqrt(private$S2), R = private$R)},
    #' @field optim_par a list with parameters useful for monitoring the optimization
    optim_par   = function() {private$monitoring},
    #' @field degenerate_species names of the species whose latent variance is above 100, see the field of the same name in [`PLNfit`]
    degenerate_species = function() {degenerate_species(private$Sigma)},
    #' @field latent a matrix: values of the latent vector (Z in the model)
    latent  = function() {private$Z},
    #' @field latent_pos a matrix: values of the latent position vector (Z) without covariates effects or offset
    latent_pos  = function() {private$M - private$X %*% private$B},
    #' @field fitted a matrix: fitted values of the observations (A in the model)
    fitted     = function() {(1 - private$R) * private$A},
    #' @field vcov_model character: the model used for the covariance (either "spherical", "diagonal", "full" or "sparse")
    vcov_model  = function() {private$covariance},
    #' @field zi_model character: the model used for the zero inflation (either "single", "row", "col" or "covar")
    zi_model  = function() {private$ziparam},
    #' @field loglik (weighted) variational lower bound of the loglikelihood
    loglik      = function() {sum(private$Ji) },
    #' @field loglik_vec element-wise variational lower bound of the loglikelihood
    loglik_vec  = function() {private$Ji},
    #' @field AIC variational lower bound of the AIC
    AIC         = function() {self$loglik - self$nb_param},
    #' @field BIC variational lower bound of the BIC
    BIC         = function() {self$loglik - .5 * log(self$n) * self$nb_param},
    #' @field entropy Entropy of the variational distribution
    entropy     = function() {self$entropy_ZI + self$entropy_PLN},
    #' @field entropy_ZI Entropy of the variational distribution
    entropy_ZI  = function() {
      ## the zero inflation of a missing count is not classified (its R is Pi): left out
      if (is.null(private$observed)) return(-sum(.xlogx(1 - private$R)) - sum(.xlogx(private$R)))
      -sum(private$observed * (.xlogx(1 - private$R) + .xlogx(private$R)))
    },
    #' @field entropy_PLN Entropy of the Gaussian variational distribution in the PLN component
    entropy_PLN = function() {.5 * (self$n * self$p * log(2*pi*exp(1)) + sum(log(private$S2)))},
    #' @field ICL variational lower bound of the ICL
    ICL         = function() {self$BIC - self$entropy},
    #' @field criteria a vector with loglik, BIC, ICL and number of parameters
    criteria    = function() {data.frame(
        nb_param = self$nb_param, loglik = self$loglik,
        BIC = self$BIC, AIC = self$AIC, ICL = self$ICL
      )
    }
  )

  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ##  END OF THE CLASS ZIPLNfit
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

)

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##  CLASS ZIPLNfit_diagonal ############################
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#' An R6 Class to represent a ZIPLNfit in a standard, general framework, with diagonal residual covariance
#'
#' @param data a named list used internally to carry the data matrices
#' @param control a list for controlling the optimization. See details.
#'
#' @importFrom R6 R6Class
#'
#' @examples
#' \dontrun{
#' # See other examples in function ZIPLN
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPLN <- ZIPLN(Abundance ~ 1, data = trichoptera, control = ZIPLN_param(covariance = "diagonal"))
#' class(myPLN)
#' print(myPLN)
#' }
ZIPLNfit_diagonal <- R6Class(
  classname = "ZIPLNfit_diagonal",
  inherit = ZIPLNfit,
  public  = list(
    #' @description Initialize a [`ZIPLNfit_diagonal`] model
    initialize = function(data, control) {
      super$initialize(data, control)
      private$optimizer$Omega <- optim_zipln_Omega_diagonal
      private$setup_MS_optimizer(control$backend, "diagonal")
    }
  ),
  active = list(
    #' @field nb_param_pln number of parameters in the PLN part of the current model
    nb_param_pln   = function() {
      as.integer(self$p * self$d + self$p)
    },
    #' @field vcov_model character: the model used for the residual covariance
    vcov_model = function() {"diagonal"}
  )
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ##  END OF THE CLASS ZIPLNfit_diagonal
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
)

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##  CLASS ZIPLNfit_spherical  ##########################
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#' An R6 Class to represent a ZIPLNfit in a standard, general framework, with spherical residual covariance
#'
#' @param data a named list used internally to carry the data matrices
#' @param control a list for controlling the optimization. See details.
#'
#' @importFrom R6 R6Class
#'
#' @examples
#' \dontrun{
#' # See other examples in function ZIPLN
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPLN <- ZIPLN(Abundance ~ 1, data = trichoptera, control = ZIPLN_param(covariance = "spherical"))
#' class(myPLN)
#' print(myPLN)
#' }
ZIPLNfit_spherical <- R6Class(
  classname = "ZIPLNfit_spherical",
  inherit = ZIPLNfit,
  public  = list(
    #' @description Initialize a [`ZIPLNfit_spherical`] model
    initialize = function(data, control) {
      super$initialize(data, control)
      private$optimizer$Omega <- optim_zipln_Omega_spherical
      private$setup_MS_optimizer(control$backend, "spherical")
    }
  ),
  active = list(
    #' @field nb_param_pln number of parameters in the PLN part of the current model
    nb_param_pln   = function() {
      as.integer(self$p * self$d + 1L)
    },
    #' @field vcov_model character: the model used for the residual covariance
    vcov_model = function() {"spherical"}
  )
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ##  END OF THE CLASS PLNfit_spherical
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
)

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##  CLASS ZIPLNfit_fixed  #############################
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#' An R6 Class to represent a ZIPLNfit in a standard, general framework, with fixed (inverse) residual covariance
#'
#' @param data a named list used internally to carry the data matrices
#' @param control a list for controlling the optimization. See details.
#'
#' @importFrom R6 R6Class
#'
#' @examples
#' \dontrun{
#' # See other examples in function ZIPLN
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPLN <- ZIPLN(Abundance ~ 1, data = trichoptera,
#'     control = ZIPLN_param(Omega = diag(ncol(trichoptera$Abundance))))
#' class(myPLN)
#' print(myPLN)
#' }
ZIPLNfit_fixed <- R6Class(
  classname = "ZIPLNfit_fixed",
  inherit = ZIPLNfit,
  private = list(
    fixed_Omega = function(M, X, B, S2) {private$Omega}
  ),
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## PUBLIC MEMBERS
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  public  = list(
    #' @description Initialize a [`ZIPLNfit_fixed`] model
    initialize = function(data, control) {
      super$initialize(data, control)
      private$Omega <- control$Omega
      private$optimizer$Omega <- "fixed_Omega"
      private$setup_MS_optimizer(control$backend, "fixed")
    }
  ),
  active = list(
    #' @field nb_param_pln number of parameters in the PLN part of the current model
    nb_param_pln   = function() {
      as.integer(self$p * self$d + 0L)
    },
    #' @field vcov_model character: the model used for the residual covariance
    vcov_model = function() {"fixed"}
  )
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ##  END OF THE CLASS ZIPLNfit_fixed
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
)

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##  CLASS ZIPLNfit_sparse  #############################
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

#' An R6 Class to represent a ZIPLNfit in a standard, general framework, with sparse inverse residual covariance
#'
#' @param data a named list used internally to carry the data matrices
#' @param control a list for controlling the optimization. See details.
#'
#' @importFrom R6 R6Class
#'
#' @examples
#' \dontrun{
#' # See other examples in function ZIPLN
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPLN <- ZIPLN(Abundance ~ 1, data = trichoptera, control=  ZIPLN_param(penalty = 1))
#' class(myPLN)
#' print(myPLN)
#' plot(myPLN)
#' }
ZIPLNfit_sparse <- R6Class(
  classname = "ZIPLNfit_sparse",
  inherit = ZIPLNfit,

  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## PRIVATE MEMBERS ----
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  private = list(
    lambda = NA, # the sparsity tuning parameter
    rho    = NA, # the p x p penalty weight
    glasso_status    = "converged", # how the last graphical Lasso call ended
    scale      = "covariance", # the scale of the penalty: "covariance" or "correlation"
    rho_glasso = NULL, # the penalty matrix of the graphical Lasso, set at the first M step of the fit
    scale_min  = NULL, # lower bound on the scale of the penalty (scale_ratchet, see Networkfamily$optimize)
    pen_scale  = NULL, # scale of the correlation-scale penalty
    glasso_nonconv   = 0L,   # number of non-converged graphical Lasso calls
    glasso_indef     = 0L,   # number of graphical Lasso calls with an indefinite wi
    gamma_ebic       = 0.5,  # the tuning parameter of the EBIC
    ## l1 penalty of the graphical Lasso, on the scale of the ELBO (hence n/2)
    objective_penalty = function(Omega, n) {
      .5 * n * sum(abs(private$rho_glasso * Omega))
    },
    ## M step of Omega: graphical Lasso on the residual covariance
    glasso_Omega = function(M, X, B, S2) {
      S <- crossprod(M - X %*% B)/self$n + diag(colMeans(S2), self$p, self$p)
      ## penalty on the scale of the starting point (bounded below with scale_ratchet,
      ## see Networkfamily$optimize), fixed along the fit (#203)
      if (is.null(private$rho_glasso)) {
        private$rho_glasso <- glasso_penalty(private$lambda, private$rho, S, private$scale, private$scale_min)
        if (identical(private$scale, "correlation")) private$pen_scale <- penalty_scale_of(S, private$scale_min)
      }
      out <- graphical_lasso(S, rho = private$rho_glasso)
      private$glasso_status <- out$status
      if (!out$converged) private$glasso_nonconv <- private$glasso_nonconv + 1L
      if (isTRUE(out$shift > 0)) private$glasso_indef <- private$glasso_indef + 1L
      out$wi
    },
    floor   = NULL, # lower bound on exp(O + M) for the degenerate species, if any
    floored = NULL, # species bounded by the floor so far (logical)
    newly_floored = FALSE, # did the last projection bound a new species?
    ## Not when a species has just been floored, the previous iterates no longer being
    ## feasible (the penalty is fixed along the fit, on the scale of its starting point)
    objective_is_comparable = function() {
      !private$newly_floored
    },
    ## Not accelerated: with the penalty fixed along the fit, SQUAREM works (better bounds on
    ## real data), but in simulations with a known network it recovers the same networks
    ## for 20 to 45 % more time (December 2026)
    accelerable = FALSE,
    n_floor = 0L,   # cells at the floor in the last iteration
    ## As in PLNnetworkfit, the floor applies to a species once its latent
    ## variance has exceeded the threshold of the degenerate species. On the
    ## cells set to the bound, S2 is set to its optimum given M and R, then R to
    ## its optimum given the expected count (as zipln_update_R in src/covariance_zipln.h).
    ## Returns NULL when nothing changes.
    project_floor = function(M, S2, R, Pi, Omega, data) {
      private$newly_floored <- FALSE
      if (is.null(private$floor)) return(NULL)
      residuals <- M - data$X %*% private$optimizer$B(M = M, X = data$X)
      degenerate <- colMeans(residuals^2) + colMeans(S2) > latent_variance_threshold()
      private$newly_floored <- any(degenerate & !private$floored)
      private$floored <- private$floored | degenerate
      private$n_floor <- 0L
      if (!any(private$floored)) return(NULL)
      bound <- log(private$floor) - data$O
      bound[, !private$floored] <- -Inf
      clipped <- M < bound
      if (!any(clipped)) return(NULL)
      private$n_floor <- sum(clipped)
      M[clipped] <- bound[clipped]
      Z <- (data$O + M)[clipped]
      omega <- diag(as.matrix(Omega))[col(M)[clipped]]
      ## a missing count has no Poisson term (weight 0) and R = Pi
      y <- data$Y[clipped]; observed <- !is.na(y)
      S2[clipped] <- optimal_variational_variance(Z, omega, (1 - R[clipped]) * observed)
      A <- exp(Z + .5 * S2[clipped])
      R[clipped] <- ifelse(observed, stats::plogis(A + stats::qlogis(Pi[clipped])) * (y %in% 0), Pi[clipped])
      list(M = M, S2 = S2, R = R)
    }
  ),

  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## PUBLIC MEMBERS
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  public  = list(
    #' @description Initialize a [`ZIPLNfit_fixed`] model
    initialize = function(data, control) {
      super$initialize(data, control)
      private$lambda <- control$penalty
      private$rho    <- check_penalty_weights(control$penalty_weights, self$p, control$penalize_diagonal)
      if (!is.null(control$penalty_scale)) private$scale <- control$penalty_scale
      private$floor <- control$latent_floor
      private$optimizer$Omega <- "glasso_Omega"
    },

    #' @description Call to the optimizer and update of the relevant fields.
    #' Reports non-convergence of the graphical Lasso on top of [`ZIPLNfit`]'s method.
    #' @param data a named list used internally to carry the data matrices
    #' @param control a list for controlling the optimization. See details.
    optimize = function(data, control) {
      private$glasso_nonconv <- 0L; private$glasso_indef <- 0L
      ## species bounded by the floor so far along the path (see Networkfamily$optimize)
      private$floored <- if (is.null(control$floored)) rep(FALSE, self$p) else control$floored
      private$n_floor <- 0L
      control$floored <- NULL
      private$scale_min <- control$scale_min; control$scale_min <- NULL
      refits <- if (is.null(control$refit)) 0L else as.integer(control$refit); control$refit <- NULL
      private$rho_glasso <- NULL # set at the first M step
      super$optimize(data, control)
      private$monitoring$n_floor <- private$n_floor
      private$monitoring$scale   <- private$pen_scale
      ## the same scale at the end of the fit, and the number of refits at this penalty
      ## (see Networkfamily$optimize)
      private$monitoring$refits <- refits
      private$monitoring$end_scale <- if (!is.null(private$pen_scale)) {
        residuals <- private$M - data$X %*% private$B
        sqrt(colMeans(residuals^2) + colMeans(private$S2))
      }
      private$monitoring$floored <- private$floored
      private$monitoring$glasso_nonconverged <- private$glasso_nonconv
      private$monitoring$glasso_indefinite   <- private$glasso_indef
      ## see PLNnetworkfit$optimize(): a stalled solve is benign, the others are not
      if (private$glasso_status %in% c("degenerate", "inner_failure", "max_iter"))
        warning("The graphical Lasso failed to converge (", private$glasso_status,
                ") for penalty ", format(private$lambda),
                ": the estimated network may be unreliable.", call. = FALSE)
    },

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## Extractors ------------------------
    #' @description Extract interaction network in the latent space
    #' @param type edge value in the network. Can be "support" (binary edges), "precision" (coefficient of the precision matrix) or "partial_cor" (partial correlation between species)
    #' @importFrom Matrix Matrix
    #' @return a square matrix of size `ZIPLNfit_sparse$n`
    latent_network = function(type = c("partial_cor", "support", "precision")) {
      .latent_network(private$Omega, match.arg(type))
    },

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## Graphical methods------------------
    #' @description plot the latent network.
    #' @param type edge value in the network. Either "precision" (coefficient of the precision matrix) or "partial_cor" (partial correlation between species).
    #' @param output Output type. Either `igraph` (for the network) or `corrplot` (for the adjacency matrix)
    #' @param edge.color Length 2 color vector. Color for positive/negative edges. Default is `c("#F8766D", "#00BFC4")`. Only relevant for igraph output.
    #' @param node.labels vector of character. The labels of the nodes. The default will use the column names ot the response matrix.
    #' @param remove.isolated if `TRUE`, isolated node are remove before plotting. Only relevant for igraph output.
    #' @param layout an optional igraph layout. Only relevant for igraph output.
    #' @param edge.alpha opacity of the weakest edge, the strongest one being fully
    #' opaque, so that the strength of an edge can be read off a dense network.
    #' Default is `0.2`. Set it to `1` for uniformly opaque edges. Only relevant
    #' for igraph output with `type = "partial_cor"`.
    #' @param plot logical. Should the final network be displayed or only sent back to the user. Default is `TRUE`.
    plot_network = function(type            = c("partial_cor", "support"),
                            output          = c("igraph", "corrplot"),
                            edge.color      = c("#F8766D", "#00BFC4"),
                            remove.isolated = FALSE,
                            node.labels     = NULL,
                            layout          = layout_in_circle,
                            edge.alpha      = 0.2,
                            plot = TRUE) {
      .plot_network(self$latent_network(match.arg(type)),
                    type            = match.arg(type),
                    output          = match.arg(output),
                    edge.color      = edge.color,
                    remove.isolated = remove.isolated,
                    node.labels     = node.labels,
                    layout          = layout,
                    edge.alpha      = edge.alpha,
                    plot            = plot)
    }
  ),
  active = list(
    #' @field penalty the global level of sparsity in the current model
    penalty         = function() {private$lambda},
    #' @field penalty_weights a matrix of weights controlling the amount of penalty element-wise.
    penalty_weights = function() {private$rho},
    #' @field penalty_scale the scale on which the penalty applies, `"covariance"` or `"correlation"` (see [PLNnetwork_param()])
    penalty_scale   = function() {private$scale},
    #' @field latent_floor the lower bound on `exp(O + M)` for the species in `floored_species`, `NULL` if none (see [PLNnetwork_param()])
    latent_floor    = function() {private$floor},
    #' @field floored_species names of the species whose variational means are bounded by `latent_floor`, as in [`PLNnetworkfit`]
    floored_species = function() {flagged_species(private$monitoring$floored, colnames(private$Omega))},
    #' @field n_edges number of edges if the network (non null coefficient of the sparse precision matrix)
    n_edges         = function() {sum(private$Omega[upper.tri(private$Omega, diag = FALSE)] != 0)},
    #' @field nb_param_pln number of parameters in the PLN part of the current model
    nb_param_pln   = function() {
      as.integer(self$p * self$d + self$n_edges + self$p)
    },
    #' @field vcov_model character: the model used for the residual covariance
    vcov_model = function() {"sparse"},
    #' @field pen_loglik variational lower bound of the l1-penalized loglikelihood, as in [`PLNnetworkfit`]
    pen_loglik      = function() {
      if (is.null(private$rho_glasso)) return(NA_real_)
      self$loglik - private$objective_penalty(as.matrix(private$Omega), self$n)
    },
    #' @field ebic_gamma the tuning parameter gamma of the EBIC, as in [`PLNnetworkfit`]
    ebic_gamma = function(value) {
      if (missing(value)) return(private$gamma_ebic)
      stopifnot(is.numeric(value), length(value) == 1L, !is.na(value), value >= 0, value <= 1)
      private$gamma_ebic <- value
      invisible(self)
    },
    #' @field EBIC variational lower bound of the EBIC of Foygel and Drton (2010),
    #' that is the BIC with the additional penalty 2 gamma |E| log(p) on the edge set
    EBIC      = function() {self$BIC - 2 * private$gamma_ebic * self$n_edges * log(self$p)},
    #' @field density proportion of non-null edges in the network
    density   = function() {self$n_edges / (.5 * self$p * (self$p - 1))},
    #' @field criteria a vector with loglik, penalized loglik, BIC, EBIC, ICL, R_squared, number of parameters, number of edges and graph density
    criteria  = function() {data.frame(super$criteria, n_edges = self$n_edges, EBIC = self$EBIC, pen_loglik = self$pen_loglik, density = self$density)}
  )
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ##  END OF THE CLASS ZIPLNfit_sparse
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
)
