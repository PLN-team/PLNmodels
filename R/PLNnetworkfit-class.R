#' An R6 Class to represent a PLNfit in a sparse inverse covariance framework
#'
#' @description The function [PLNnetwork()] produces a collection of models which are instances of object with class [`PLNnetworkfit`].
#' This class comes with a set of methods, some of them being useful for the user:
#' See the documentation for [`plot()`][plot.PLNnetworkfit()] and methods inherited from [`PLNfit`].
#'
## Parameters common to all PLN-xx-fit methods (shared with PLNfit but inheritance does not work)
#' @param data a named list used internally to carry the data matrices
#' @param control a list for controlling the optimization.
#' @param nullModel null model used for approximate R2 computations. Defaults to a GLM model with same design matrix but no latent variable.
#' @param B matrix of regression coefficients
#' @param Sigma variance-covariance matrix of the latent variables
#' @param Omega precision matrix of the latent variables. Inverse of Sigma.
#'
## Parameters specific to PLNnetwork-fit methods
#' @param penalty a positive real number controlling the level of sparsity of the underlying network.
#' @param penalty_weights either a single or a list of p x p matrix of weights (default: all weights equal to 1) to adapt the amount of shrinkage to each pair of node. Must be symmetric with positive values.
#'
#' @include PLNnetworkfit-class.R
#' @examples
#' \donttest{
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' nets <- PLNnetwork(Abundance ~ 1, data = trichoptera)
#' myPLNnet <- getBestModel(nets)
#' class(myPLNnet)
#' print(myPLNnet)
#' }
#' @seealso The function [PLNnetwork()], the class [`PLNnetworkfamily`]
PLNnetworkfit <- R6Class(
  classname = "PLNnetworkfit",
  inherit = PLNfit_fixedcov,
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## PUBLIC MEMBERS ----
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  public  = list(
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## Creation functions ----------------
    #' @description Initialize a [`PLNnetworkfit`] object
    initialize = function(data, control) {
      super$initialize(data$Y, data$X, data$O, data$w, data$formula, control)
      private$lambda <- control$penalty
      private$rho    <- check_penalty_weights(control$penalty_weights, self$p, control$penalize_diagonal)
      if (!is.null(control$penalty_scale)) private$scale <- control$penalty_scale
      private$floor  <- control$latent_floor
    },

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## Optimization ----------------------
    #' @description Call to the C++ optimizer and update of the relevant fields
    #' @param config a list for controlling the optimization
    optimize = function(data, config) {
      ## the optimizer works with the normalized covariates: private$B holds B_sc until the end
      nrm  <- normalize_covariates(data$X)
      private$B <- sweep(private$B, 1, nrm$scales, "*")

      ## species bounded by the floor so far along the path (see Networkfamily$optimize)
      floored <- if (is.null(config$floored)) rep(FALSE, self$p) else config$floored
      config$floored <- NULL
      ## partial E-step: maxit_ve, if any, caps the iterations of the inner optimizer
      ## (Newton steps of the VE step at fixed Omega for "builtin")
      inner_config <- config
      if (!is.null(config$maxit_ve)) {
        if (config$backend == "builtin") inner_config$maxeval <- as.integer(config$maxit_ve)
        else                             inner_config$maxeval <- as.integer(config$maxit_ve) * 10L
      }
      ## the constants of Y are computed once for all the VE steps
      consts  <- pln_constants(data$Y)
      ve_data <- list(Y = data$Y, X = nrm$X_sc, O = data$O, w = data$w,
                      lgamma_Y1 = consts$lgamma_Y1, ki_Y = consts$ki_Y)
      w <- data$w; w_pos <- w > .Machine$double.eps
      XtWX <- crossprod(nrm$X_sc, w * nrm$X_sc)
      if (!is.null(private$floor)) log_factorial <- .logfactorial(data$Y)
      ## residual covariance of the variational parameters, B being profiled
      residual_cov <- function(M, S2) {
        R <- M - nrm$X_sc %*% solve(XtWX, crossprod(nrm$X_sc, w * M))
        (crossprod(R, w * R) + diag(colSums(w * S2), self$p, self$p)) / sum(w)
      }
      ## penalty matrix, on the scale of the starting point (correlation scale), bounded
      ## below with scale_ratchet (see ratchet_scale_min()):
      ## fixed along the fit, so that the loop is an ascent of pen_loglik (#203), whose
      ## relative change is the convergence test
      private$Sigma <- residual_cov(private$M, private$S2)
      rho <- glasso_penalty(self$penalty, self$penalty_weights, private$Sigma, private$scale, config$scale_min)
      floor_threshold <- if (is.null(config$floor_threshold)) latent_variance_threshold() else config$floor_threshold
      pen_scale <- if (identical(private$scale, "correlation")) penalty_scale_of(private$Sigma, config$scale_min)
      glasso_nonconv <- 0L; glasso_stalled <- 0L; glasso_indefinite <- 0L

      ## One turn of the alternating optimization from the variational parameters (M, S2):
      ## graphical Lasso on their residual covariance (M step), then VE step at this Omega,
      ## and the floor. Returns the new parameters and minus the penalized bound.
      step <- function(par) {
        glasso_out <- graphical_lasso(residual_cov(par$M, par$S2), rho = rho)
        if (!glasso_out$converged) glasso_nonconv <<- glasso_nonconv + 1L
        if (!all(is.finite(glasso_out$wi)))
          return(list(parameters = par, objective = Inf,
                      failure = paste("the graphical Lasso failed (", glasso_out$status, ")", sep = "")))
        if (glasso_out$status == "stalled") glasso_stalled <<- glasso_stalled + 1L
        if (glasso_out$shift > 0) glasso_indefinite <<- glasso_indefinite + 1L
        Omega <- Matrix::symmpart(glasso_out$wi)
        private$Omega <- Omega # (the torch backend reads Omega from the object)
        B <- solve(XtWX, crossprod(nrm$X_sc, w * par$M))
        optim_out <- private$optimizer_fn("main")(data = ve_data, config = inner_config,
                                            params = list(B = B, M = par$M, S2 = par$S2, Omega = Omega))
        ## the floor applies to a species once its latent variance has exceeded
        ## floor_threshold
        floored <- par$floored; n_floor <- 0L; at_floor <- rep(FALSE, self$p)
        if (!is.null(private$floor)) {
          floored <- floored | diag(as.matrix(optim_out$Sigma)) > floor_threshold
          optim_out <- project_latent_floor(optim_out, ve_data, Omega, private$floor, floored, log_factorial)
          n_floor <- optim_out$n_floor; at_floor <- optim_out$at_floor
          optim_out$n_floor <- NULL; optim_out$at_floor <- NULL
        }
        loglik_obj <- -sum(w[w_pos] * optim_out$Ji[w_pos])
        if (!is.finite(loglik_obj))
          return(list(parameters = par, objective = Inf, failure = "the objective is not finite"))
        list(parameters = list(M = optim_out$M, S2 = optim_out$S2, floored = floored),
             objective  = loglik_obj + .5 * sum(w) * sum(abs(rho * as.matrix(Omega))),
             loglik_obj = loglik_obj, Omega = Omega, optim_out = optim_out, glasso_out = glasso_out,
             n_floor = n_floor, at_floor = at_floor, new_floor = any(floored & !par$floored))
      }

      par <- list(M = private$M, S2 = private$S2, floored = floored)
      accepted_Omega <- private$Omega
      objective     <- numeric(config$maxit_out)   # minus the bound
      pen_objective <- numeric(config$maxit_out)   # minus the penalized bound
      convergence   <- numeric(config$maxit_out)
      new_floor     <- logical(config$maxit_out)   # a new species bounded by the floor
      objective.old <- Inf
      ## (SQUAREM does not speed this loop up: the map of the turns is only piecewise smooth,
      ## the support of the graphical Lasso changing along the turns)
      iter <- 0L; n_floor <- 0L; at_floor <- rep(FALSE, self$p)
      last_glasso <- NULL # graphical Lasso output of the last iterate kept
      failure <- NULL
      repeat {
        if (config$trace > 1) cat("", iter + 1L)
        new <- step(par)
        ## an iterate that failed is not kept
        if (!is.null(new$failure)) { failure <- new$failure; break }
        iter <- iter + 1L
        do.call(self$update, new$optim_out)  # private$B now holds B_sc
        accepted_Omega <- new$Omega
        last_glasso <- new$glasso_out
        private$rho_glasso <- rho
        n_floor <- new$n_floor; at_floor <- new$at_floor

        ## Check convergence
        objective[iter]     <- new$loglik_obj
        pen_objective[iter] <- new$objective
        convergence[iter]   <- abs(new$objective - objective.old)/abs(new$objective)
        new_floor[iter]     <- new$new_floor
        par <- new$parameters
        objective.old <- new$objective
        if (convergence[iter] < config$ftol_out || iter >= config$maxit_out) break
      }
      private$Omega <- accepted_Omega
      floored <- par$floored

      ## Restore B to original scale before leaving
      private$B <- sweep(private$B, 1, nrm$scales, "/")

      ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      ## OUTPUT
      if (!is.null(last_glasso)) private$Sigma <- Matrix::symmpart(last_glasso$w)
      private$monitoring$objective   <- objective[seq_len(iter)]
      private$monitoring$pen_objective <- pen_objective[seq_len(iter)] # minus the penalized bound
      private$monitoring$convergence <- convergence[seq_len(iter)]
      private$monitoring$iterations  <- iter
      private$monitoring$new_floor   <- new_floor[seq_len(iter)]
      ## stopped by the tolerance, not by maxit_out nor by a failure
      private$monitoring$converged   <- is.null(failure) && iter > 0 && convergence[iter] < config$ftol_out
      private$monitoring$glasso_nonconverged <- glasso_nonconv
      private$monitoring$glasso_stalled      <- glasso_stalled
      private$monitoring$glasso_indefinite   <- glasso_indefinite
      private$monitoring$n_floor             <- n_floor # cells at the floor in the last iteration
      private$monitoring$at_floor            <- at_floor # species with such cells
      private$monitoring$floored             <- floored # species bounded by the floor
      private$monitoring$scale               <- pen_scale # scale of the correlation-scale penalty
      ## the same scale at the end of the fit, and the number of refits at this penalty
      ## (see Networkfamily$optimize)
      private$monitoring$end_scale           <- if (!is.null(pen_scale)) penalty_scale_of(residual_cov(private$M, private$S2))
      private$monitoring$refits              <- if (is.null(config$refit)) 0L else as.integer(config$refit)
      private$monitoring$failure             <- failure
      if (is.null(last_glasso)) {
        ## Not a single iterate kept: the fit is marked as failed (its criteria
        ## are NA), with the precision matrix of the empty network
        private$rho_glasso <- rho
        private$Omega <- diag(1 / (diag(as.matrix(private$Sigma)) + diag(private$rho_glasso)), self$p, self$p)
        private$Ji    <- rep(NA_real_, self$n)
        warning("The alternating optimization failed at its first iteration for penalty ",
                format(self$penalty), ": ", failure, ". This fit is marked as failed.", call. = FALSE)
      } else if (!is.null(failure)) {
        warning("The alternating optimization stopped at iteration ", iter + 1,
                " for penalty ", format(self$penalty), ": ", failure,
                ". The fit is the one of the previous iteration.", call. = FALSE)
      }
      ## a stalled solve has stopped moving: only the numerical failures are reported
      if (is.null(failure) && last_glasso$status %in% c("degenerate", "inner_failure", "max_iter"))
        warning("The graphical Lasso failed to converge (", last_glasso$status,
                ") for penalty ", format(self$penalty),
                ": the estimated network may be unreliable.", call. = FALSE)
    },

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## Extractors ------------------------
    #' @description Extract interaction network in the latent space
    #' @param type edge value in the network. Can be "support" (binary edges), "precision" (coefficient of the precision matrix) or "partial_cor" (partial correlation between species)
    #' @importFrom Matrix Matrix
    #' @return a square matrix of size `PLNnetworkfit$n`
    latent_network = function(type = c("partial_cor", "support", "precision")) {
      .latent_network(private$Omega, match.arg(type))
    },

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## Graphical methods------------------
    #' @description plot the latent network.
    #' @param type edge value in the network. Either "precision" (coefficient of the precision matrix) or "partial_cor" (partial correlation between species).
    #' @param output Output type. Either `igraph` (for the network) or `corrplot` (for the adjacency matrix)
    #' @param edge.color Length 2 color vector. Color for positive/negative edges. Default is `c("#F8766D", "#00BFC4")`. Only relevant for igraph output.
    #' @param node.labels vector of character. The labels of the nodes. The default uses the column names of the response matrix.
    #' @param remove.isolated if `TRUE`, isolated nodes are removed before plotting. Only relevant for igraph output.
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
    },

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## Print methods ---------------------
    #' @description User friendly print method
    show = function() {
      super$show(paste0("Poisson Lognormal with sparse inverse covariance (penalty = ", format(self$penalty,digits = 3),")\n"))
      cat("* Additional fields for sparse network\n")
      cat("    $EBIC, $density, $penalty \n")
      cat("* Additional S3 methods for network\n")
      cat("    plot.PLNnetworkfit() \n")
    }

  ),

  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## PRIVATE MEMBERS ----
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  private = list(
    lambda = NA,  # the sparsity tuning parameter
    rho    = NA,  # the p x p penalty weight
    rho_glasso = NULL, # the penalty matrix of the graphical Lasso of the iterate kept
    scale  = "covariance", # the scale of the penalty: "covariance" or "correlation"
    floor  = NULL, # lower bound on exp(O + M), if any
    gamma_ebic = 0.5 # the tuning parameter of the EBIC
  ),

  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## ACTIVE BINDINGS ----
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  active = list(
    #' @field vcov_model character: the model used for the residual covariance
    vcov_model = function() {"sparse"},
    #' @field penalty the global level of sparsity in the current model
    penalty         = function() {private$lambda},
    #' @field penalty_weights a matrix of weights controlling the amount of penalty element-wise.
    penalty_weights = function() {private$rho},
    #' @field penalty_scale the scale on which the penalty applies, `"covariance"` or `"correlation"` (see [PLNnetwork_param()])
    penalty_scale   = function() {private$scale},
    #' @field latent_floor the lower bound on `exp(O + M)` for the species in `floored_species`, `NULL` if none (see [PLNnetwork_param()])
    latent_floor    = function() {private$floor},
    #' @field floored_species names of the species whose variational means are bounded by `latent_floor`: those whose latent variance has exceeded `floor_threshold` (see [PLNnetwork_param()]) during the optimization, of this fit or of the previous ones along the penalty path
    floored_species = function() {flagged_species(private$monitoring$floored, colnames(private$Sigma))},
    #' @field n_edges number of edges of the network (non-null coefficients of the sparse precision matrix)
    n_edges         = function() {sum(private$Omega[upper.tri(private$Omega, diag = FALSE)] != 0)},
    #' @field nb_param number of parameters in the current PLN model
    nb_param        = function() {self$p * self$d + self$p + self$n_edges},
    #' @field pen_loglik variational lower bound of the l1-penalized loglikelihood, the criterion that the alternating optimization maximizes: `loglik - n/2 * sum(abs(rho * Omega))`, where `rho` is the penalty matrix of the graphical Lasso, that is the penalty times the penalty weights and, on the correlation scale, times \eqn{s_i s_j}, with \eqn{s_i = \sqrt{S_{ii}}} and `S` the residual covariance of the starting point of the fit (with `scale_ratchet`, \eqn{s_i} of a semi-degenerate species is at least its value in the previous fit along the path)
    pen_loglik      = function() {
      if (is.null(private$rho_glasso)) return(NA_real_)
      self$loglik - .5 * sum(self$weights) * sum(abs(private$rho_glasso * as.matrix(private$Omega)))
    },
    #' @field ebic_gamma the tuning parameter gamma of the EBIC, between 0 and 1. Zero
    #' gives back the BIC; the default 0.5 is the value recommended by Foygel and
    #' Drton (2010). Assign to it to change the EBIC of this fit.
    ebic_gamma = function(value) {
      if (missing(value)) return(private$gamma_ebic)
      stopifnot(is.numeric(value), length(value) == 1L, !is.na(value), value >= 0, value <= 1)
      private$gamma_ebic <- value
      invisible(self)
    },
    #' @field EBIC variational lower bound of the extended BIC of Foygel and Drton
    #' (2010), that is the BIC with the additional penalty 2 gamma |E| log(p) on the
    #' edge set. Their criterion was designed for the graphical Lasso; up to and
    #' including version 1.3.2, PLNmodels used instead the approximation
    #' gamma |E| log(p (p - 1) / (2 |E|)) of the original EBIC of Chen and Chen (2008).
    EBIC      = function() {self$BIC - 2 * private$gamma_ebic * self$n_edges * log(self$p)},
    #' @field density proportion of non-null edges in the network
    density   = function() {self$n_edges / (.5 * self$p * (self$p - 1))},
    #' @field criteria a vector with loglik, penalized loglik, BIC, EBIC, ICL, R_squared, number of parameters, number of edges and graph density
    criteria  = function() {data.frame(super$criteria, n_edges = self$n_edges, EBIC = self$EBIC, pen_loglik = self$pen_loglik, density = self$density)}
  )
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## END OF CLASS ----
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
)
