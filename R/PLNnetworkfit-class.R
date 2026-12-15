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
#' \dontrun{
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
      if (!is.null(control$inception))
        private$D_inception <- diag(as.matrix(residual_covariance(control$inception, data$X, data$w)))
    },

    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## Optimization ----------------------
    #' @description Call to the C++ optimizer and update of the relevant fields
    #' @param config a list for controlling the optimization
    optimize = function(data, config) {
      ## the optimizer works with the normalized covariates: private$B holds B_sc until the end
      nrm  <- normalize_covariates(data$X)
      B_sc <- sweep(private$B, 1, nrm$scales, "*")

      cond <- FALSE; iter <- 0
      objective   <- numeric(config$maxit_out)
      convergence <- numeric(config$maxit_out)
      ## start from the standard PLN at initialization
      objective.old <- -self$loglik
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
      args <- list(data   = list(Y = data$Y, X = nrm$X_sc, O = data$O, w = data$w),
                   params = list(B = B_sc, M = private$M, S2 = private$S2),
                   config = inner_config)
      M_res_init <- private$M - nrm$X_sc %*% B_sc
      private$Sigma <- crossprod(M_res_init)/self$n + diag(colMeans(private$S2), self$p, self$p)
      ## frozen scale of the penalty, if any: the loop then maximizes a fixed criterion,
      ## pen_loglik, whose relative change is the convergence test
      private$D_scale <- frozen_scale(config, private$D_inception, private$Sigma)
      fixed_criterion <- !is.null(private$D_scale)
      pen_objective <- numeric(config$maxit_out)
      if (fixed_criterion) objective.old <- Inf
      glasso_nonconv <- 0L; glasso_stalled <- 0L; glasso_indefinite <- 0L; n_floor <- 0L
      last_glasso <- NULL # graphical Lasso output of the last iterate kept
      failure <- NULL
      w_pos <- data$w > .Machine$double.eps
      if (!is.null(private$floor)) log_factorial <- .logfactorial(data$Y)
      while (!cond) {
        iter <- iter + 1
        if (config$trace > 1) cat("", iter)
        ## M step: graphical Lasso for Omega
        rho <- glasso_penalty(self$penalty, self$penalty_weights, private$Sigma, private$scale, private$D_scale)
        glasso_out <- graphical_lasso(private$Sigma, rho = rho)
        if (!glasso_out$converged) glasso_nonconv <- glasso_nonconv + 1L
        if (!all(is.finite(glasso_out$wi))) {
          failure <- paste("the graphical Lasso failed (", glasso_out$status, ")", sep = "")
          break
        }
        if (glasso_out$status == "stalled") glasso_stalled <- glasso_stalled + 1L
        if (glasso_out$shift > 0) glasso_indefinite <- glasso_indefinite + 1L
        ## (the torch backend reads Omega from the object)
        previous_Omega <- private$Omega
        private$Omega <- args$params$Omega <- Matrix::symmpart(glasso_out$wi)

        ## VE step and B, at fixed Omega
        optim_out <- do.call(private$optimizer$main, args)
        ## the floor applies to a species once its latent variance has exceeded
        ## the threshold of the degenerate species
        if (!is.null(private$floor)) {
          floored <- floored | diag(as.matrix(optim_out$Sigma)) > latent_variance_threshold()
          optim_out <- project_latent_floor(optim_out, args$data, args$params$Omega, private$floor, floored,
                                            log_factorial)
          n_floor <- optim_out$n_floor; optim_out$n_floor <- NULL
        }

        ## an iterate with a non-finite objective is not kept
        new_objective <- -sum(data$w[w_pos] * optim_out$Ji[w_pos])
        if (!is.finite(new_objective)) {
          private$Omega <- previous_Omega
          failure <- "the objective is not finite"
          break
        }
        do.call(self$update, optim_out)  # private$B now holds B_sc
        last_glasso <- glasso_out
        private$rho_glasso <- rho

        ## Check convergence
        objective[iter]     <- new_objective
        pen_objective[iter] <- new_objective + .5 * sum(data$w) * sum(abs(rho * as.matrix(private$Omega)))
        current <- if (fixed_criterion) pen_objective[iter] else objective[iter]
        convergence[iter] <- abs(current - objective.old)/abs(current)
        if ((convergence[iter] < config$ftol_out) | (iter >= config$maxit_out)) cond <- TRUE

        ## Prepare next iterate (private$B = B_sc from self$update above)
        args$params <- list(B = private$B, M = private$M, S2 = private$S2)
        objective.old <- current
      }
      if (!is.null(failure)) iter <- iter - 1 # the iterations actually kept

      ## Restore B to original scale before leaving
      private$B <- sweep(private$B, 1, nrm$scales, "/")

      ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      ## OUTPUT
      if (!is.null(last_glasso)) private$Sigma <- Matrix::symmpart(last_glasso$w)
      private$monitoring$objective   <- objective[seq_len(iter)]
      private$monitoring$pen_objective <- pen_objective[seq_len(iter)] # minus the penalized bound
      private$monitoring$convergence <- convergence[seq_len(iter)]
      private$monitoring$iterations  <- iter
      private$monitoring$glasso_nonconverged <- glasso_nonconv
      private$monitoring$glasso_stalled      <- glasso_stalled
      private$monitoring$glasso_indefinite   <- glasso_indefinite
      private$monitoring$n_floor             <- n_floor # cells at the floor in the last iteration
      private$monitoring$floored             <- floored # species bounded by the floor
      private$monitoring$failure             <- failure
      if (is.null(last_glasso)) {
        ## Not a single iterate kept: the fit is marked as failed (its criteria
        ## are NA), with the precision matrix of the empty network
        private$rho_glasso <- glasso_penalty(self$penalty, self$penalty_weights, private$Sigma, private$scale, private$D_scale)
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
        warning("The graphical Lasso failed to converge (", glasso_out$status,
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
    D_inception = NULL, # diagonal of the residual covariance of the inception, if any
    D_scale = NULL, # variances setting the correlation scale when frozen (see frozen_scale())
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
    #' @field floored_species names of the species whose variational means are bounded by `latent_floor`: those whose latent variance has exceeded the threshold of `degenerate_species` during the optimization, of this fit or of the previous ones along the penalty path
    floored_species = function() {flagged_species(private$monitoring$floored, colnames(private$Sigma))},
    #' @field n_edges number of edges if the network (non null coefficient of the sparse precision matrix)
    n_edges         = function() {sum(private$Omega[upper.tri(private$Omega, diag = FALSE)] != 0)},
    #' @field nb_param number of parameters in the current PLN model
    nb_param        = function() {self$p * self$d + self$p + self$n_edges},
    #' @field pen_loglik variational lower bound of the l1-penalized loglikelihood, the criterion that the M step of the last iteration maximizes: `loglik - n/2 * sum(abs(rho * Omega))`, where `rho` is the penalty matrix of the graphical Lasso, that is the penalty times the penalty weights and, on the correlation scale, times \eqn{\sqrt{S_{ii} S_{jj}}}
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
