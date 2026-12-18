#' An R6 Class to represent a PLNfit in a mixture framework
#'
#' @description The function \code{\link{PLNmixture}} produces a collection of models which are instances of object with class \code{PLNmixturefit}.
#' A \code{PLNmixturefit} (say, with k components) is itself a collection of k \code{PLNfit}.
#'
#' This class comes with a set of methods, some of them being useful for the user:
#' See the documentation for ...
#'
#' @param responses the matrix of responses common to every models
#' @param covariates the matrix of covariates common to every models
#' @param offsets the matrix of offsets common to every models
#' @param weights an optional vector of observation weights to be used in the fitting process.
#' @param control a list for controlling the optimization.
#' @param clusters the dimensions of the successively fitted models
#' @param formula model formula used for fitting, extracted from the formula in the upper-level call
#' @param cluster the number of clusters of the current model
#' @param nullModel null model used for approximate R2 computations. Defaults to a GLM model with same design matrix but not latent variable.
#'
#' @include PLNfit-class.R
#'
#' @importFrom R6 R6Class
#' @importFrom purrr map2_dbl map2
#' @importFrom purrr map_int map_dbl
#' @seealso The function \code{\link{PLNmixture}}, the class \code{\link[=PLNmixturefamily]{PLNmixturefamily}}
PLNmixturefit <-
  R6Class(classname = "PLNmixturefit",
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## PRIVATE MEMBERS
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    private = list(
      formula    = NA, # the formula call for the model as specified by the user
      covariance = NA, # a string describing the covariance model
      comp       = NA, # list of mixture components (PLNfit)
      tau        = NA, # posterior probabilities of cluster belonging
      monitoring = NA, # a list with optimization monitoring quantities
      Theta      = NA, # the model parameters for the covariable
      absent     = NULL, # species x clusters: whether the species has no count in the samples of the cluster
      ridge      = 0,    # weight kappa of the ridge penalty on the group means
      xi         = NULL, # common mean towards which the ridge penalty shrinks the group means
      ## covariance models tying the components: one matrix shared by all of them ("_shared"), or
      ## one matrix up to a scale factor per component ("_proportional"), and its structure
      tied       = function() grepl("_(shared|proportional)$", private$covariance),
      structure  = function() sub("_(shared|proportional)$", "", private$covariance),
      ## a component started from scratch on weights w (its own intercept as group mean); with tied
      ## covariances, a component with a fixed precision matrix, updated by the mixture at the start
      ## of each of its EM iterations
      new_component = function(responses, offsets, w, control) {
        mu_k <- setNames(matrix(1, nrow(responses), ncol = 1), 'Intercept')
        if (private$tied()) {
          control$Omega <- diag(1, ncol(responses))
          return(PLNfit_fixedcov$new(responses, mu_k, offsets, w, NULL, control))
        }
        switch(private$structure(),
               "diagonal"  = PLNfit_diagonal$new(responses, mu_k, offsets, w, NULL, control),
               "full"      = PLNfit$new(responses, mu_k, offsets, w, NULL, control),
               "spherical" = PLNfit_spherical$new(responses, mu_k, offsets, w, NULL, control))
      },
      ## M step of tied covariance matrices, given the posterior probabilities, the variational
      ## parameters and the group means. With W_k the residual covariance of component k weighted by
      ## the posterior probabilities (n_k their sum; plus kappa (mu_k - xi)(mu_k - xi)' with the ridge
      ## penalty), Sigma_k = lambda_k D maximizes the bound for
      ##   D = sum_k W_k / (n lambda_k), constrained to the structure, and lambda_k = tr(D^-1 W_k) / (n_k p),
      ## lambda_k = 1 for a shared matrix. Proportional matrices alternate both updates, which converges
      ## to the maximum (the bound is concave in log lambda and log D).
      update_tied_covariances = function() {
        n_k  <- colSums(private$tau)
        full <- private$structure() == "full"
        ## residual covariances (only their diagonal if the structure is diagonal or spherical)
        W <- lapply(seq_len(self$k), function(k) {
          tau_k <- private$tau[, k]
          comp  <- private$comp[[k]]
          dev   <- if (private$ridge > 0) sqrt(private$ridge) * (as.numeric(comp$model_par$B) - private$xi) else rep(0, self$p)
          if (full) crossprod(comp$latent_pos * sqrt(tau_k)) + diag(colSums(tau_k * comp$var_par$S2), self$p) + tcrossprod(dev)
          else      colSums(tau_k * (comp$latent_pos^2 + comp$var_par$S2)) + dev^2
        })
        shape <- function(lambda) {
          D <- Reduce(`+`, Map(`/`, W, lambda)) / self$n
          if (private$structure() == "spherical") D[] <- mean(D)
          D
        }
        lambda <- rep(1, self$k)
        D <- shape(lambda)
        if (endsWith(private$covariance, "_proportional")) {
          for (i in 1:100) {
            D_inv  <- if (full) solve(D) else 1 / D
            lambda_new <- map_dbl(W, function(W_k) sum(D_inv * W_k)) / (n_k * self$p) # tr(D^-1 W_k)
            D <- shape(lambda_new)
            done <- max(abs(lambda_new - lambda) / lambda) < 1e-8
            lambda <- lambda_new
            if (done) break
          }
        }
        names_ <- colnames(private$comp[[1]]$var_par$M)
        D_inv  <- if (full) solve(D) else diag(1 / D, self$p)
        if (!full) D <- diag(D, self$p)
        dimnames(D) <- dimnames(D_inv) <- list(names_, names_)
        for (k in seq_len(self$k)) private$comp[[k]]$update(Sigma = lambda[k] * D, Omega = D_inv / lambda[k])
      },
      ## Ridge penalty on the group means, kappa/2 sum_k (mu_k - xi)' Omega_k (mu_k - xi): a finite optimum for the
      ## means of the species absent from a cluster (which otherwise drift towards -Inf, slowing the EM loop down).
      ## Scaled by Omega_k, it keeps a closed form for mu_k, (n_k mean_k + kappa xi) / (n_k + kappa) without
      ## covariates, free of Omega_k: the components profile their mean so (builtin backend). It is the MAP under
      ## the prior mu_k ~ N(xi, Sigma_k / kappa). The common mean xi maximizes it,
      ## xi = (sum_k Omega_k)^-1 sum_k Omega_k mu_k (the mean of the mu_k weighted by 1 / lambda_k when tied).
      mu_k = function() do.call(rbind, lapply(private$comp, function(C) as.numeric(C$model_par$B))),
      ## precision matrix of component k, as a p x p matrix (spherical components store a scalar)
      Omega_k = function(k) {
        Omega <- as.matrix(private$comp[[k]]$model_par$Omega)
        if (length(Omega) == 1) diag(as.numeric(Omega), self$p) else Omega
      },
      update_xi = function() {
        mu <- private$mu_k()
        Omega <- lapply(seq_len(self$k), private$Omega_k)
        ## components not fitted yet (no covariance): the plain mean of the mu_k
        if (anyNA(unlist(Omega))) Omega <- rep(list(diag(1, self$p)), self$k)
        private$xi <- if (private$structure() == "full")
          as.numeric(solve(Reduce(`+`, Omega), Reduce(`+`, Map(`%*%`, Omega, asplit(mu, 1)))))
        else {
          omega <- sapply(Omega, diag)  # p x K
          rowSums(omega * t(mu)) / rowSums(omega)
        }
      },
      ridge_penalty = function() {
        if (private$ridge == 0 || is.null(private$xi)) return(0)
        dev <- sweep(private$mu_k(), 2, private$xi)
        .5 * private$ridge * sum(map_dbl(seq_len(self$k), function(k) sum(dev[k, ] * (private$Omega_k(k) %*% dev[k, ]))))
      },
      ## number of parameters of the tied covariance matrices
      nb_param_tied = function() {
        if (!private$tied()) return(0L)
        switch(private$structure(), "full" = self$p * (self$p + 1) / 2, "diagonal" = self$p, "spherical" = 1L) +
          if (endsWith(private$covariance, "_proportional")) self$k - 1L else 0L
      },
      ## the components are R6 objects stored in a list: a deep clone must clone them too
      deep_clone = function(name, value) {
        if (name == "comp") lapply(value, function(component) component$clone(deep = TRUE)) else value
      },
      mix_up     = function(var_name) {
        private$comp %>%
          map(function(C) C$weights * eval(str2expression(paste0('C$', var_name)))) %>%
          reduce(`+`)
      },
      #' @description Optimize a the
      optimize_covariates = function(Y, X, O){

        M  <- private$comp %>%  map("var_par") %>% map("M")
        S2 <- private$comp %>%  map("var_par") %>% map("S2")

        Ak_tilde <- map2(M, S2, function(M_k, S2_k) exp(O + M_k + .5 * S2_k))

        Tk <- asplit(private$tau, 2)

        objective_and_gradient <- function(theta) {

          Theta <- matrix(theta, ncol(X), self$p)

          XB <- X %*% Theta
          Ak <- map(Ak_tilde, ~.x * exp(XB))

          list("objective" = sum(purrr::map2_dbl(Tk, Ak, ~sum (t(.x) %*% (.y - Y * XB) ))),
               "gradient"  = Reduce('+', purrr::map2(Tk, Ak, ~ as.numeric(t(diag(.x) %*% X) %*% (.y - Y)))))
        }

        opts <- list("algorithm"="NLOPT_LD_CCSAQ", "xtol_rel"=1.0e-6)
        out_optim <- nloptr::nloptr(c(private$Theta), objective_and_gradient,
                                    opts = opts)
        private$Theta <- matrix(out_optim$solution, ncol(X), self$p)
        invisible(out_optim)
      }
    ),
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## PUBLIC MEMBERS
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    public  = list(
      #' @description Initialize a [`PLNmixturefit`] model
      #'@param posteriorProb matrix ofposterior probability for cluster belonging
      initialize = function(responses, covariates, offsets, posteriorProb, formula, control) {
        private$tau   <- posteriorProb
        private$comp  <- vector('list', ncol(posteriorProb))
        private$Theta <- matrix(0, ncol(covariates), ncol(responses))
        private$formula <- formula
        private$covariance <- control$covariance
        private$ridge <- if (is.null(control$config_optim$ridge)) 0 else control$config_optim$ridge

        ## Initializing the mixture components (only intercept of group mean)
        for (k_ in seq.int(ncol(posteriorProb)))
          private$comp[[k_]] <- private$new_component(responses, offsets, posteriorProb[, k_], control)

      },
      #' @description Optimize a [`PLNmixturefit`] model
      #' @param config a list for controlling the optimization
      optimize = function(responses, covariates, offsets, config) {

        ## The intercept term will serve as the mean in each group/component
        intercept <- matrix(1, nrow(responses), ncol = 1)
        ## We make a copy of the offset, for accounting for fixed
        ## covariates effects during the alternative algorithm
        offsets_ <- offsets

        ## ===========================================
        ## INITIALISATION
        cond <- FALSE; iter <- 1
        objective   <- numeric(config$maxit_out); objective[iter]   <- Inf
        convergence <- numeric(config$maxit_out); convergence[iter] <- NA
        ## ===========================================
        ## OPTIMISATION
        while (!cond) {
          iter <- iter + 1
          if (config$trace > 1) cat("", iter)

          ## ---------------------------------------------------
          ## M - STEP
          ## UPDATE Theta, THE MATRIX OF REGRESSION COEFFICIENTS
          if (ncol(covariates) > 0) {
            private$optimize_covariates(responses, covariates, offsets_)
            offsets <- offsets_ + covariates %*% private$Theta
          }
          ## UPDATE THE COMMON MEAN OF THE RIDGE PENALTY, THE TIED COVARIANCES, THEN THE COMPONENTS
          ## (AT FIXED COVARIANCE IF TIED)
          config_k <- config
          if (private$ridge > 0) {
            private$update_xi()
            config_k$ridge_kappa <- private$ridge
            config_k$ridge_xi    <- matrix(private$xi, 1)
          }
          if (private$tied()) private$update_tied_covariances()
          for (k in seq.int(self$k))
            self$components[[k]]$optimize(responses, intercept, offsets, private$tau[, k], config_k)

          ## ---------------------------------------------------
          ## E - STEP
          ## UPDATE THE POSTERIOR PROBABILITIES
          if (self$k > 1) { # only needed when at least 2 components!
            private$tau <-
              sapply(private$comp, function(comp) comp$loglik_vec) %>% # Jik
              sweep(2, log(self$mixtureParam), "+") %>% # computation in log space
              apply(1, .softmax) %>%        # exponentiation + normalization with soft-max
              t() %>% .check_boundaries()   # bound away probabilities from 0/1
          }

          ## Assess convergence (penalized bound)
          objective[iter]   <- -self$pen_loglik
          convergence[iter] <- abs(objective[iter-1] - objective[iter]) /abs(objective[iter])
          if ((convergence[iter] < config$ftol_out) | (iter >= config$maxit_out)) cond <- TRUE

        }

        ## ===========================================
        ## OUTPUT
        ## formatting parameters for output
        private$monitoring = list(objective        = objective[2:iter],
                                  convergence      = convergence[2:iter],
                                  outer_iterations = iter-1)
      },

      ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      ## Candidates for the smoothing -----------
      #' @description Candidate model with one more component, obtained by splitting a component
      #' in two. The two halves start from scratch on their members; the other components, as
      #' well as the covariate effects, start from their current values.
      #' @param k_ index of the component to split
      #' @param moved logical vector, the samples of component `k_` moved to the new component
      #' @param control a list-like structure for controlling the fit, see [PLNmixture_param()]
      #' @return a new [`PLNmixturefit`], not optimized
      split = function(responses, offsets, k_, moved, control) {
        candidate <- self$clone(deep = TRUE)
        tau <- cbind(private$tau, 0)
        tau[moved, self$k + 1] <- tau[moved, k_]
        tau[moved, k_] <- 0
        tau <- .check_boundaries(tau)
        components <- candidate$components
        components[[k_]] <- private$new_component(responses, offsets, tau[, k_], control)
        components[[self$k + 1]] <- private$new_component(responses, offsets, tau[, self$k + 1], control)
        candidate$posteriorProb <- tau
        candidate$components <- components
        candidate
      },
      #' @description Candidate model with one less component, obtained by merging two
      #' components. The merged component starts from scratch on its members; the other
      #' components, as well as the covariate effects, start from their current values.
      #' @param i,j indices of the components to merge
      #' @param control a list-like structure for controlling the fit, see [PLNmixture_param()]
      #' @return a new [`PLNmixturefit`], not optimized
      merge = function(responses, offsets, i, j, control) {
        stopifnot(i != j)
        ## the merged component takes the place of the first one
        if (j < i) { tmp <- i; i <- j; j <- tmp }
        candidate <- self$clone(deep = TRUE)
        tau <- private$tau
        tau[, i] <- tau[, i] + tau[, j]
        tau <- tau[, -j, drop = FALSE]
        components <- candidate$components[-j]
        components[[i]] <- private$new_component(responses, offsets, tau[, i], control)
        candidate$posteriorProb <- tau
        candidate$components <- components
        candidate
      },
      #' @description The model without its empty components (to which no sample is assigned),
      #' or the model itself if it has none.
      #' @return a [`PLNmixturefit`]
      prune = function() {
        live <- sort(unique(self$memberships))
        if (length(live) == self$k) return(self)
        candidate <- self$clone(deep = TRUE)
        tau <- private$tau[, live, drop = FALSE]
        candidate$posteriorProb <- .check_boundaries(tau / rowSums(tau))
        candidate$components <- candidate$components[live]
        candidate
      },

      ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      ## Prediction methods --------------------
      #' @description Predict group of new samples
      #' @param newdata A data frame in which to look for variables, offsets and counts with which to predict.
      #' @param type The type of prediction required. The default `posterior` are posterior probabilities for each group ,
      #'  `response` is the group with maximal posterior probability and `latent` is the averaged latent coordinate (without
      #'  offset and nor covariate effects),
      #'  with weights equal to the posterior probabilities.
      #' @param prior User-specified prior group probabilities in the new data. The default uses a uniform prior.
      #' @param control a list-like structure for controlling the fit. See [PLNmixture_param()] for details.
      #' @param envir Environment in which the prediction is evaluated
      predict = function(newdata,
                         type = c("posterior", "response", "position"),
                         prior = matrix(rep(1/self$k, self$k), nrow(newdata), self$k, byrow = TRUE),
                         control = PLNmixture_param(), envir = parent.frame()) {

        type  <- match.arg(type)

        ## Extract the model matrices from the new data set with initial formula
        args <- extract_model(call("PLNmixture", formula = private$formula, data = newdata), envir)
        n_new <- nrow(args$Y)

        ## Sanity checks
        stopifnot(ncol(args$X) == self$d)
        stopifnot(ncol(args$O) == self$p, ncol(args$Y) == self$p)
        stopifnot(nrow(prior)  == nrow(args$X), ncol(prior) == self$k)
        stopifnot(nrow(args$X) == n_new)

        ## The intercept term will serve as the mean in each group/component
        intercept <- matrix(1, n_new, ncol = 1)
        ## Initialize the posteriorProbabilities
        tau <- prior
        ## We make a copy of the offset, for accounting for fixed
        ## covariates effects during the alternative algorithm
        if (ncol(args$X) > 0) args$O <- args$O + args$X %*% private$Theta

        ## ===========================================
        ## INITIALISATION
        cond <- FALSE; iter <- 1
        objective   <- numeric(control$config_optim$maxit_out); objective[iter]   <- Inf
        convergence <- numeric(control$config_optim$maxit_out); convergence[iter] <- NA

        ## ===========================================
        ## OPTIMISATION
        while(!cond) {
          iter <- iter + 1
          if (control$trace > 1) cat("", iter)

          ## ---------------------------------------------------
          ## VE step of each component
          ve_step <- list(self$k)
          for (k in seq.int(self$k)) {
            ve_step[[k]] <- self$components[[k]]$optimize_vestep(intercept, args$O, args$Y, tau[, k])
          }

          ## E - STEP
          ## UPDATE THE POSTERIOR PROBABILITIES
          if (self$k > 1) { # only needed when at least 2 components!
            tau <-
              sapply(ve_step, function(comp) comp$Ji) %>% # Jik
              sweep(2, log(colMeans(tau)), "+") %>% # computation in log space
              apply(1, .softmax) %>%        # exponentiation + normalization with soft-max
              t() %>% .check_boundaries()   # bound away probabilities from 0/1
          }

          ## Assess convergence
          J_ik <- sapply(ve_step, function(comp) comp$Ji)
          J_ik[tau <= .Machine$double.eps] <- 0
          rowSums(tau * J_ik) - rowSums(.xlogx(tau)) + tau %*% log(colMeans(tau))
          objective[iter]   <- -sum(J_ik)
          convergence[iter] <- abs(objective[iter-1] - objective[iter]) /abs(objective[iter])
          if ((convergence[iter] < control$config_optim$ftol_out) | (iter >= control$config_optim$maxit_out)) cond <- TRUE

        }

        switch(type,
          "posterior" = {rownames(tau) <- rownames(newdata); tau},
          "response"  = as.factor(setNames(apply(tau, 1, which.max), rownames(newdata))),
          "position"  = {
            latent_pos <- array(0, dim = c(nrow(args$X), self$k, self$p))
            for (k in seq.int(self$k)) {
              latent_pos[ , k, ] <- ve_step[[k]]$M
            }
            res <- apply(latent_pos * tau %o% rep(1, self$p), c(1, 3), sum)
            rownames(res) <- rownames(newdata)
            res
            }
          )
      },

      ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      ## Graphical methods -----------------
      #' @description Plot the matrix of expected mean counts (without offsets, without covariate effects) reordered according the inferred clustering
      #' @param plot logical. Should the plot be displayed or sent back as [`ggplot2::ggplot`] object
      #' @param main character. A title for the plot.  An hopefully appropriate title will be used by default.
      #' @param log_scale logical. Should the color scale values be log-transform before plotting? Default is \code{TRUE}.
      #' @return a [`ggplot2::ggplot`] graphic
      plot_clustering_data = function(main = "Expected counts reorder by clustering", plot = TRUE, log_scale = TRUE) {
        M  <- private$mix_up('var_par$M')
        S2 <- private$mix_up('var_par$S2')
        A  <- exp(M + .5 * S2)
        p <- plot_matrix(A, 'samples', 'variables', self$memberships, log_scale)
        if (plot) print(p)
        invisible(p)
      },
      ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      ## Graphical methods -----------------
      #' @description Plot the individual map of a PCA performed on the latent coordinates, where individuals are colored according to the memberships
      #' @param plot logical. Should the plot be displayed or sent back as [`ggplot2::ggplot`] object
      #' @param main character. A title for the plot. An hopefully appropriate title will be used by default.
      #' @return a [`ggplot2::ggplot`] graphic
      plot_clustering_pca = function(main = "Clustering labels in Individual Factor Map", plot = TRUE) {
        mu <- private$mix_up('var_par$M')
        svdM <- svd(scale(mu, TRUE, FALSE), nv = 2)
        .scores <- data.frame(t(t(svdM$u[, 1:2]) * svdM$d[1:2]))
        colnames(.scores) <- paste("a",1:2,sep = "")
        .scores$labels <- as.factor(self$memberships)
        .scores$names <- rownames(self$components[[1]]$var_par$M)
        eigen.val <- svdM$d^2
        .percent_var <- round(eigen.val[1:2]/sum(eigen.val),4)
        axes_label <- paste(paste("axis",1:2), paste0("(", round(100* .percent_var,3)[1:2], "%)"))
        p <- get_ggplot_ind_map(.scores, axes_label, main)
        if (plot) print(p)
        invisible(p)
      },

      ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      ## Post treatment --------------------
      #' @description Update fields after optimization
      #' @param config_post a list for controlling the post-treatment
      #' @param config_optim a list for controlling the optimization during the post-treatment computations
      postTreatment = function(responses, covariates, offsets, weights, config_post, config_optim, nullModel) {

        ## species absent from the samples of a cluster (by maximum a posteriori)
        private$absent <- sapply(seq_len(self$k), function(k_)
          colSums(responses[self$memberships == k_, , drop = FALSE]) == 0)
        private$absent <- matrix(private$absent, ncol(responses), self$k,
                                 dimnames = list(colnames(responses), paste0("group_", seq_len(self$k))))

        ## restoring the full design matrix (group means + covariates)
        mu_k <- matrix(1, self$n, ncol = 1); colnames(mu_k) <- 'Intercept'
        offsets <- offsets + covariates %*% private$Theta
        for (k_ in seq.int(ncol(private$tau)))
          self$components[[k_]]$postTreatment(
            responses,
            mu_k,
            offsets,
            private$tau[,k_],
            config_post,
            config_optim,
            nullModel = nullModel
          )
      },
      ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      ## Print methods ---------------------
      #' @description User friendly print method
      show = function() {
        if (endsWith(private$covariance, "_shared"))
          cat("Poisson Lognormal mixture model with", self$k, "components and a shared", private$structure(), "covariance.\n")
        else if (endsWith(private$covariance, "_proportional"))
          cat("Poisson Lognormal mixture model with", self$k, "components and proportional", private$structure(), "covariances.\n")
        else
          cat("Poisson Lognormal mixture model with",self$k,"components and", self$vcov_model,"covariances.\n")
        cat("* Useful fields\n")
        cat("    $posteriorProb, $memberships, $mixtureParam, $group_means\n")
        cat("    $model_par, $latent, $latent_pos, $optim_par\n")
        cat("    $loglik, $BIC, $ICL, $loglik_vec, $nb_param, $criteria\n")
        cat("    $component[[i]] (a PLNfit with associated methods and fields)\n")
        cat("* Useful S3 methods\n")
        cat("    print(), coef(), sigma(), fitted(), predict() \n")
        n_absent <- sum(rowSums(self$absent_species) > 0)
        if (n_absent > 0)
          cat("*", n_absent, "species absent from at least one cluster, where their group means are",
              if (private$ridge > 0) "set by the ridge penalty:" else "not bounded below:", "see $absent_species\n")
      },
      #' @description User friendly print method
      print = function() self$show()
    ),
    active = list(
      #' @field n number of samples
      n = function() {nrow(private$tau)},
      #' @field p number of dimensions of the latent space
      p = function() {ncol(self$model_par$Theta)},
      #' @field k number of components
      k = function() {length(private$comp)},
      #' @field d number of covariates
      d = function() {nrow(private$Theta)},
      #' @field components components of the mixture (PLNfits)
      components    = function(value) {if (missing(value)) return(private$comp) else private$comp <- value},
      #' @field latent a matrix: values of the latent vector (Z in the model)
      latent = function() {private$mix_up('latent')},
      #' @field latent_pos a matrix: values of the latent position vector (Z) without covariates effects or offset
      latent_pos = function() {private$mix_up('latent_pos')},
      #' @field posteriorProb matrix ofposterior probability for cluster belonging
      posteriorProb = function(value) {if (missing(value)) return(private$tau) else private$tau <- value},
      #' @field absent_species a logical matrix, species x clusters: whether the species has no count in the samples of
      #' the cluster (assigned by maximum a posteriori). The group mean of such a species in such a cluster tends to
      #' minus infinity: the bound increases, slowly, as it decreases. `NULL` before the post-treatment.
      absent_species = function() {private$absent},
      #' @field memberships vector for cluster index
      memberships = function(value) {apply(private$tau, 1, which.max)},
      #' @field mixtureParam vector of cluster proportions
      mixtureParam  = function() {colMeans(private$tau)},
      #' @field optim_par a list with parameters useful for monitoring the optimization
      optim_par  = function() {private$monitoring},
      #' @field nb_param number of parameters in the current PLN model
      nb_param  = function() {(self$k-1) + self$p * self$d + sum(map_int(self$components, 'nb_param')) + private$nb_param_tied()},
      #' @field entropy_clustering Entropy of the variational distribution of the cluster (multinomial)
      entropy_clustering = function() {-sum(.xlogx(private$tau))},
      #' @field entropy_latent Entropy of the variational distribution of the latent vector (Gaussian)
      entropy_latent = function() {
        .5 * (sum(map_dbl(private$comp, function(component) {
          sum( component$weights * log(component$var_par$S2) )
          })) + self$n * self$p * log(2*pi*exp(1)))
      },
      #' @field entropy Full entropy of the variational distribution (latent vector + clustering)
      entropy = function() {self$entropy_latent + self$entropy_clustering},
      #' @field loglik variational lower bound of the loglikelihood
      loglik = function() {sum(self$loglik_vec)},
      #' @field pen_loglik variational lower bound of the loglikelihood minus the ridge penalty on the group means
      #' (see [PLNmixture_param()]), the objective maximized
      pen_loglik = function() {self$loglik - private$ridge_penalty()},
      #' @field loglik_vec element-wise variational lower bound of the loglikelihood
      loglik_vec = function() {
        J_ik <- sapply(private$comp, function(comp_) comp_$loglik_vec)
        J_ik[private$tau <= .Machine$double.eps] <- 0
        rowSums(private$tau * J_ik) - rowSums(.xlogx(private$tau)) + private$tau %*% log(self$mixtureParam)
        },
      #' @field BIC variational lower bound of the BIC
      BIC       = function() {self$loglik - .5 * log(self$n) * self$nb_param},
      #' @field ICL variational lower bound of the ICL (Biernacki, Celeux and Govaert, 2000): the BIC minus the
      #' entropy of the clustering. The Gaussian latent layer is integrated out, as in the bound (its entropy is part
      #' of `loglik`), as is done for the stochastic block model (Daudin, Picard and Robin, 2008).
      ICL       = function() {self$BIC - self$entropy_clustering},
      #' @field R_squared approximated goodness-of-fit criterion
      R_squared = function() {sum(self$mixtureParam * map_dbl(self$components, "R_squared"))},
      #' @field criteria a vector with loglik, BIC, ICL, and number of parameters
      criteria   = function() {data.frame(nb_param = self$nb_param, loglik = self$loglik, BIC = self$BIC, ICL = self$ICL)},
      #' @field model_par a list with the matrices of parameters found in the model (Theta, Sigma, Mu and Pi)
      model_par  = function() {list(Theta = private$Theta,
                                    Sigma = private$comp %>% map('model_par') %>% map('Sigma'),
                                    Mu = self$group_means,
                                    Pi = self$mixtureParam)},
      #' @field vcov_model character: the model used for the covariance (either "spherical", "diagonal" or "full",
      #' possibly with the suffix "_shared" when the components share their covariance matrix, or "_proportional" when
      #' their matrices are proportional)
      vcov_model = function() {private$covariance},
      #' @field fitted a matrix: fitted values of the observations (A in the model)
      fitted = function() {private$mix_up('fitted')},
      #' @field group_means a matrix of group mean vectors in the latent space.
      group_means = function() {
        self$components %>%
          map(function(C) C$model_par$Theta)  %>%
          setNames(paste0("group_", 1:self$k)) %>% as.data.frame()
      }
    )
)
