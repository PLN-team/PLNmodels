## Solves the p symmetric positive definite d x d systems H[, , j] x_j = g[, j] at once
## (H a d x d x p array, g a d x p matrix): Cholesky factorizations vectorized over the
## systems, d being small (the number of covariates).
batched_spd_solve <- function(H, g) {
  d <- dim(H)[1]
  L <- H
  for (j in seq_len(d)) {
    for (k in seq_len(j - 1)) L[j, j, ] <- L[j, j, ] - L[j, k, ]^2
    L[j, j, ] <- sqrt(L[j, j, ])
    for (i in seq_len(d - j) + j) {
      s <- L[i, j, ]
      for (k in seq_len(j - 1)) s <- s - L[i, k, ] * L[j, k, ]
      L[i, j, ] <- s / L[j, j, ]
    }
  }
  y <- g
  for (i in seq_len(d)) {
    s <- g[i, ]
    for (k in seq_len(i - 1)) s <- s - L[i, k, ] * y[k, ]
    y[i, ] <- s / L[i, i, ]
  }
  x <- y
  for (i in rev(seq_len(d))) {
    s <- y[i, ]
    for (k in seq_len(d - i) + i) s <- s - L[k, i, ] * x[k, ]
    x[i, ] <- s / L[i, i, ]
  }
  x
}

## The d x d x p array of the matrices X' diag(A[, j]) X (A n x p)
weighted_crossprods <- function(X, A) {
  d <- ncol(X)
  XX <- X[, rep(seq_len(d), d), drop = FALSE] * X[, rep(seq_len(d), each = d), drop = FALSE]
  array(crossprod(XX, A), c(d, d, ncol(A)))
}

## Minimizes sum_ij tau_A_ij exp((X Theta)_ij) - tau_Y_ij (X Theta)_ij in Theta (d x p),
## species by species (Poisson regressions with offsets log tau_A and weights): Newton's
## method, the step of each species halved until a sufficient decrease, warm-started at
## Theta.
newton_poisson_offset <- function(X, tau_A, tau_Y, Theta, maxit = 50L, tol = 1e-12) {
  d <- ncol(X); p <- ncol(tau_A)
  Theta <- unname(Theta)
  objective <- function(T) { XT <- X %*% T; colSums(tau_A * exp(XT) - tau_Y * XT) }
  f <- objective(Theta)
  for (it in seq_len(maxit)) {
    A <- tau_A * exp(X %*% Theta)
    g <- crossprod(X, A - tau_Y)
    H <- weighted_crossprods(X, A)
    for (a in seq_len(d)) H[a, a, ] <- H[a, a, ] + 1e-10
    step <- batched_spd_solve(H, g)
    decrement <- colSums(g * step)
    if (all(decrement <= tol * pmax(abs(f), 1))) break
    alpha <- rep(1, p)
    repeat {
      Theta_new <- Theta - step * rep(alpha, each = d)
      f_new <- objective(Theta_new)
      bad <- !(f_new <= f - 1e-4 * alpha * decrement) & alpha > 1e-10
      if (!any(bad)) break
      alpha[bad] <- alpha[bad] / 2
    }
    keep <- f_new <= f
    Theta[, keep] <- Theta_new[, keep]; f[keep] <- f_new[keep]
  }
  Theta
}

## Solves sum_k C_k Theta Omega_k = sum_k G_k Omega_k in Theta (d x p), the profiled M step
## of the covariate effects of a mixture with distinct full precisions (see
## PLNmixturefit$profile_covariates()), by conjugate gradient: the operator is symmetric
## positive definite. Preconditioned by the d x d block of each species,
## sum_k Omega_k[j, j] C_k, and warm-started at Theta0.
profile_theta_cg <- function(C, G, Omega, Theta0, tol = 1e-10, maxit = 500L) {
  d <- nrow(Theta0); p <- ncol(Theta0)
  op <- function(T) Reduce(`+`, Map(function(C_k, O_k) C_k %*% T %*% O_k, C, Omega))
  D  <- Reduce(`+`, Map(`%*%`, G, Omega))
  omega <- matrix(vapply(Omega, diag, numeric(p)), p, length(C))
  blocks <- array(vapply(C, as.vector, numeric(d * d)) %*% t(omega), c(d, d, p))
  precond <- function(R) batched_spd_solve(blocks, R)
  T <- unname(Theta0); R <- D - op(T); Z <- precond(R); P <- Z; rz <- sum(R * Z)
  norm_D <- sqrt(sum(D^2))
  for (it in seq_len(maxit)) {
    if (sqrt(sum(R^2)) <= tol * norm_D) break
    AP <- op(P); alpha <- rz / sum(P * AP)
    T <- T + alpha * P; R <- R - alpha * AP
    Z <- precond(R); rz_new <- sum(R * Z)
    P <- Z + (rz_new / rz) * P; rz <- rz_new
  }
  T
}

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
      ## tied covariances: one matrix shared by all components, or proportional matrices
      tied       = function() grepl("_(shared|proportional)$", private$covariance),
      structure  = function() sub("_(shared|proportional)$", "", private$covariance),
      ## a new component on weights w (tied covariances: fixed covariance, updated by the mixture)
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
      ## M step of the tied covariances Sigma_k = lambda_k D (lambda_k = 1 when shared)
      update_tied_covariances = function() {
        n_k  <- colSums(private$tau)
        full <- private$structure() == "full"
        ## weighted residual covariances (diagonal only, unless full)
        W <- lapply(seq_len(self$k), function(k) {
          tau_k <- private$tau[, k]
          comp  <- private$comp[[k]]
          S2    <- r6_private(comp)$S2
          dev   <- if (private$ridge > 0) sqrt(private$ridge) * (as.numeric(comp$model_par$B) - private$xi) else rep(0, self$p)
          if (full) crossprod(comp$latent_pos * sqrt(tau_k)) + diag(colSums(tau_k * S2), self$p) + tcrossprod(dev)
          else      colSums(tau_k * (comp$latent_pos^2 + S2)) + dev^2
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
            lambda_new <- map_dbl(W, function(W_k) sum(D_inv * W_k)) / (n_k * self$p)
            D <- shape(lambda_new)
            done <- max(abs(lambda_new - lambda) / lambda) < 1e-8
            lambda <- lambda_new
            if (done) break
          }
        }
        names_ <- colnames(r6_private(private$comp[[1]])$M)
        D_inv  <- if (full) solve(D) else diag(1 / D, self$p)
        if (!full) D <- diag(D, self$p)
        dimnames(D) <- dimnames(D_inv) <- list(names_, names_)
        for (k in seq_len(self$k)) private$comp[[k]]$update(Sigma = lambda[k] * D, Omega = D_inv / lambda[k])
      },
      ## Ridge penalty on the group means, kappa/2 sum_k (mu_k - xi)' Omega_k (mu_k - xi): kappa sets its weight,
      ## xi is the common mean the mu_k are shrunk towards (estimated). It keeps finite the means of species
      ## absent from a cluster.
      mu_k = function() do.call(rbind, lapply(private$comp, function(C) as.numeric(C$model_par$B))),
      ## precision matrix of component k, as a p x p matrix
      Omega_k = function(k) {
        Omega <- as.matrix(private$comp[[k]]$model_par$Omega)
        if (length(Omega) == 1) diag(as.numeric(Omega), self$p) else Omega
      },
      update_xi = function() {
        mu <- private$mu_k()
        Omega <- lapply(seq_len(self$k), private$Omega_k)
        ## components not fitted yet: plain mean
        if (anyNA(unlist(Omega))) Omega <- rep(list(diag(1, self$p)), self$k)
        private$xi <- if (private$structure() == "full")
          as.numeric(solve(Reduce(`+`, Omega), Reduce(`+`, Map(`%*%`, Omega, asplit(mu, 1)))))
        else {
          omega <- sapply(Omega, diag)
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
      ## A copy of the model with posterior probabilities tau and the given components: an
      ## index stands for a (deep) clone of this component of the model, the others are taken
      ## as they are. Unlike a deep clone of the model, the components replaced are not cloned.
      with_components = function(components, tau) {
        candidate <- self$clone()
        candidate$components <- lapply(components, function(component)
          if (is.numeric(component)) private$comp[[component]]$clone(deep = TRUE) else component)
        candidate$posteriorProb <- tau
        candidate
      },
      mix_up     = function(var_name) {
        private$comp %>%
          map(function(C) C$weights * eval(str2expression(paste0('C$', var_name)))) %>%
          reduce(`+`)
      },
      ## M step of the covariate effects Theta on the Poisson part of the bound, at fixed
      ## latent means M_k of the components (F_k = M_k + X Theta moves along X): separable
      ## by species, each a convex problem in dimension d, solved by Newton's method.
      optimize_covariates = function(Y, X, O){

        M  <- private$comp %>%  map("var_par") %>% map("M")
        S2 <- private$comp %>%  map("var_par") %>% map("S2")

        ## the posterior probabilities are fixed: sum_k tau_k * A_k and the weighted counts are
        ## computed once (no n x n matrix, one exp per evaluation)
        tau_A <- Reduce(`+`, lapply(seq_along(M), function(k) private$tau[, k] * exp(O + M[[k]] + .5 * S2[[k]])))
        tau_Y <- rowSums(private$tau) * Y
        private$Theta[] <- newton_poisson_offset(X, tau_A, tau_Y, private$Theta)
        invisible(private$Theta)
      },
      ## M step of the covariate effects Theta, profiled as B in PLN. The Poisson part of the
      ## bound only depends on the full latent means F_k = M_k + X Theta of the components;
      ## at fixed F_k, Theta and the group means mu_k (ridge included) maximize the Gaussian
      ## part, sum_k sum_i tau_ik (F_ik - mu_k - Theta' x_i)' Omega_k (F_ik - mu_k - Theta' x_i)
      ## + kappa sum_k (mu_k - xi)' Omega_k (mu_k - xi), in closed form. The latent means of
      ## the components are then shifted by X (Theta_old - Theta), which leaves F_k unchanged.
      ## A step on Theta at fixed M_k alone (optimize_covariates) zigzags: Theta and M_k enter
      ## the Poisson part the same way. The two steps are chained in optimize().
      profile_covariates = function(X) {
        K <- self$k; p <- self$p; d <- ncol(X)
        tau <- private$tau; kappa <- private$ridge
        xi  <- if (kappa > 0 && !is.null(private$xi)) private$xi else rep(0, p)
        XTheta <- X %*% private$Theta
        F <- lapply(private$comp, function(C) r6_private(C)$M + XTheta)
        Omega <- lapply(seq_len(K), private$Omega_k)
        ## components not fitted yet: identity
        if (anyNA(unlist(Omega))) Omega <- rep(list(diag(1, p)), K)
        ## mu_k(Theta) = a_k - b_k' X Theta, a_k = (tau_k' F_k + kappa xi) / n_k, b_k = tau_k / n_k
        n_k <- colSums(tau) + kappa
        a   <- lapply(seq_len(K), function(k) (crossprod(tau[, k], F[[k]]) + kappa * xi) / n_k[k])
        Xt  <- lapply(seq_len(K), function(k) crossprod(X, tau[, k]))
        ## normal equations: sum_k C_k Theta Omega_k = sum_k G_k Omega_k
        C <- lapply(seq_len(K), function(k) crossprod(X, tau[, k] * X) - tcrossprod(Xt[[k]]) / n_k[k])
        G <- lapply(seq_len(K), function(k) crossprod(X, tau[, k] * sweep(F[[k]], 2, a[[k]])))
        Theta <- if (private$structure() != "full") {
          ## diagonal precisions: one d x d system per species
          omega <- matrix(vapply(Omega, diag, numeric(p)), p, K)
          H <- array(vapply(C, as.vector, numeric(d * d)) %*% t(omega), c(d, d, p))
          batched_spd_solve(H, Reduce(`+`, Map(function(G_k, k) G_k * rep(omega[, k], each = d), G, seq_len(K))))
        } else if (K == 1 || private$tied()) {
          ## proportional precisions Omega_k = c_k Omega_1: Omega_1 cancels
          c_k <- vapply(Omega, function(O) sum(diag(O)), 0) / sum(diag(Omega[[1]]))
          solve(Reduce(`+`, Map(`*`, C, c_k)), Reduce(`+`, Map(`*`, G, c_k)))
        } else {
          profile_theta_cg(C, G, Omega, private$Theta)
        }
        Theta <- matrix(Theta, d, p)
        ## shift the latent means, set the group means to their optimum
        shift <- X %*% (Theta - private$Theta)
        for (k in seq_len(K)) {
          B_k <- r6_private(private$comp[[k]])$B
          B_k[] <- a[[k]] - crossprod(Xt[[k]], Theta) / n_k[k]
          private$comp[[k]]$update(M = r6_private(private$comp[[k]])$M - shift, B = B_k)
        }
        dimnames(Theta) <- dimnames(private$Theta)
        private$Theta <- Theta
        invisible(Theta)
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
            ## a step along X at fixed residuals (Poisson part), then at fixed full
            ## latent means (Gaussian part, profiled): each alone zigzags
            private$optimize_covariates(responses, covariates, offsets_)
            private$profile_covariates(covariates)
            offsets <- offsets_ + covariates %*% private$Theta
          }
          ## UPDATE THE RIDGE CENTER, THE TIED COVARIANCES AND THE COMPONENTS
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

          ## Assess convergence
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
        tau <- cbind(private$tau, 0)
        tau[moved, self$k + 1] <- tau[moved, k_]
        tau[moved, k_] <- 0
        tau <- .check_boundaries(tau)
        components <- as.list(seq_len(self$k))
        components[[k_]] <- private$new_component(responses, offsets, tau[, k_], control)
        components[[self$k + 1]] <- private$new_component(responses, offsets, tau[, self$k + 1], control)
        private$with_components(components, tau)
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
        tau <- private$tau
        tau[, i] <- tau[, i] + tau[, j]
        tau <- tau[, -j, drop = FALSE]
        components <- as.list(seq_len(self$k))[-j]
        components[[i]] <- private$new_component(responses, offsets, tau[, i], control)
        private$with_components(components, tau)
      },
      #' @description The model without its empty components (to which no sample is assigned),
      #' or the model itself if it has none.
      #' @return a [`PLNmixturefit`]
      prune = function() {
        live <- sort(unique(self$memberships))
        if (length(live) == self$k) return(self)
        tau <- private$tau[, live, drop = FALSE]
        private$with_components(as.list(live), .check_boundaries(tau / rowSums(tau)))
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
      p = function() {ncol(private$Theta)},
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
      #' the cluster (assigned by maximum a posteriori). The group mean of such a species in such a cluster is only
      #' determined by the ridge penalty (see [PLNmixture_param()]). `NULL` before the post-treatment.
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
          sum( component$weights * log(r6_private(component)$S2) )
          })) + self$n * self$p * log(2*pi*exp(1)))
      },
      #' @field entropy Full entropy of the variational distribution (latent vector + clustering)
      entropy = function() {self$entropy_latent + self$entropy_clustering},
      #' @field loglik variational lower bound of the loglikelihood
      loglik = function() {sum(self$loglik_vec)},
      #' @field pen_loglik variational lower bound of the loglikelihood minus the ridge penalty, the objective maximized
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
