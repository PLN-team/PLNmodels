available_algorithms_nlopt <- c("CCSAQ", "MMA", "LBFGS", "VAR1", "VAR2")
available_algorithms_torch <- c("RPROP", "RMSPROP", "ADAM", "ADAGRAD")

## Number of workers: getOption("mc.cores"), but a single one on Windows, where mclapply() cannot
## fork (it stops when mc.cores > 1)
n_workers <- function() {
  if (.Platform$OS.type == "windows") 1L else getOption("mc.cores", 1L)
}

## lapply() on n_workers() workers (parallel::mclapply), the tasks dispatched one by one
## (they have very different costs) in the order given, or split in advance among the workers with
## `preschedule = TRUE` (many tasks of similar cost); sequential with a single task or worker.
## A worker runs its task sequentially (no nested forks), and its errors are raised. With
## `seeds = TRUE`, each task draws its random numbers from its own seed, drawn beforehand: the
## results do not depend on the number of workers (the random state of the session is restored
## after each task when sequential).
parallel_lapply <- function(X, FUN, seeds = FALSE, preschedule = FALSE) {
  cores <- n_workers()
  if (seeds) {
    task_seeds <- sample.int(.Machine$integer.max, length(X))
    FUN_ <- FUN
    FUN <- function(x, i) {
      ## (a forked worker has no .Random.seed: parallel removes it)
      old_seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
      if (!is.null(old_seed)) on.exit(assign(".Random.seed", old_seed, envir = globalenv()))
      set.seed(task_seeds[i])
      FUN_(x)
    }
  } else {
    FUN_ <- FUN
    FUN <- function(x, i) FUN_(x)
  }
  if (length(X) < 2 || cores < 2) return(Map(FUN, X, seq_along(X)))
  out <- parallel::mclapply(seq_along(X), function(i) {
    options(mc.cores = 1L)
    FUN(X[[i]], i)
  }, mc.cores = min(cores, length(X)), mc.preschedule = preschedule)
  names(out) <- names(X)
  failed <- vapply(out, inherits, TRUE, "try-error")
  if (any(failed)) stop(attr(out[[which(failed)[1]]], "condition"))
  out
}

## Parallel optimization of R6 fits, the most expensive first. A worker sends back the fields of
## its fit (its data), not the R6 object, whose methods weigh much more than the data of a small
## fit (about 170 KB per object, several per mixture); the parent copies them into its object.
optimize_in_parallel <- function(models, optimize_one, cost = rep(1, length(models))) {
  if (length(models) < 2 || n_workers() < 2) {
    lapply(models, optimize_one)
    return(models)
  }
  ord <- order(cost, decreasing = TRUE)
  fields <- parallel_lapply(models[ord], function(model) {
    optimize_one(model)
    r6_fields(model)
  })
  Map(r6_set_fields, models[ord], fields)
  models
}

## The fields (non-function, non-active bindings) of an R6 object, public and private, those of
## the R6 objects it holds (directly or in a list) included
r6_fields <- function(object) {
  pack <- function(value) {
    if (inherits(value, "R6")) list(.r6_fields = r6_fields(value))
    else if (holds_r6(value)) lapply(value, pack)
    else value
  }
  lapply(r6_envs(object), function(env) {
    names_ <- setdiff(ls(env, all.names = TRUE), ".__enclos_env__")
    names_ <- names_[!vapply(names_, bindingIsActive, TRUE, env)]
    values <- mget(names_, envir = env)
    lapply(values[!vapply(values, is.function, TRUE)], pack)
  })
}

## Copy fields given by r6_fields() into an R6 object with the same structure
r6_set_fields <- function(object, fields) {
  unpack <- function(old, new) {
    if (is.list(new) && identical(names(new), ".r6_fields")) r6_set_fields(old, new$.r6_fields)
    else if (holds_r6(old)) Map(unpack, old, new)
    else new
  }
  envs <- r6_envs(object)
  for (e in names(fields))
    for (name in names(fields[[e]]))
      assign(name, unpack(get(name, envs[[e]]), fields[[e]][[name]]), envir = envs[[e]])
  invisible(object)
}

r6_envs <- function(object) {
  Filter(Negate(is.null), list(self = object, private = object$.__enclos_env__$private))
}

## Private fields of an R6 fit, for reads inside the package where an active binding
## would compute more than needed (var_par also computes sqrt(S2))
r6_private <- function(object) object$.__enclos_env__$private

holds_r6 <- function(value) {
  is.list(value) && !is.object(value) && length(value) > 0 && any(vapply(value, inherits, TRUE, "R6"))
}

## Scale the columns of X to (at most) unit norm, for the conditioning of the
## optimizers: X_sc %*% (scales * B) = X %*% B, so the model is unchanged
normalize_covariates <- function(X) {
  scales <- pmax(sqrt(colSums(X^2)), 1)
  list(X_sc = sweep(X, 2, scales, "/"), scales = scales)
}

## X with a constant column first, unless its columns already span the constant
with_constant <- function(X) {
  if (qr(cbind(1, X))$rank > qr(X)$rank) cbind("(Intercept)" = 1, X) else X
}

## Ridge penalty on B (builtin backend): kappa and xi put on the scale of the normalized covariates
ridge_config <- function(config, nrm, p, backend) {
  if (is.null(config$ridge_kappa) || all(config$ridge_kappa == 0)) {
    config$ridge_kappa <- config$ridge_xi <- NULL
    return(config)
  }
  if (!identical(backend, "builtin"))
    stop("a ridge penalty on the regression coefficients needs the builtin backend.", call. = FALSE)
  d <- length(nrm$scales)
  stopifnot(length(config$ridge_kappa) %in% c(1, d), all(config$ridge_kappa >= 0))
  xi <- if (is.null(config$ridge_xi)) matrix(0, d, p) else matrix(config$ridge_xi, d, p)
  config$ridge_kappa <- rep_len(config$ridge_kappa, d) / nrm$scales^2
  config$ridge_xi    <- xi * nrm$scales
  config
}

## Residual covariance of a PLN or ZIPLN fit, the matrix the graphical Lasso
## is applied to: (M - XB)'W(M - XB) / sum(w) + diag of the mean variances S2
residual_covariance <- function(fit, X, w = rep(1, nrow(X))) {
  R <- fit$var_par$M - X %*% fit$model_par$B
  S <- crossprod(sqrt(w) * R) / sum(w)
  diag(S) <- diag(S) + colSums(w * fit$var_par$S2) / sum(w)
  S
}

## Penalty matrix of the graphical Lasso: penalty * weights, times
## sqrt(S_ii S_jj) on the correlation scale (graphical Lasso on the correlations).
## Network fits pass the residual covariance of their starting point, so that the
## penalty, hence the criterion maximized by the alternating loop, is fixed along
## the fit (#203)
glasso_penalty <- function(penalty, weights, S, scale = "covariance", scale_min = NULL) {
  rho <- penalty * weights
  if (identical(scale, "correlation")) rho <- rho * tcrossprod(penalty_scale_of(S, scale_min))
  rho
}

## Scale of the correlation-scale penalty: sqrt(S_ii), bounded below by
## `scale_min` (see ratchet_scale_min())
penalty_scale_of <- function(S, scale_min = NULL) {
  s <- sqrt(diag(as.matrix(S)))
  if (!is.null(scale_min)) s <- pmax(s, scale_min)
  s
}

## Lower bound on the scale of the penalty of the next fit along the path, from
## the scale `s` of the current fit (config_optim$scale_ratchet): `s` for the
## species whose latent variance (s^2) exceeds `threshold`, none for the others.
## Recomputed at the start of each fit, the scale lags behind a latent variance
## that grows during the fit: a semi-degenerate species (often absent but abundant
## when present) then alternates between a hub and an isolated node from one
## penalty to the next, and the criteria oscillate along the path (oaks,
## inst/simus_PLNnetwork/scale_ratchet/). Once over the threshold, the scale of a
## species never decreases. Not for all species: those with many zeros fluctuate
## along the path of ZIPLNnetwork, and keeping their maximum degrades its networks.
## Species whose scale jumped during a fit (config_optim$scale_refit): scale at the
## end above 1.5 times the scale used, and latent variance above `threshold`. The
## ratchet (ratchet_scale_min()) is still needed: in simulations, refitting alone
## leaves the scale of a species fall back after its jump, and the species turns
## into a hub again later along the path
## (inst/simus_PLNnetwork/scale_ratchet/, December 2026)
scale_jumps <- function(optim_par, threshold = NULL, factor = 1.5) {
  s <- optim_par$scale; s_end <- optim_par$end_scale
  if (is.null(s) || is.null(s_end)) return(FALSE)
  if (is.null(threshold)) threshold <- 0
  s_end^2 > threshold & s_end > factor * s
}

ratchet_scale_min <- function(s, threshold = NULL) {
  if (is.null(s)) return(NULL) # covariance scale
  if (is.null(threshold)) threshold <- 0
  ifelse(s^2 > threshold, s, 0)
}

## Penalty weights of a network fit: all ones by default, symmetric and
## nonnegative, with a null diagonal unless the diagonal is penalized
check_penalty_weights <- function(weights, p, penalize_diagonal) {
  if (is.null(weights)) weights <- matrix(1, p, p)
  stopifnot(isSymmetric(weights), all(weights >= 0))
  if (!penalize_diagonal) diag(weights) <- 0
  weights
}

check_latent_floor <- function(latent_floor) {
  if (!is.null(latent_floor))
    stopifnot("latent_floor must be NULL or a positive number" =
                is.numeric(latent_floor) && length(latent_floor) == 1L && !is.na(latent_floor) && latent_floor > 0)
}

## Network in the latent space encoded by a precision matrix: its support, the
## precision matrix itself or the partial correlations
#' @importFrom Matrix Matrix
.latent_network <- function(Omega, type = c("partial_cor", "support", "precision")) {
  net <- switch(
    match.arg(type),
    "support"     = 1 * (Omega != 0 & !diag(TRUE, ncol(Omega))),
    "precision"   = Omega,
    "partial_cor" = {
      tmp <- -Omega / tcrossprod(sqrt(diag(Omega))); diag(tmp) <- 1
      tmp
    }
  )
  ## sparse encoding: igraph::graph_from_adjacency_matrix fails on dsyMatrix objects
  Matrix(net, sparse = TRUE)
}

## Penalties given by the user while the scale was left to its default,
## "correlation" (it was "covariance" until 1.3.2): the user is told. Penalties
## above 1 are taken as penalties on the covariance scale and divided by the
## ratio of the penalties giving the empty network on each scale.
explicit_penalties_on_correlation_scale <- function(penalties, S = NULL, call = NULL) {
  revert <- "Set {.code penalty_scale = \"covariance\"} in the control parameters to get the former behavior back, or {.code penalty_scale = \"correlation\"} to keep the penalties as they are, without this message."
  if (any(penalties > 1)) {
    if (is.null(S)) {
      cli::cli_warn(c(
        "!" = "A penalty above 1 was given, while the penalty now applies on the correlation scale by default, where it lies between 0 and 1: the network will be empty.",
        "i" = revert), call = call)
    } else {
      off <- upper.tri(S)
      ratio <- max(abs(S[off])) / max(abs((S / tcrossprod(sqrt(diag(S))))[off]))
      cli::cli_warn(c(
        "!" = "Penalties above 1 were given, while the penalty now applies on the correlation scale by default, where it lies between 0 and 1.",
        "i" = "They are taken as penalties on the covariance scale, the default until version 1.3.2, and divided by {signif(ratio, 3)}, so that the penalty giving the empty network on one scale gives it on the other.",
        "i" = revert), call = call)
      penalties <- penalties / ratio
    }
  } else {
    cli::cli_inform(c(
      "i" = "The penalty now applies on the correlation scale by default: the penalties given are taken as such, between 0 and 1. Until version 1.3.2 they were on the covariance scale.",
      "i" = revert), .frequency = "once", .frequency_id = "PLNmodels_penalty_scale")
  }
  penalties
}

## Variational lower bound of each sample of a PLN model with precision matrix
## Omega (as DenseOmegaImpl::final_loglik in src/covariance_pln.h); Z = O + M,
## A = exp(Z + S2 / 2) and R = M - X B can be given when already at hand
elbo_fixed_precision <- function(Y, X, O, B, M, S2, Omega, log_factorial = .logfactorial(Y),
                                 Z = O + M, A = exp(Z + .5 * S2), R = M - X %*% B) {
  Omega <- as.matrix(Omega)
  if (anyNA(Y)) {  # missing counts: left out of the Poisson part
    A <- mask_missing(A, Y); log_factorial[is.na(Y)] <- .logfactorial(0); Y <- fill_missing(Y)  # as in C++
  }
  rowSums(Y * Z - A + .5 * log(S2) - log_factorial) +
    .5 * as.numeric(determinant(Omega, logarithm = TRUE)$modulus) -
    .5 * rowSums((R %*% Omega) * R) - .5 * as.vector(S2 %*% diag(Omega)) + .5 * ncol(Y)
}

## Optimal variational variance of a cell given its variational mean: the root
## in s of 1/s - omega - weight * exp(z + s/2), with z = O + M, omega the diagonal
## of the precision matrix and weight = 1 (PLN) or 1 - R (ZIPLN). In u = log(s),
## it is the root of u + log(omega + weight * exp(z + exp(u)/2)), increasing and
## convex: Newton's method from the upper bound s = 1/omega decreases to it.
optimal_variational_variance <- function(z, omega, weight = 1) {
  log_omega <- log(omega)
  u <- -log_omega + 0 * (z + weight)
  for (k in seq_len(100)) {
    s <- exp(u)
    d <- log(weight) + z + s / 2 - log_omega
    step <- (u + log_omega + pmax(d, 0) + log1p(exp(-abs(d)))) / (1 + .5 * s * stats::plogis(d))
    u <- u - step
    if (all(abs(step) < 1e-10, na.rm = TRUE)) break
  }
  exp(u)
}

## Projection of the output of a VE step (`optim_out`, from the optimizer of a
## PLNfit_fixedcov) on the constraint M >= log(floor) - O, for the species
## flagged in `species`: the means below the bound are set to it, their
## variational variance to its optimum given M, and B, Z, A and the lower bound
## are updated accordingly. Sigma is dropped from the output when the bound is
## active (the caller takes it from the graphical Lasso). `log_factorial` (log(Y!),
## cell by cell) can be given to avoid computing it at each call.
project_latent_floor <- function(optim_out, data, Omega, floor, species = rep(TRUE, ncol(data$Y)),
                                 log_factorial = .logfactorial(data$Y)) {
  optim_out$n_floor <- 0L
  optim_out$at_floor <- rep(FALSE, ncol(data$Y))
  cols <- which(species)
  if (length(cols) == 0L) return(optim_out)
  bound <- log(floor) - data$O[, cols, drop = FALSE]
  below <- which(optim_out$M[, cols, drop = FALSE] < bound)
  optim_out$n_floor <- length(below)
  if (length(below) == 0L) return(optim_out)
  ## species and linear index, in the n x p matrices, of the cells below the bound
  n <- nrow(data$Y)
  j <- cols[(below - 1L) %/% n + 1L]
  optim_out$at_floor[j] <- TRUE
  cells <- (below - 1L) %% n + 1L + (j - 1L) * n
  optim_out$M[cells] <- bound[below]
  ## at the bound O + M = log(floor): the optimal variance only depends on the species
  s2 <- optimal_variational_variance(rep(log(floor), ncol(data$Y)), diag(as.matrix(Omega)))
  optim_out$S2[cells] <- s2[j]
  w <- data$w
  optim_out$B <- solve(crossprod(data$X, w * data$X), crossprod(data$X, w * optim_out$M))
  optim_out$Z[cells] <- data$O[cells] + optim_out$M[cells]
  optim_out$A[cells] <- exp(optim_out$Z[cells] + .5 * optim_out$S2[cells])
  optim_out$Ji <- elbo_fixed_precision(data$Y, data$X, data$O, optim_out$B, optim_out$M, optim_out$S2, Omega,
                                       log_factorial, Z = optim_out$Z, A = optim_out$A,
                                       R = optim_out$M - data$X %*% optim_out$B)
  optim_out$Sigma <- NULL
  optim_out
}

## Latent variance above which a species is reported as degenerate
latent_variance_threshold <- function() {
  getOption("PLNmodels.latent_variance_threshold", 100)
}

## Names (indices if unnamed) of the species flagged in a logical vector
flagged_species <- function(flagged, names = NULL) {
  if (is.null(flagged)) return(character(0))
  if (is.null(names)) names <- as.character(seq_along(flagged))
  names[which(flagged)]
}

## Species whose latent variance is above the threshold, from the latent
## covariance matrix of a fit
degenerate_species <- function(Sigma) {
  if (!is.numeric(Sigma) && !inherits(Sigma, "Matrix")) return(character(0))
  flagged_species(diag(as.matrix(Sigma)) > latent_variance_threshold(), colnames(Sigma))
}

## Warn, once, about the species with a degenerate latent variance in a fit or
## in the fits of a collection
warn_degenerate_species <- function(fits, call = rlang::caller_env()) {
  if (!is.list(fits)) fits <- list(fits)
  ## the latent floor keeps the variance of a floored species under the threshold: such a
  ## species is degenerate if the floor still holds some of its cells at the end of the fit
  ## (not if its variance only crossed the threshold during the optimization)
  degenerate <- lapply(fits, function(fit) {
    held <- fit$optim_par$at_floor
    held <- if (is.null(held)) character(0) else flagged_species(held, colnames(as.matrix(fit$model_par$Omega)))
    union(fit$degenerate_species, held)
  })
  species <- unique(unlist(degenerate))
  if (length(species) == 0) return(invisible(character(0)))
  n_fits  <- sum(lengths(degenerate) > 0)
  scales  <- unlist(lapply(fits, function(fit) fit$penalty_scale))
  network <- length(scales) > 0
  cli::cli_warn(
    c(
      "!" = "{length(species)} species {?is/are} degenerate{if (length(fits) > 1) paste0(', in ', n_fits, ' of the ', length(fits), ' models')}: {.val {species}}.",
      "i" = if (network)
        "Their zeros are fitted by latent means going to minus infinity: their latent variance exceeds {latent_variance_threshold()}, or is held by the latent floor (see {.arg latent_floor} in {.fn PLNnetwork_param})."
      else
        "Their zeros are fitted by latent means going to minus infinity: their latent variance exceeds {latent_variance_threshold()}.",
      "i" = if (network && any(scales != "correlation"))
        "With a penalty on the covariance scale, such a species ends up connected to most of the others: these edges are artefacts, and should not be interpreted. A penalty on the correlation scale removes them (see {.arg penalty_scale} in {.fn PLNnetwork_param}).",
      "i" = "This happens to species that are often absent but abundant when present, notably those absent from a whole group of samples: adding the covariate that explains the absences helps for these (see {.fn structural_zeros}).",
      "i" = if (network)
        "See the fields {.field degenerate_species} and {.field floored_species} of a fit, and {.code options(PLNmodels.latent_variance_threshold = )} to change the threshold."
      else
        "See the field {.field degenerate_species} of the fit, and {.code options(PLNmodels.latent_variance_threshold = )} to change the threshold."
    ),
    call = call
  )
  invisible(species)
}

## Warn, once, about the fits of a network collection stopped by maxit_out
## before convergence (failed fits are reported on their own)
warn_unconverged_fits <- function(fits, call = rlang::caller_env()) {
  stopped <- vapply(fits, function(fit)
    isFALSE(fit$optim_par$converged) && is.null(fit$optim_par$failure), logical(1))
  if (!any(stopped)) return(invisible(NULL))
  penalties <- vapply(fits[stopped], function(fit) fit$penalty, numeric(1))
  cli::cli_warn(
    c(
      "!" = "{sum(stopped)} of the {length(fits)} fits stopped at the maximal number of iterations ({.arg maxit_out}) before convergence, for penalties {.val {signif(penalties, 3)}}.",
      "i" = "Their criteria may be irregular along the penalty path. Increase {.arg maxit_out} in {.arg config_optim}; non-converged fits are circled in {.code plot()}, and their iterations are shown by {.code plot(type = \"diagnostic\")}."
    ),
    class = "PLNmodels_unconverged_fits",
    call = call
  )
  invisible(penalties)
}

config_default_nlopt <-
  list(
    algorithm     = "CCSAQ",
    backend       = "nlopt",
    maxeval       = 10000  ,
    ftol_rel      = 1e-8   ,
    xtol_rel      = 1e-6   ,
    ftol_abs      = 0.0    ,
    xtol_abs      = 0.0    ,
    maxtime       = -1     ,
    profiled      = TRUE   # PLN with full covariance only, see PLN_param()
  )


config_default_builtin <-
  list(
    algorithm           = "NEWTON",
    backend             = "builtin",
    maxeval             = 10000,
    ftol_in             = 1e-8,
    maxit_em            = 200,
    ftol_em             = 1e-8
  )

## builtin backend of PLN, PLNLDA and of the components of PLNmixture: EM loop accelerated
## by SQUAREM, loose VE steps, convergence tests on the bound with its constants (see the
## benchmarks in inst/benchmark/pln_builtin)
config_default_builtin_pln <-
  list(
    algorithm           = "NEWTON",
    backend             = "builtin",
    maxeval             = 10000,
    ftol_in             = 1e-4,
    maxit_em            = 1000,
    ftol_em             = 1e-7,
    accelerate          = TRUE,
    objective_constant  = TRUE
  )


# PLNPCA builtin backend: its tuning keys are added by PLNPCA_param()
config_default_plnpca <-
  list(
    backend = "builtin"
  )

config_default_torch <-
  list(
    algorithm     = "RPROP",
    backend       = "torch",
    num_epoch     = 1000   ,
    num_batch     = 1      ,
    ftol_rel      = 1e-8   ,
    lr            = 0.1    ,
    momentum      = 0.05   ,
    weight_decay  = 0      ,
    step_sizes    = c(1e-3, 50),
    etas          = c(0.5, 1.2),
    centered      = FALSE,
    trace         = 1,
    device        = "cpu"
  )

## Optimizer config: the defaults of the backend, then the model-specific
## defaults `extra`, then the values given by the user
make_config_optim <- function(backend, config_optim, trace,
                              builtin_default = config_default_builtin,
                              extra = list()) {
  if (backend == "torch")
    message("torch backend is experimental: may converge to suboptimal solutions or fail on some datasets.")
  config_opt <- if (backend == "nlopt") {
    stopifnot(config_optim$algorithm %in% available_algorithms_nlopt)
    config_default_nlopt
  } else if (backend == "torch") {
    stopifnot(config_optim$algorithm %in% available_algorithms_torch)
    config_default_torch
  } else {
    builtin_default
  }
  config_opt$trace <- trace
  config_opt[names(extra)] <- extra
  config_opt[names(config_optim)] <- config_optim
  config_opt
}

## Post-treatment configuration: the defaults of the model, overridden by the user's entries
make_config_post <- function(default, config_post, trace) {
  default[names(config_post)] <- config_post
  default$trace <- trace
  default
}

## The control of a model function is the list returned by its *_param() function
check_control <- function(control, param_fun) {
  if (!inherits(control, "PLNmodels_param"))
    stop("The fit is controlled by the list returned by ", param_fun, "(): replace 'list(my_arg = xx)' by ",
         param_fun, "(my_arg = xx), see the documentation of ", param_fun, "().", call. = FALSE)
}

## Deprecation of the variational Fisher variance of B, once per session
warn_variational_var <- function() {
  if (isTRUE(getOption("PLNmodels.variational_var_warned"))) return(invisible())
  options(PLNmodels.variational_var_warned = TRUE)
  warning("`variational_var = TRUE` is deprecated: the variational Fisher information severely ",
          "underestimates the variance of B. Use `sandwich_var = TRUE` and `standard_error(type = \"sandwich\")`.",
          call. = FALSE)
}

config_post_default_PLN <-
  list(
    jackknife       = FALSE,
    bootstrap       = 0L,
    rsquared        = TRUE,
    variational_var = FALSE,
    sandwich_var    = FALSE
  )

config_post_default_PLNLDA <- config_post_default_PLNPCA <-
  config_post_default_PLNmixture <- config_post_default_PLN

config_post_default_PLNnetwork <- config_post_default_PLN
config_post_default_PLNnetwork$rsquared <- FALSE

.xlogx <- function(x) ifelse(x < .Machine$double.eps, 0, x*log(x))

.softmax <- function(x) {
  b <- max(x)
  exp(x - b) / sum(exp(x - b))
}


.check_boundaries <- function(x, zero = .Machine$double.eps) {
  x[is.nan(x)] <- zero
  x[x > 1 - zero] <- 1 - zero
  x[x <     zero] <-     zero
  x
}

## Data and variational parameters as torch tensors, S2 replaced by its logarithm psi (unconstrained)
torch_tensors <- function(data, params, config) {
  if (config$trace > 1) message("optimizing with device: ", config$device)
  data <- lapply(data, torch_tensor, dtype = torch_float32(), device = config$device)
  params$psi <- log(params$S2)
  params$S2  <- NULL
  params <- lapply(params, torch_tensor, dtype = torch_float32(), requires_grad = TRUE, device = config$device)
  list(data = data, params = params)
}

## Stochastic gradient descent of loss_fn(index) on mini-batches of the n_obs samples, the tensors
## in params updated in place; stops when the relative change of the loss between two epochs
## falls below ftol_rel (status 3) or after num_epoch epochs (status 5).
torch_minimize <- function(params, loss_fn, n_obs, config, param_fun) {
  optimizer <- switch(config$algorithm,
    "RPROP"   = optim_rprop(params,   lr = config$lr, etas = config$etas, step_sizes = config$step_sizes),
    "RMSPROP" = optim_rmsprop(params, lr = config$lr, weight_decay = config$weight_decay, momentum = config$momentum, centered = config$centered),
    "ADAM"    = optim_adam(params,    lr = config$lr, weight_decay = config$weight_decay),
    "ADAGRAD" = optim_adagrad(params, lr = config$lr, weight_decay = config$weight_decay)
  )
  status     <- 5
  batch_size <- floor(n_obs / config$num_batch)
  objective  <- double(config$num_epoch + 1)
  for (iterate in seq_len(config$num_epoch)) {
    permute <- torch_tensor(sample.int(n_obs), dtype = torch_long(), device = config$device)
    for (batch_idx in seq_len(config$num_batch)) {
      index <- permute[(batch_size * (batch_idx - 1) + 1):(batch_idx * batch_size)]
      optimizer$zero_grad()
      loss <- loss_fn(index)
      loss$backward()
      optimizer$step()
    }
    objective[iterate + 1] <- loss$item()
    if (!is.finite(objective[iterate + 1]))
      stop(sprintf("The ELBO diverged during the optimization procedure.\nConsider using:\n* a different optimizer (current optimizer: %s)\n* a smaller learning rate (current rate: %.3f)\nwith `control = %s(backend = 'torch', config_optim = list(algorithm = ..., lr = ...))`",
                   config$algorithm, config$lr, param_fun))
    delta_f <- abs(objective[iterate] - objective[iterate + 1]) / abs(objective[iterate + 1])
    if (config$trace > 1 && (iterate %% 50 == 1))
      cat("\niteration: ", iterate, "objective", objective[iterate + 1], "delta_f", round(delta_f, 6))
    if (delta_f < config$ftol_rel) {
      status <- 3
      break
    }
  }
  list(objective = objective[seq_len(iterate) + 1], iterations = iterate, status = status)
}

.logfactorial_torch <- function(n){
  n[n == 0] <- 1 ## 0! = 1!
  n*torch_log(n) - n + torch_log(8*torch_pow(n,3) + 4*torch_pow(n,2) + n + 1/30)/6 + torch_log(pi)/2
}

.logfactorial <- function(n) { # Ramanujan's formula
  n[which(n == 0)] <- 1 ## 0! = 1! (missing counts stay NA)
  n*log(n) - n + log(8*n^3 + 4*n^2 + n + 1/30)/6 + log(pi)/2
}

as_indicator <- function(clustering) {
  K <- length(unique(clustering))
  N  <- length(clustering)
  Z <- matrix(0, N, K)
  Z[cbind(seq.int(N), clustering)] <- 1
  Z
}

## Poisson log-likelihood of the observed counts (the missing ones are left out)
logLikPoisson <- function(responses, lambda, weights = rep(1, nrow(responses))) {
  observed <- !is.na(responses)
  Y0 <- fill_missing(responses)
  expl <- exp(lambda); expl[!observed] <- 0
  Yl <- Y0 * lambda;   Yl[!observed] <- 0   # (0 * log(0) is NaN: left out by na.rm)
  loglik <- rowSums(Yl, na.rm = TRUE) - rowSums(expl) - rowSums(.logfactorial(Y0))
  loglik <- sum(loglik * weights)
  loglik
}

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
## MISSING COUNTS
## Missing counts (NA in Y) are assumed missing at random: the Poisson part of the
## bound only sees the observed cells, the Gaussian part keeps the whole latent
## vector. The C++ optimizers detect them (see PlnData in src/utils.h); the R
## code computing the bound or its derivatives uses the helpers below.

## 0/1 matrix of the observed counts, NULL if none is missing
observed_mask <- function(Y) if (anyNA(Y)) 1 * !is.na(Y) else NULL

## Counts with the missing ones set to 0
fill_missing <- function(Y) {
  if (anyNA(Y)) Y[is.na(Y)] <- 0
  Y
}

## Expected counts seen by the bound: A on the observed cells, 0 on the missing ones
mask_missing <- function(A, Y) {
  if (anyNA(Y)) A[is.na(Y)] <- 0
  A
}

## Message, once per session, when the counts given to a model have missing values.
## The flag is checked before cli formats the message, which costs ~30 ms per call
## even when the message is suppressed.
.missing_counts_informed <- new.env(parent = emptyenv())
inform_missing <- function(Y) {
  if (!anyNA(Y) || isTRUE(.missing_counts_informed$done)) return(invisible())
  .missing_counts_informed$done <- TRUE
  cli::cli_inform(c(
    "i" = "{sum(is.na(Y))} missing count{?s} ({.val NA}, {round(100 * mean(is.na(Y)), 1)}% of the cells): assumed missing at random, left out of the likelihood.",
    "i" = "Their expected values are in {.code fitted()}."))
}

## Design matrix and offsets (n x p) of new data, for a formula without response (the responses
## are given apart, and their missing values would drop rows of the model frame)
new_design <- function(formula, newdata, xlevels, p) {
  O <- model.offset(model.frame(formula, newdata))
  list(X = model.matrix(formula, newdata, xlev = xlevels),
       O = matrix(if (is.null(O)) 0 else O, nrow(newdata), p))
}

## Stop for the models that do not handle missing counts yet
stop_if_missing <- function(Y, model, call = rlang::caller_env()) {
  if (anyNA(Y))
    cli::cli_abort(c(
      "{.fn {model}} does not handle missing counts yet: {sum(is.na(Y))} {.val NA} in the counts.",
      "i" = "Remove or impute them, e.g. with {.code fitted(PLN(...))}."), call = call)
}

#' @importFrom stats glm.fit glm.control
nullModelPoisson <- function(responses, covariates, offsets, weights = rep(1, nrow(responses))) {
  B <- do.call(cbind, parallel_lapply(seq_len(ncol(responses)), function(j) {
    obs <- !is.na(responses[, j])   # observed counts only
    coefficients(suppressWarnings(
      glm.fit(covariates[obs, , drop = FALSE], responses[obs, j], weights = weights[obs],
        offset = offsets[obs, j], family = stats::poisson(),
        control = glm.control(epsilon = 1e-3, maxit = 10))))
  }, preschedule = TRUE))
  B[is.na(B)] <- 0
  offsets + covariates %*% B
}

#' @importFrom stats .getXlevels
extract_model <- function(call, envir) {
  ## extract relevant arguments from the high level call for the model frame
  call_args <- call[match(c("formula", "data", "subset", "weights"), names(call), 0L)]
  call_args <- c(as.list(call_args), list(xlev = attr(call$formula, "xlevels"), na.action = NULL))
  ## eval the call in the parent environment
  frame <- do.call(stats::model.frame, call_args, envir = envir)
  ## create the set of matrices to fit the PLN model
  YOw <- extract_response_offset_weights(frame)
  X <- model.matrix(terms(frame), frame)
  ## Save encountered levels for predict methods as attribute of the formula
  ## (which is a symbol in the call when it was passed as a variable)
  formula_obj <- if (!inherits(call$formula, "formula")) {
    eval(call$formula, envir = envir)
  } else {
    call$formula
  }
  attr(formula_obj, "xlevels") <- .getXlevels(terms(frame), frame)
  list(Y = YOw$Y, X = X, O = YOw$O, miss = is.na(YOw$Y), w = YOw$w, formula = formula_obj)
}

## Response matrix, offsets and weights of a model frame
extract_response_offset_weights <- function(frame) {
  Y <- model.response(frame)
  ## model.response oversimplifies into a numeric when a single variable is involved
  if (is.null(dim(Y))) Y <- matrix(Y, nrow = length(Y), ncol = 1)
  if (ncol(Y) == 1 & is.null(colnames(Y))) colnames(Y) <- "Y"
  O <- model.offset(frame)
  if (is.null(O)) O <- matrix(0, nrow(Y), ncol(Y))
  if (is.vector(O)) O <- O %o% rep(1, ncol(Y))
  w <- model.weights(frame)
  if (is.null(w)) {
    w <- rep(1.0, nrow(Y))
  } else {
    stopifnot(all(w > 0) && length(w) == nrow(Y))
  }
  list(Y = Y, O = O, w = w)
}

edge_to_node <- function(x, n = max(x)) {
  x <- x - 1 ## easier for arithmetic to number edges starting from 0
  n.node <- round((1 + sqrt(1 + 8*n)) / 2) ## n.node * (n.node -1) / 2 = n (if integer)
  j.grid <- cumsum(0:n.node)
  j <- findInterval(x, vec = j.grid)
  i <- x - j.grid[j]
  ## Renumber i and j starting from 1 to stick with R convention
  return(data.frame(node1 = i + 1, node2 = j + 1))
}

#' @title PLN RNG
#'
#' @description Random generation for the PLN model with latent mean equal to mu, latent covariance matrix
#'              equal to Sigma and average depths (sum of counts in a sample) equal to depths
#'
#' @param n the sample size
#' @param mu vectors of means of the latent variable
#' @param Sigma covariance matrix of the latent variable
#' @param depths Numeric vector of target depths. The first is recycled if there are not `n` values
#'
#' @return a n * p count matrix, with row-sums close to depths, with an attribute "offsets"
#' corresponding to the true generated offsets (in log-scale).
#'
#' @details The default value for mu and Sigma assume equal abundances and no correlation between
#'          the different species.
#'
#' @rdname rPLN
#' @examples
#' ## 10 samples of 5 species with equal abundances, no covariance and target depths of 10,000
#' rPLN()
#' ## 2 samples of 10 highly correlated species with target depths 1,000 and 100,000
#' ## very different abundances
#' mu <- rep(c(1, -1), each = 5)
#' Sigma <- matrix(0.8, 10, 10); diag(Sigma) <- 1
#' rPLN(n=2, mu = mu, Sigma = Sigma, depths = c(1e3, 1e5))
#'
#' @importFrom MASS mvrnorm
#' @importFrom stats rpois
#' @export
rPLN <- function(n = 10, mu = rep(0, ncol(Sigma)), Sigma = diag(1, 5, 5),
                 depths = rep(1e4, n))  {
  p <- ncol(Sigma)
  if (any(is.vector(mu), ncol(mu) == 1)) {
    mu <- matrix(rep(mu, n), ncol = p, byrow = TRUE)
  }
  if (length(depths) != n) {
    depths <- rep(depths[1], n)
  }
  ## adjust depths
  exp_depths <- rowSums(exp(rep(1, n) %o% diag(Sigma)/2 + mu)) ## sample-wise expected depths
  offsets <- log(depths %o% rep(1, p)) - log(exp_depths)
  Z <- mu + mvrnorm(n, rep(0,ncol(Sigma)), as.matrix(Sigma)) + offsets
  Y <- matrix(rpois(n * p, as.vector(exp(Z))), n, p)
  dimnames(Y) <- list(paste0("S", 1:n), paste0("Y", 1:p))
  attr(Y, "offsets") <- offsets
  Y
}

# Internal function
#' @importFrom stats rnorm
create_parameters <- function(
    n = 200,
    p = 50,
    d = 2,
    rho = 0.2,
    sigma = 1,
    depths = 100000,
    ...
) {
  ## Sigma chosen to achieve a given snr
  list(n      = n,
       p      = p,
       X      = matrix(rnorm(n*d), nrow = n, ncol = d,
                       dimnames = list(paste0("S", 1:n), paste0("Var_", 1:d))),
       B      = matrix(rnorm(n = p*d, sd = 1/sqrt(d)), nrow = d, ncol = p),
       Sigma  = sigma * toeplitz(x = rho^seq(0, p-1)),
       depths = depths)
}

#' Helper function for PLN initialization.
#'
#' @description
#' Barebone function to compute starting points for B, M and S2 when fitting a PLN. Mostly intended for internal use.
#'
#' @param Y Response count matrix
#' @param X Covariate matrix. Note that initialization will fail if the model matrix is singular.
#' @param O Offset matrix (in log-scale)
#' @param w Weight vector (defaults to 1)
#' @param method character: strategy used to initialize B. Either `"LM"` (default, fast weighted
#'   log-linear regression) or `"GLM"` (p independent Poisson GLMs, more accurate for complex
#'   or unbalanced designs but slower).
#' @return a named list of starting values for model parameter B and variational parameters M and S2 used in the iterative optimization algorithm of [PLN()]
#'
#' @details
#' * **B**: estimated by weighted LM (`method = "LM"`, default) or p independent Poisson GLMs
#'   (`method = "GLM"`). The GLM option gives better B estimates for factorial or unbalanced
#'   designs at the cost of p IRLS fits.
#' * **M**: initialized to `log((1 + Y) / exp(O))` (M_full in the X*B + M_res parameterization).
#' * **S**: initialized element-wise to `1 / sqrt(2 + Y)`, the approximate VE-step optimum at
#'   Omega = I. This adapts automatically to count levels: high S for zero counts (high
#'   uncertainty), low S for large counts.
#'
#' @rdname compute_PLN_starting_point
#' @examples
#' \donttest{
#' data(barents)
#' Y <- barents$Abundance
#' X <- model.matrix(Abundance ~ Latitude + Longitude + Depth + Temperature, data = barents)
#' O <- log(barents$Offset)
#' w <- rep(1, nrow(Y))
#' compute_PLN_starting_point(Y, X, O, w)
#' compute_PLN_starting_point(Y, X, O, w, method = "GLM")
#' }
#'
#' @importFrom stats lm.fit glm.fit poisson
#' @export
compute_PLN_starting_point <- function(Y, X, O, w, method = c("LM", "GLM")) {
  method <- match.arg(method)
  n <- nrow(Y); p <- ncol(Y); d <- ncol(X)
  Y0 <- replace(Y, is.na(Y), 0)  # treat missing counts as 0 for initialization only
  expO <- exp(O)
  if (method == "GLM") {
    pois_fam <- poisson()
    B <- vapply(seq_len(p), function(j)
      glm.fit(X, Y0[, j], offset = O[, j], weights = w, family = pois_fam)$coefficients,
      FUN.VALUE = numeric(d)
    )
  } else {
    B <- lm.fit(sqrt(w) * X, sqrt(w) * log((1 + Y0) / expO), singular.ok = TRUE)$coefficients
    B[is.na(B)] <- 0
  }
  B <- matrix(B, d, p)
  M <- matrix(log((1 + Y0) / expO), n, p)
  if (anyNA(Y)) M[is.na(Y)] <- (X %*% B)[is.na(Y)]  # missing counts: the regression
  list(B = B, M = M, S2 = 1 / (2 + Y0))
}

#' Helper function for ZIPLN initialization.
#'
#' @description
#' Fast starting points for ZIPLN, which mostly differ in how they explain the zeros.
#'
#' * `"lm"`: one multivariate `lm.fit` of `log((1 + Y) / exp(O))` on `X`, zeros included.
#'   `R` is set to the empirical zero rate of each species on its zero counts. The zeros are
#'   mostly explained by the Poisson-lognormal component.
#' * `"positive"`: `B` and the latent variances are estimated species by species on the
#'   positive counts only (as in a hurdle model), and `M = XB` on the zeros. `R` is the
#'   posterior probability of a structural zero under a Poisson-lognormal model with these
#'   parameters, the zero-inflation rate of each species being matched on its observed
#'   rate of zeros. The zeros are mostly explained by the zero-inflation component.
#'
#' The two can lead to different local optima of the variational bound, which is why
#' [ZIPLN()] tries both by default (see `init` in [ZIPLN_param()]).
#'
#' @param Y Response count matrix (n × p)
#' @param X Design matrix for the PLN component (n × d)
#' @param X0 Design matrix for the ZI component (n × d0, empty `matrix(NA,0,0)` when unused)
#' @param O Offset matrix in log-scale (n × p)
#' @param w Weight vector of length n (defaults to uniform weights)
#' @param method character: either `"lm"` (default) or `"positive"`, see the description.
#' @return Named list: `B` (d × p), `M` (n × p), `S2` (n × p), `R` (n × p), `B0` (d0 × p)
#'
#' @importFrom stats lm.fit lm.wfit glm.fit binomial
#' @export
compute_ZIPLN_starting_point <- function(Y, X, X0, O, w = NULL, method = c("lm", "positive")) {
  method <- match.arg(method)
  if (is.null(w)) w <- rep(1.0, nrow(Y))
  n <- nrow(Y); p <- ncol(Y); d0 <- ncol(X0)
  if (ncol(X) == 0) stop("PLN component requires at least one covariate (or an intercept) to fit ZIPLN.")

  ## PLN component: fast multivariate LM (identical to compute_PLN_starting_point "LM")
  sp <- compute_PLN_starting_point(Y, X, O, w, method = "LM")

  ## ZI component: empirical per-species zero rates, on the zeros only since the
  ## posterior probability of a structural zero is exactly 0 where Y > 0. Missing counts
  ## (NA) are left out of the rates, and their R is the rate of their species (the prior).
  missing <- is.na(Y)
  zero_ind <- (Y == 0) * 1.0
  zero_rate <- colMeans(zero_ind, na.rm = TRUE)
  zero_rate[!is.finite(zero_rate)] <- mean(zero_ind, na.rm = TRUE)
  zero_ind[missing] <- 0
  R <- zero_ind * matrix(zero_rate, n, p, byrow = TRUE)
  R[missing] <- matrix(zero_rate, n, p, byrow = TRUE)[missing]

  ## B0: p binomial GLMs on zero indicator vs X0 (only for "covar" ziparam where d0 > 0),
  ## on the observed counts of the species
  ## (matrix(): with d0 = 1, vapply returns a vector, which the C++ M-step rejects)
  B0 <- if (!is.null(d0) && d0 > 0) {
    binom_fam <- binomial()
    matrix(vapply(seq_len(p), function(j) {
      obs <- !missing[, j]
      coef <- suppressWarnings(glm.fit(X0[obs, , drop = FALSE], zero_ind[obs, j], family = binom_fam))$coefficients
      coef[is.na(coef)] <- 0
      coef
    }, numeric(d0)), d0, p)
  } else {
    matrix(0.0, 0L, p)
  }

  if (method == "lm") return(list(B = sp$B, M = sp$M, S2 = sp$S2, R = R, B0 = B0))

  ## "positive": B and the latent variances on the positive counts, species by species
  ## (the LM estimate is kept for a species with too few positive counts)
  B <- sp$B; s2 <- rep(1, p)
  logY <- log(pmax(Y, 1)) - O
  for (j in seq_len(p)) {
    pos <- !is.na(Y[, j]) & Y[, j] > 0
    if (sum(pos) <= ncol(X) + 1) next
    fit <- lm.wfit(X[pos, , drop = FALSE], logY[pos, j], w[pos])
    if (anyNA(fit$coefficients)) next
    B[, j] <- fit$coefficients
    s2[j]  <- max(sum(w[pos] * fit$residuals^2) / sum(w[pos]), 0.05)
  }
  XB <- X %*% B
  S2_bar <- matrix(s2, n, p, byrow = TRUE)
  ## probability of a zero under the Poisson-lognormal component, and ZI rate matching the
  ## observed rate of zeros of each species
  p0  <- p0_poisson_lognormal(O + XB, S2_bar)
  zero <- Y == 0
  ## rates over the observed counts; a missing count starts at the prior (M = XB, S2,
  ## R = Pi), as a zero would without its Poisson term
  p0_obs <- p0; p0_obs[missing] <- NA
  pi <- pmin(pmax((colMeans(zero, na.rm = TRUE) - colMeans(p0_obs, na.rm = TRUE)) /
                  (1 - colMeans(p0_obs, na.rm = TRUE)), 0), 0.95)
  pi[!is.finite(pi)] <- 0
  Pi <- matrix(pi, n, p, byrow = TRUE)
  zero[missing] <- TRUE
  R <- zero * Pi / (Pi + (1 - Pi) * p0)
  R[missing] <- Pi[missing]
  list(B  = B,
       M  = ifelse(zero, XB, logY),
       S2 = ifelse(zero, S2_bar, 1 / (2 + Y)),
       R  = R,
       B0 = B0)
}

## P(Y = 0) under a Poisson-lognormal with log-mean eta and latent variance s2 (matrices),
## by Gauss-Hermite quadrature
p0_poisson_lognormal <- function(eta, s2, k = 20) {
  J <- matrix(0, k, k); off <- sqrt(seq_len(k - 1) / 2)
  J[cbind(1:(k - 1), 2:k)] <- off; J[cbind(2:k, 1:(k - 1))] <- off
  nodes <- eigen(J, symmetric = TRUE)
  x <- sqrt(2) * nodes$values; wq <- nodes$vectors[1, ]^2
  out <- 0 * eta
  for (q in seq_len(k)) out <- out + wq[q] * exp(-exp(pmin(eta + sqrt(s2) * x[q], 700)))
  out
}

## Fit a ZIPLN model from each starting point in `control$init`, and keep the fit with the
## best objective. `new_fit(control)` instantiates the fit (an R6 ZIPLNfit*), which is then
## optimized with `config`. A user-defined inception gives a single starting point. The
## fits are sequential: from the second one on, the optimization is abandoned as soon as
## it cannot reach the best objective so far (see cannot_beat()), except for a sparse fit,
## whose objective may not decrease monotonically.
fit_ZIPLN_multistart <- function(new_fit, data, control, config) {
  starts <- if (isZIPLNfit(control$inception)) "inception"
            else if (control$init != "best") control$init
            else c("lm", "positive")
  objective <- function(fit) if (is.null(fit$pen_loglik)) fit$loglik else fit$pen_loglik
  fits <- list(); best_value <- -Inf
  for (start in starts) {
    control$init <- start
    if (is.finite(best_value) && !identical(control$covariance, "sparse")) config$objective_to_beat <- -best_value
    ## the warnings of a fit are only given if it is the one kept
    warnings <- list()
    fit <- withCallingHandlers(
      tryCatch({
        fit <- new_fit(control)
        fit$optimize(data, config)
        fit
      }, error = function(e) if (length(starts) > 1) e else stop(e)),
      warning = function(w) { warnings[[length(warnings) + 1]] <<- w; invokeRestart("muffleWarning") })
    fits[[start]] <- list(fit = fit, warnings = warnings)
    if (!inherits(fit, "error")) best_value <- max(best_value, objective(fit))
  }
  ok <- !vapply(fits, function(f) inherits(f$fit, "error"), logical(1))
  if (!any(ok)) stop(fits[[1]]$fit)
  values <- vapply(fits[ok], function(f) objective(f$fit), numeric(1))
  kept <- fits[ok][[which.max(values)]]
  for (w in kept$warnings) warning(w)
  abandoned <- names(fits[ok])[vapply(fits[ok], function(f) identical(f$fit$optim_par$message, "abandoned"), logical(1))]
  best <- kept$fit
  best$update(monitoring = c(best$optim_par, list(init = names(values)[which.max(values)],
                                                  objective_starts = values, abandoned_starts = abandoned)))
  best
}

## SQUAREM acceleration (Varadhan and Roland, 2008, scheme S3, with the adaptive bound on
## the step length of their package) of the outer loop of ZIPLN. The fixed-point map is one
## outer iteration; its state is (M, log S2, logit R on the zeros, B0 if any), mapped to and
## from a vector by squarem_zipln_state().
squarem_zipln_state <- function(zero, has_B0) {
  list(
    to_vec = function(par) c(par$M, log(par$S2),
                             stats::qlogis(pmin(pmax(par$R[zero], 1e-12), 1 - 1e-12)),
                             if (has_B0) par$B0),
    from_vec = function(x, par) {
      np <- length(par$M)
      par$M[]  <- x[seq_len(np)]
      par$S2[] <- exp(x[np + seq_len(np)])
      par$R[]  <- 0
      par$R[zero] <- stats::plogis(x[2 * np + seq_len(sum(zero))])
      if (has_B0) par$B0[] <- utils::tail(x, length(par$B0))
      par
    }
  )
}

## One SQUAREM cycle: two steps of the map from `parameters`, then one step from the
## extrapolated state, kept if it does at least as well as the second step. `step_max`
## bounds the step length: multiplied by 4 when reached and successful, divided by 4 when
## the extrapolation fails. Returns the new iterate (as returned by `step`), the updated
## bound and the number of evaluations of the map.
squarem_cycle <- function(step, parameters, objective, state, step_max) {
  s1 <- step(parameters)
  if (!is.finite(s1$objective)) return(list(new = s1, step_max = step_max, evaluations = 1L))
  s2 <- step(s1$parameters)
  if (!is.finite(s2$objective)) return(list(new = s1, step_max = step_max, evaluations = 2L))
  x0 <- state$to_vec(parameters); x1 <- state$to_vec(s1$parameters)
  r <- x1 - x0; v <- state$to_vec(s2$parameters) - x1 - r
  alpha <- sqrt(sum(r^2) / sum(v^2))
  alpha <- if (is.finite(alpha)) max(1, min(step_max, alpha)) else 1
  if (alpha == 1) {
    if (step_max == 1) step_max <- 4
    return(list(new = s2, step_max = step_max, evaluations = 2L))
  }
  candidate <- tryCatch(
    suppressWarnings(step(state$from_vec(x0 + 2 * alpha * r + alpha^2 * v, parameters))),
    error = function(e) NULL)
  if (!is.null(candidate) && is.finite(candidate$objective) && candidate$objective <= s2$objective) {
    if (alpha == step_max) step_max <- 4 * step_max
    list(new = candidate, step_max = step_max, evaluations = 3L)
  } else {
    list(new = s2, step_max = max(1, step_max / 4), evaluations = 3L)
  }
}

## Can an optimization still reach `target`? Its objective (minimized) usually decreases
## geometrically: the decreases of the last `window` iterations give the rate, and the
## total decrease left up to `maxit` iterations, inflated by `safety`, is extrapolated.
## Only decided after `min_iter` iterations. FALSE while in doubt.
cannot_beat <- function(objective, target, maxit, window = 10, safety = 3, min_iter = 30) {
  t <- length(objective)
  if (t <= max(window, min_iter)) return(FALSE)
  d_now <- objective[t - 1] - objective[t]
  d_old <- objective[t - window] - objective[t - window + 1]
  if (d_now < 0 || d_old <= 0) return(FALSE)
  r <- (d_now / d_old)^(1 / (window - 1))
  if (!is.finite(r) || r >= 1) return(FALSE)
  left <- safety * d_now * r * (1 - r^max(maxit - t, 0)) / (1 - r)
  objective[t] - left > target
}
