## Prototype: V-EM of a PLN mixture with diagonal proportional covariances (Sigma_k = lambda_k D),
## group means penalized towards a common mean xi:
##  - "fixed":  ridge penalty  - kappa/2 sum_k (mu_k - xi)' Sigma_k^-1 (mu_k - xi), kappa fixed
##  - "random": random group effects u_k = mu_k - xi ~ N(0, Sigma_k / kappa_j), q(u_k) = N(mu_k - xi, V_k),
##              kappa_j (one per species) estimated in the M step
## The VE step of each component is the builtin C++ one, at fixed (mu_k, Omega_k); all M steps are in R.
## No covariates (offsets only).
ridge_vem <- function(model, Y, O, kappa = 0, random = FALSE, maxit = 300, tol = 1e-9, ve_config = PLNmixture_param()$config_optim) {
  model <- model$clone(deep = TRUE)
  n <- nrow(Y); p <- ncol(Y); K <- model$k
  intercept <- matrix(1, n, 1)
  tau  <- model$posteriorProb
  comp <- model$components
  M  <- lapply(comp, function(C) C$var_par$M)
  S2 <- lapply(comp, function(C) C$var_par$S2)
  Ji <- lapply(comp, function(C) as.numeric(C$loglik_vec))
  mu <- t(sapply(comp, function(C) as.numeric(C$model_par$B)))          # K x p
  Sig <- t(sapply(comp, function(C) diag(as.matrix(C$model_par$Sigma)))) # K x p
  lambda <- Sig[, 1] / Sig[1, 1]; D <- Sig[1, ]
  xi <- colSums(mu / lambda) / sum(1 / lambda)
  kap <- rep(kappa, p); V <- matrix(0, K, p)
  objective <- numeric(maxit); t0 <- proc.time()[3]
  for (it in seq_len(maxit)) {
    ## ---- M step (block coordinate ascent, closed forms)
    n_k  <- colSums(tau)
    mbar <- t(sapply(seq_len(K), function(k) colSums(tau[, k] * M[[k]]) / n_k[k]))
    for (inner in 1:50) {
      mu <- (n_k * mbar + outer(rep(1, K), kap) * outer(rep(1, K), xi)) / (n_k + outer(rep(1, K), kap))
      xi <- colSums(mu / lambda) / sum(1 / lambda)
      if (random) V <- outer(lambda, D) / (n_k + outer(rep(1, K), kap))
      W <- t(sapply(seq_len(K), function(k) colSums(tau[, k] * (sweep(M[[k]], 2, mu[k, ])^2 + S2[[k]])))) +
           n_k * V + outer(rep(1, K), kap) * (sweep(mu, 2, xi)^2 + V)
      cnt <- n_k + if (random) 1 else 0     # counts in the log-determinant terms
      lambda_old <- lambda
      for (j in 1:50) { D <- colSums(W / lambda) / sum(cnt); lambda <- rowSums(sweep(W, 2, D, "/")) / (cnt * p) }
      if (random) kap <- K / colSums((sweep(mu, 2, xi)^2 + V) / outer(lambda, D))
      if (max(abs(lambda - lambda_old) / lambda_old) < 1e-10 && inner > 1) break
    }
    ## ---- VE step of each component, at fixed mean and covariance
    for (k in seq_len(K)) {
      out <- comp[[k]]$optimize_vestep(intercept, O, Y, tau[, k], B = matrix(mu[k, ], 1),
                                       Omega = diag(1 / (lambda[k] * D)), control = list(config_optim = ve_config))
      M[[k]] <- out$M; S2[[k]] <- out$S2
      ## random effects: expected log-density of Z under q(u_k) loses 1/2 tr(Sigma_k^-1 V_k)
      Ji[[k]] <- as.numeric(out$Ji) - if (random) .5 * sum(V[k, ] / (lambda[k] * D)) else 0
    }
    ## ---- E step
    J <- sapply(Ji, identity)
    logp <- sweep(J, 2, log(colMeans(tau)), "+")
    tau <- exp(logp - apply(logp, 1, max)); tau <- tau / rowSums(tau)
    tau <- pmax(tau, .Machine$double.eps); tau <- tau / rowSums(tau)
    ## ---- objective: bound (+ penalty, or + terms of the random effects)
    bound <- sum(tau * (J + outer(rep(1, n), log(colMeans(tau)))) - tau * log(tau))
    pen <- if (random) sum(.5 * log(outer(rep(1, K), kap) * V / outer(lambda, D)) + .5 -
                           outer(rep(1, K), kap) * (sweep(mu, 2, xi)^2 + V) / (2 * outer(lambda, D)))
           else -sum(outer(rep(1, K), kap) * sweep(mu, 2, xi)^2 / (2 * outer(lambda, D)))
    objective[it] <- bound + pen
    if (it > 1 && abs(objective[it] - objective[it - 1]) < tol * abs(objective[it])) break
  }
  list(objective = objective[1:it], iterations = it, bound = bound, mu = mu, xi = xi, D = D, lambda = lambda,
       kappa = kap, memberships = apply(tau, 1, which.max), time = proc.time()[3] - t0)
}
