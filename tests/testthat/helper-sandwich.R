## Dense reference for the sandwich estimators of the variance of vec(B) (small p
## only): explicit per-observation profiled Hessians H_i = J_tt - J_tp J_pp^-1 J_pt,
## with theta = (vec(B), omega) and psi_i = (w_i, s_i), C = sum(wt_i H_i) / n and
## D = sum(wt_i^2 g_i g_i') / n. Returns the beta block of C^-1 D C^-1 / n ("exact")
## and C_bb^-1 D_bb C_bb^-1 / n ("approx").
## Omega is parametrized either by its free entries (covariance = "full",
## "diagonal", "spherical"), or by eta through the derivatives dOmega/deta_k (Eb)
## and the second derivatives (E2, a q x q list), as for "genpop": the Hessian in
## eta then has the second-order term <dJ_i/dOmega, d2Omega/deta_k deta_l>.
sandwich_reference <- function(fit, Y, X, O, wt = rep(1, nrow(Y)), covariance = "full",
                               Eb = NULL, E2 = NULL) {
  n <- nrow(Y); p <- ncol(Y); m <- ncol(X)
  B <- fit$model_par$B; Omega <- as.matrix(fit$model_par$Omega); Sigma <- solve(Omega)
  M <- fit$var_par$M; S2 <- matrix(fit$var_par$S2, n, p); W <- M - X %*% B
  A <- exp(O + M + S2 / 2)
  unit <- function(k, l) { E <- matrix(0, p, p); E[k, l] <- E[l, k] <- 1; E }
  if (is.null(Eb)) Eb <- switch(covariance,
    full      = { pr <- which(upper.tri(diag(p), diag = TRUE), arr.ind = TRUE)
                  lapply(seq_len(nrow(pr)), function(r) unit(pr[r, 1], pr[r, 2])) },
    diagonal  = lapply(seq_len(p), function(j) unit(j, j)),
    spherical = list(diag(p)))
  q <- length(Eb); iB <- seq_len(m * p); iO <- m * p + seq_len(q); d <- m * p + q
  T0 <- outer(seq_len(q), seq_len(q), Vectorize(function(a, b)
    -0.5 * sum((Sigma %*% Eb[[a]] %*% Sigma) * Eb[[b]])))
  C <- matrix(0, d, d); D <- matrix(0, d, d)
  for (i in seq_len(n)) {
    a <- A[i, ]; s <- sqrt(S2[i, ]); w <- W[i, ]; x <- X[i, ]
    g <- c(kronecker(Y[i, ] - a, x),
           vapply(Eb, function(E) 0.5 * (sum(Sigma * E) - sum(w * (E %*% w)) - sum(diag(E) * s^2)), 0))
    Jpp <- -rbind(cbind(diag(a) + Omega, diag(a * s)),
                  cbind(diag(a * s), diag(a * (1 + s^2) + 1 / s^2 + diag(Omega))))
    JBp <- matrix(0, m * p, 2 * p)
    for (j in seq_len(p)) {
      JBp[(j - 1) * m + seq_len(m), j]     <- -x * a[j]
      JBp[(j - 1) * m + seq_len(m), p + j] <- -x * a[j] * s[j]
    }
    Jtp <- rbind(JBp, t(vapply(Eb, function(E) c(-(E %*% w), -diag(E) * s), numeric(2 * p))))
    Jtt <- matrix(0, d, d)
    Jtt[iB, iB] <- -kronecker(diag(a), tcrossprod(x))
    Jtt[iO, iO] <- T0
    if (!is.null(E2)) {  # second-order term of the parametrization
      Gi <- 0.5 * (Sigma - tcrossprod(w) - diag(s^2, p))
      Jtt[iO, iO] <- Jtt[iO, iO] + matrix(vapply(E2, function(D) sum(Gi * D), 0), q, q)
    }
    C <- C + wt[i] * (Jtt - Jtp %*% solve(Jpp, t(Jtp))) / n
    D <- D + wt[i]^2 * tcrossprod(g) / n
  }
  Ci <- solve(C); CBi <- solve(C[iB, iB])
  list(exact  = (Ci %*% D %*% Ci / n)[iB, iB],
       approx = CBi %*% D[iB, iB] %*% CBi / n)
}

## The C++ estimators (exact and approximate) of a fit, from its stored data
sandwich_cpp <- function(fit) {
  priv <- fit$.__enclos_env__$private; d <- priv$post_data
  W  <- priv$M - d$X %*% priv$B
  S2 <- matrix(priv$S2, nrow(d$Y), ncol(d$Y))
  PLNmodels:::sandwich_variance_B(d$Y, d$X, priv$A, W, S2, as.matrix(priv$Omega), d$w,
                                  priv$sandwich_structure(), matrix(0, 0, 0), matrix(0, 0, 0))
}
