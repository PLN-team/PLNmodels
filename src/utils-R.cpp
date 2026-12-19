#include "RcppArmadillo.h"

// [[Rcpp::depends(RcppArmadillo)]]

#include "utils.h"

using namespace arma ;

// Sandwich estimators of the variance of vec(B) (species varying slowest) for
// PLN models fitted by variational EM.
//
// Notation: W = M - XB (centered variational means), S2 (variational
// variances), A = exp(O + M + S2/2), wt (observation weights, sampling weights:
// C = 1/n sum wt_i H_i, D = 1/n sum wt_i^2 g_i g_i').
//
// * approx: beta block of C and D only (cross terms between B and Omega neglected);
// * exact : beta block of C^-1 D C^-1 through the Schur complement of the omega
//   block, S = C_bb - C_bw C_ww^-1 C_wb, with the scores of beta projected on the
//   orthogonal of the scores of omega. Explicit for the diagonal and spherical
//   covariances; for the full covariance, C_ww^-1 C_wb is obtained by
//   preconditioned conjugate gradients on symmetric matrices (preconditioner:
//   Gaussian part of C_ww, Jacobi-rescaled where the data cancel most of it), each
//   iteration costing O(n m p^3) in BLAS-3 products
//   over blocks of observations.
// "parametrized": Omega = Omega(eta) with a few parameters eta (genpop: sigma2, rho),
//   given by the derivatives of Omega (Edir, p^2 x q, one vectorised symmetric matrix per
//   parameter) and the second-order term H2 (q x q): Schur complement of the eta block.
// "fixed" has no omega: exact = approx.

namespace {

// Set when -S is numerically singular (e.g. a species with almost only zeros):
// its pseudo-inverse is then used
bool sandwich_singular = false ;

// V = S^-1 D S^-1 / n for S negative definite, D = G' diag(wt^2) G / n
arma::mat sandwich_from(const arma::mat & S, const arma::mat & G, const arma::vec & wt) {
  const double n = G.n_rows ;
  arma::mat minus_S_inv ;
  if (!arma::inv_sympd(minus_S_inv, arma::symmatu(-S))) {
    sandwich_singular = true ;
    minus_S_inv = arma::pinv(arma::symmatu(-S)) ;
  }
  arma::mat Gw = G.each_col() % wt ;
  arma::mat D = (Gw.t() * Gw) / n ;
  arma::mat V = minus_S_inv * D * minus_S_inv / n ;
  return arma::symmatu(V) ;
}

// Block-diagonal matrix (p blocks of size m) from a cube m x m x p
arma::mat block_diag(const arma::cube & blocks) {
  const arma::uword m = blocks.n_rows, p = blocks.n_slices ;
  arma::mat out(m * p, m * p, arma::fill::zeros) ;
  for (arma::uword j = 0; j < p; j++)
    out.submat(j * m, j * m, (j + 1) * m - 1, (j + 1) * m - 1) = blocks.slice(j) ;
  return out ;
}

}

// [[Rcpp::export]]
Rcpp::List sandwich_variance_B(
  const arma::mat & Y,
  const arma::mat & X,
  const arma::mat & A,
  const arma::mat & W,
  const arma::mat & S2,
  const arma::mat & Omega,
  const arma::vec & wt,
  const std::string & covariance,
  const arma::mat & Edir,
  const arma::mat & H2,
  double tol = 1e-8,
  int maxit = 200,
  int block_size = 128
) {
  sandwich_singular = false ;
  if (covariance == "parametrized" && (Edir.n_rows != Omega.n_elem || Edir.n_cols == 0 ||
                                       H2.n_rows != Edir.n_cols || H2.n_cols != Edir.n_cols))
    Rcpp::stop("sandwich_variance_B: 'parametrized' needs Edir (p^2 x q) and H2 (q x q).") ;
  const uword n = Y.n_rows, p = Y.n_cols, m = X.n_cols, K = m * p ;
  const double nn = static_cast<double>(n) ;
  const double wbar = accu(wt) / nn ;
  const vec dOm = Omega.diag() ;
  const mat H  = A % (1 + S2) + 1 / S2 + ones(n) * dOm.t() ;
  const mat Cc = A - square(A) % S2 / H ;          // effective curvature
  const mat Ee = A % S2 / H ;

  // scores of beta: column j * m + k = (Y - A)_j * X_k
  const mat R = Y - A ;
  mat G(n, K) ;
  for (uword j = 0; j < p; j++) G.cols(j * m, (j + 1) * m - 1) = X.each_col() % R.col(j) ;

  // ---------------------------------------------------------------- diagonal Omega
  if (covariance == "diagonal" || covariance == "spherical") {
    const mat om = ones(n) * dOm.t() ;
    const mat sd = sqrt(S2) ;
    const mat det = (A + om) % H - square(A) % S2 ;
    const mat As = A % sd ;
    auto quad = [&](const mat & u1, const mat & u2, const mat & v1, const mat & v2) -> mat {
      return (u1 % H % v1 - u1 % As % v2 - u2 % As % v1 + u2 % (A + om) % v2) / det ;
    } ;
    const mat kappa  = A - quad(A, As, A, As) ;     // -H_bb = kappa x x'
    const mat lambda = quad(A, As, W, sd) ;          //  H_bw = lambda x
    const mat mu     = quad(W, sd, W, sd) ;          //  H_ww = J_ww + mu
    const mat gw     = 0.5 * (1 / om - square(W) - S2) ;
    cube Cbb(m, m, p) ;
    for (uword j = 0; j < p; j++) {
      mat Xw = X.each_col() % (wt % kappa.col(j)) ;
      Cbb.slice(j) = - X.t() * Xw / nn ;
    }
    const mat V_approx = sandwich_from(block_diag(Cbb), G, wt) ;
    const mat cbw = X.t() * (lambda.each_col() % wt) / nn ;   // m x p
    mat S, Gt = G ;
    if (covariance == "diagonal") {
      const rowvec cww = - 0.5 * wbar / square(dOm.t()) + sum(mu.each_col() % wt, 0) / nn ;
      cube Sb = Cbb ;
      for (uword j = 0; j < p; j++) {
        Sb.slice(j) -= cbw.col(j) * cbw.col(j).t() / cww(j) ;
        Gt.cols(j * m, (j + 1) * m - 1) -= gw.col(j) * (cbw.col(j).t() / cww(j)) ;
      }
      S = block_diag(Sb) ;
    } else {
      const double cww = - 0.5 * wbar * p / (dOm(0) * dOm(0)) + accu(mu.each_col() % wt) / nn ;
      const vec c = vectorise(cbw) ;                   // index j * m + k
      S = block_diag(Cbb) - c * c.t() / cww ;
      Gt -= sum(gw, 1) * (c.t() / cww) ;
    }
    const mat V_exact = sandwich_from(S, Gt, wt) ;
    return Rcpp::List::create(
      Rcpp::Named("exact")  = V_exact,
      Rcpp::Named("approx") = V_approx,
      Rcpp::Named("cg_iterations") = 0,
      Rcpp::Named("singular") = sandwich_singular
    ) ;
  }

  // ---------------------------------------------------------------- full / fixed Omega
  const mat Sigma = inv_sympd(symmatu(Omega)) ;
  // Cholesky factors of Omega + D_{c_i}, cached when they fit in memory
  const bool cache = (static_cast<double>(n) * p * p <= 1.5e8) ;
  cube Rchol ; if (cache) Rchol.set_size(p, p, n) ;
  auto chol_i = [&](uword i) -> mat {
    if (cache) return Rchol.slice(i) ;
    return chol(symmatu(Omega + diagmat(Cc.row(i)))) ;
  } ;
  auto Qsolve = [&](const mat & Rc, const mat & B) -> mat {
    return solve(trimatu(Rc), solve(trimatl(Rc.t()), B)) ;
  } ;
  // C_bb = -1/n sum_i wt_i (D_c - D_c Q D_c) (x) x x'; accumulated by pairs of covariates
  field<mat> Pacc(m, m) ;
  for (uword k = 0; k < m; k++) for (uword l = 0; l < m; l++) Pacc(k, l).zeros(p, p) ;
  // diagonal of -C_ww (entry (a, b) <-> E = e_a e_b' + e_b e_a'), for its Jacobi scaling:
  // <E, corr(E)> = sum_i wt_i R_i' Q_i R_i (+ s2h on the diagonal), R_i = E w_i - diag(E) e_i
  mat Nacc(p, p, fill::zeros) ; vec Ndiag(p, fill::zeros) ;
  for (uword i = 0; i < n; i++) {
    const mat Rc = chol(symmatu(Omega + diagmat(Cc.row(i)))) ;
    if (cache) Rchol.slice(i) = Rc ;
    const vec ci = Cc.row(i).t() ;
    const mat QDc = Qsolve(Rc, diagmat(ci)) ;
    if (covariance == "full") {
      const mat Qi = Qsolve(Rc, eye(p, p)) ;
      const vec dq = Qi.diag(), wi = W.row(i).t(), w2 = square(wi) ;
      Nacc  += wt(i) * (dq * w2.t() + w2 * dq.t() + 2.0 * ((wi * wi.t()) % Qi)) ;
      Ndiag += wt(i) * square(wi - Ee.row(i).t()) % dq ;
    }
    mat P = - (QDc.each_col() % ci) ;
    P.diag() += ci ;
    for (uword k = 0; k < m; k++) for (uword l = k; l < m; l++)
      Pacc(k, l) += (wt(i) * X(i, k) * X(i, l)) * P ;
  }
  mat Cbb(K, K) ;
  for (uword k = 0; k < m; k++) for (uword l = 0; l < m; l++) {
    const mat & Pkl = (k <= l) ? Pacc(k, l) : Pacc(l, k) ;
    for (uword j = 0; j < p; j++) for (uword jj = 0; jj < p; jj++)
      Cbb(j * m + k, jj * m + l) = - Pkl(j, jj) / nn ;
  }
  const mat V_approx = sandwich_from(Cbb, G, wt) ;
  if (covariance != "full" && covariance != "parametrized")
    return Rcpp::List::create(
      Rcpp::Named("exact") = V_approx, Rcpp::Named("approx") = V_approx,
      Rcpp::Named("cg_iterations") = 0, Rcpp::Named("singular") = sandwich_singular) ;

  // ---- C_wb: p^2 x K, column j * m + r
  const uvec dg = regspace<uvec>(0, p + 1, p * p - 1) ;
  mat Racc(p * m, p * p, fill::zeros) ;    // [(a, r), (b, j)] = sum wt w_ia x_ir Z_i[b, j]
  mat Dacc(m, p * p, fill::zeros) ;        // [r, (a, j)]      = sum wt x_ir e_ia Z_i[a, j]
  for (uword i0 = 0; i0 < n; i0 += block_size) {
    const uword i1 = std::min(n, i0 + block_size), nb = i1 - i0 ;
    mat Lb(nb, p * m), Zb(nb, p * p), EZb(nb, p * p) ;
    for (uword b = 0; b < nb; b++) {
      const uword i = i0 + b ;
      const mat Z = Qsolve(chol_i(i), diagmat(Cc.row(i))) ;       // Q_i D_{c_i}
      Lb.row(b)  = wt(i) * kron(X.row(i), W.row(i)) ;
      Zb.row(b)  = vectorise(Z).t() ;
      EZb.row(b) = vectorise(Z.each_col() % Ee.row(i).t()).t() ;
    }
    Racc += Lb.t() * Zb ;
    mat Xb = X.rows(i0, i1 - 1) ; Xb.each_col() %= wt.subvec(i0, i1 - 1) ;
    Dacc += Xb.t() * EZb ;
  }
  const mat XtE = X.t() * (Ee.each_col() % wt) ;                   // m x p
  mat CwB(p * p, K) ;
  for (uword j = 0; j < p; j++) for (uword r = 0; r < m; r++) {
    mat M(p, p) ;
    for (uword a = 0; a < p; a++) for (uword b = 0; b < p; b++)
      M(a, b) = 0.5 * (Racc(r * p + a, j * p + b) + Racc(r * p + b, j * p + a)) ;
    for (uword a = 0; a < p; a++) M(a, a) -= Dacc(r, j * p + a) ;
    M(j, j) += XtE(r, j) ;
    CwB.col(j * m + r) = vectorise(M) / nn ;
  }

  // ---- -C_ww and its preconditioner on blocks of symmetric matrices (p^2 x K)
  mat S2H = S2 / H ; S2H.each_col() %= wt ;
  const vec s2h = sum(S2H, 0).t() ;          // sum_i wt_i s_i^2 / h_i
  auto transpose_blocks = [&](const mat & F) -> mat {             // p x pK, each p x p block transposed
    mat out(p, p * F.n_cols / p) ;
    for (uword k = 0; k < F.n_cols / p; k++) out.cols(k * p, (k + 1) * p - 1) = F.cols(k * p, (k + 1) * p - 1).t() ;
    return out ;
  } ;
  auto congruence = [&](const mat & Mt, const mat & E) -> mat {    // vec(Mt E_k Mt) for all k
    const mat F = Mt * reshape(E, p, p * E.n_cols) ;
    return reshape(Mt * transpose_blocks(F), p * p, E.n_cols) ;
  } ;
  auto minus_Cww = [&](const mat & E) -> mat {
    const uword nk = E.n_cols ;
    mat out = 0.5 * wbar * congruence(Sigma, E) ;
    const mat dE = E.rows(dg) ;                                     // p x nk
    const mat Eside = reshape(E, p, p * nk) ;
    mat Acc(p, p * nk, fill::zeros), diagacc(p, nk, fill::zeros) ;
    for (uword i0 = 0; i0 < n; i0 += block_size) {
      const uword i1 = std::min(n, i0 + block_size), nb = i1 - i0 ;
      const mat WE = W.rows(i0, i1 - 1) * Eside ;                   // row b, block k = (E_k w_i)'
      mat T(nb, p * nk) ;
      for (uword b = 0; b < nb; b++) {
        const uword i = i0 + b ;
        const vec ei = Ee.row(i).t() ;
        mat Ri = reshape(WE.row(b), p, nk) - dE.each_col() % ei ;
        const mat Ti = Qsolve(chol_i(i), Ri) ;
        T.row(b) = vectorise(Ti).t() ;
        diagacc += wt(i) * (Ti.each_col() % ei) ;
      }
      mat Wb = W.rows(i0, i1 - 1) ; Wb.each_col() %= wt.subvec(i0, i1 - 1) ;
      Acc += Wb.t() * T ;
    }
    mat corr = reshape(Acc, p * p, nk) ;
    corr = 0.5 * (corr + reshape(transpose_blocks(Acc), p * p, nk)) ;
    corr.rows(dg) += dE.each_col() % s2h - diagacc ;
    out -= corr / nn ;
    return out ;
  } ;
  // Preconditioner: Gaussian part, F -> 2/wbar Omega F Omega, with a thresholded Jacobi
  // scaling: r = diag(-C_ww) / diag(Gaussian part) in (0, 1], D = min(1, r / 0.2)^1/2,
  // F -> D^-1 o (2/wbar Omega (D^-1 o F) Omega). Only the entries where the data cancel most
  // of the Gaussian curvature (small counts) are rescaled: the PCG then needs 2 to 4 times
  // fewer iterations there (e.g. 153 -> 35 on mollusk), and the same elsewhere.
  vec Dinv = ones(p * p) ;
  {
    const vec ds = Sigma.diag() ;
    mat G = wbar * (ds * ds.t() + square(Sigma)) ;
    G.diag() = 0.5 * wbar * square(ds) ;
    mat C = G - Nacc / nn ;
    C.diag() = G.diag() - (Ndiag + s2h) / nn ;
    mat ratio = clamp(C / G / 0.2, 1e-12, 1.0) ;
    Dinv = vectorise(1 / sqrt(ratio)) ;
  }
  // the output is re-symmetrized: -C_ww is self-adjoint on symmetric matrices only, and
  // the round-off antisymmetric part of the iterates would otherwise grow
  auto precond = [&](const mat & F) -> mat {
    mat Fs = F.each_col() % Dinv ;
    Fs = (2.0 / wbar) * congruence(Omega, Fs) ;
    Fs.each_col() %= Dinv ;
    return 0.5 * (Fs + reshape(transpose_blocks(reshape(Fs, p, p * Fs.n_cols)), p * p, Fs.n_cols)) ;
  } ;

  // (G_w Y)[i, k] = <g_w,i, Y_k> = 1/2 (<Sigma, Y_k> - w_i' Y_k w_i - sum_a s2_ia Y_k[a, a])
  auto scores_omega = [&](const mat & Yk) -> mat {
    const uword nk = Yk.n_cols ;
    const rowvec trSY = vectorise(Sigma).t() * Yk ;
    mat GwY = - 0.5 * S2 * Yk.rows(dg) ;
    GwY.each_row() += 0.5 * trSY ;
    const mat Yside = reshape(Yk, p, p * nk) ;
    for (uword i0 = 0; i0 < n; i0 += block_size) {
      const uword i1 = std::min(n, i0 + block_size) ;
      const mat Wb = W.rows(i0, i1 - 1) ;
      const mat WY = Wb * Yside ;                                   // row b, block k = w_i' Y_k
      for (uword k = 0; k < nk; k++)
        GwY.submat(i0, k, i1 - 1, k) -= 0.5 * sum(WY.cols(k * p, (k + 1) * p - 1) % Wb, 1) ;
    }
    return GwY ;
  } ;

  // ---- Omega = Omega(eta) with a few parameters eta (genpop): Schur complement of the
  // q x q block, C_ee = E' C_ww E + H2, with E the derivatives of Omega (Edir, p^2 x q)
  // and H2 the second-order term <sum_i wt_i g_w,i, d2 Omega> / n
  if (covariance == "parametrized") {
    mat Cee = - Edir.t() * minus_Cww(Edir) + H2 ;
    Cee = 0.5 * (Cee + Cee.t()) ;
    const mat Ceb = Edir.t() * CwB ;                                 // q x K
    const mat Ye  = solve(Cee, Ceb) ;
    mat S = Cbb - Ceb.t() * Ye ;
    S = 0.5 * (S + S.t()) ;
    const mat V_exact = sandwich_from(S, G - scores_omega(Edir) * Ye, wt) ;
    return Rcpp::List::create(
      Rcpp::Named("exact")  = V_exact,
      Rcpp::Named("approx") = V_approx,
      Rcpp::Named("cg_iterations") = 0,
      Rcpp::Named("singular") = sandwich_singular
    ) ;
  }

  // ---- block PCG: (-C_ww) Y = -C_wb, one CG per column
  const mat Rhs = -CwB ;
  mat Yk = precond(Rhs) ;
  mat Rk = Rhs - minus_Cww(Yk) ;
  mat Zk = precond(Rk), Pk = Zk ;
  rowvec rz = sum(Rk % Zk, 0) ;
  const rowvec nrm0 = sqrt(sum(square(Rhs), 0)) + 1e-300 ;
  int it = 0 ;
  double resid = max(sqrt(sum(square(Rk), 0)) / nrm0) ;
  // columns are frozen once converged (further iterations on a converged column divide
  // round-off by round-off)
  rowvec res_col = sqrt(sum(square(Rk), 0)) / nrm0 ;
  while (it < maxit && resid > tol) {
    it++ ;
    const mat AP = minus_Cww(Pk) ;
    rowvec alpha = rz / sum(Pk % AP, 0) ;
    alpha.elem(find(res_col <= tol)).zeros() ;
    Yk += Pk.each_row() % alpha ;
    Rk -= AP.each_row() % alpha ;
    Zk = precond(Rk) ;
    const rowvec rz_new = sum(Rk % Zk, 0) ;
    rowvec beta = rz_new / rz ;
    beta.elem(find(res_col <= tol)).zeros() ;
    Pk = Zk + Pk.each_row() % beta ;
    rz = rz_new ;
    res_col = sqrt(sum(square(Rk), 0)) / nrm0 ;
    resid = max(res_col) ;
  }

  // ---- Schur complement and projected scores
  mat S = Cbb - CwB.t() * Yk ;
  S = 0.5 * (S + S.t()) ;
  const mat V_exact = sandwich_from(S, G - scores_omega(Yk), wt) ;
  return Rcpp::List::create(
    Rcpp::Named("exact")  = V_exact,
    Rcpp::Named("approx") = V_approx,
    Rcpp::Named("cg_iterations") = it,
    Rcpp::Named("cg_residual") = resid,
    Rcpp::Named("singular") = sandwich_singular
  ) ;
}

// Constants of the counts Y used by the optimizers, computed once by the R loops that
// call them at each of their iterations (see PlnData): lgamma(Y + 1), ki(Y) and the
// cell-wise log(Y!) of Ramanujan's formula (zipln_vloglik)
// [[Rcpp::export]]
Rcpp::List pln_constants(const arma::mat & Y) {
  return Rcpp::List::create(
    Rcpp::Named("lgamma_Y1") = arma::mat(arma::lgamma(Y + 1.0)),
    Rcpp::Named("ki_Y")      = ki(Y),
    Rcpp::Named("logfact_Y") = logfact_mat(Y)) ;
}
