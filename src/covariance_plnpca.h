#pragma once
#include <RcppArmadillo.h>
#include "utils.h"

// ─────────────────────────────────────────────────────────────────────────────
// Rank-constrained covariance — shared math for the joint (nlopt/builtin) and
// VE-step (nlopt, used by every backend) rank-constrained PLN optimizers.
//
// Unlike the other PLN models, B has no closed-form profiling: it only appears
// in the Poisson term, via Z = O + X*B + M*C' (the KL term involves the q-dim
// scores M alone), and stays in the optimized parameter vector.
//
// Variational parameter: ψ = log(S²) (unconstrained) instead of S2 (bounded > 0).
// ─────────────────────────────────────────────────────────────────────────────

// Objective (minimisation convention: minus the bound, without its constants) at
// Z = O + XB + M Cᵀ, A = exp(Z + ½ S² C²ᵀ) and S² = exp(ψ) given; per observation in
// rank_objective_rows.
inline double rank_objective(const PlnData & d, const arma::mat & Z, const arma::mat & A,
                             const arma::mat & M, const arma::mat & S2, const arma::mat & psi) {
    return arma::accu(d.w.t() * (A - d.Y % Z)) + 0.5 * arma::accu(d.w.t() * (M % M + S2 - psi - 1.));
}
inline arma::vec rank_objective_rows(const PlnData & d, const arma::mat & Z, const arma::mat & A,
                                     const arma::mat & M, const arma::mat & S2, const arma::mat & psi) {
    return d.w % (arma::sum(A - d.Y % Z, 1) + 0.5 * arma::sum(M % M + S2 - psi - 1., 1));
}

// Expected counts exp(Z + ½ S² C²ᵀ) of the builtin solver, the exponent clamped at 30
// against overflow at the trial points of the trust region
inline arma::mat rank_expected(const arma::mat & log_A) {
    return arma::exp(arma::clamp(log_A, -arma::datum::inf, 30.0));
}

// Joint objective + gradient (B, C, M, ψ all free).
// Xw = X.each_col() % w, precomputed once by the caller and reused across evals.
inline double rank_obj_grad(
    const PlnData & d, const arma::mat & Xw,
    const arma::mat & B, const arma::mat & C, const arma::mat & M, const arma::mat & psi,
    arma::mat & gB, arma::mat & gC, arma::mat & gM, arma::mat & gPS)
{
    const arma::mat C2  = C % C;
    const arma::mat S2  = arma::exp(psi);
    const arma::mat Z   = d.O + d.X * B + M * C.t();
    const arma::mat A   = arma::exp(Z + 0.5 * S2 * C2.t());
    const arma::mat AmY = A - d.Y;

    const double objective = rank_objective(d, Z, A, M, S2, psi);

    arma::mat AmYw = AmY; AmYw.each_col() %= d.w;
    gB  = Xw.t() * AmY;
    gC  = AmYw.t() * M + (A.t() * (S2.each_col() % d.w)) % C;
    gM  = AmY * C + M;                           gM.each_col()  %= d.w;
    gPS = 0.5 * (S2 % (1. + A * C2) - 1.);        gPS.each_col() %= d.w;

    return objective;
}

// VE-step objective + gradient (B, C fixed; M, ψ free).
// XB = X*B and C2 = C%C precomputed once by the caller.
inline double rank_vestep_obj_grad(
    const PlnData & d, const arma::mat & XB, const arma::mat & C, const arma::mat & C2,
    const arma::mat & M, const arma::mat & psi,
    arma::mat & gM, arma::mat & gPS)
{
    const arma::mat S2  = arma::exp(psi);
    const arma::mat Z   = d.O + XB + M * C.t();
    const arma::mat A   = arma::exp(Z + 0.5 * S2 * C2.t());
    const arma::mat AmY = A - d.Y;

    const double objective = rank_objective(d, Z, A, M, S2, psi);

    gM  = AmY * C + M;                    gM.each_col()  %= d.w;
    gPS = 0.5 * (S2 % (1. + A * C2) - 1.); gPS.each_col() %= d.w;

    return objective;
}

// Per-observation log-likelihood, shared by the joint and VE-step variants.
//
// -logfact(Y) and not ki(Y) = -logfact(Y) + p/2 as in the full-covariance
// models: the variational distribution is over the q scores, and its entropy
// constant q/2 is carried by the "- 1." of the KL sum below.
inline arma::vec rank_final_loglik(
    const arma::mat & Y, const arma::mat & Z, const arma::mat & A,
    const arma::mat & M, const arma::mat & S2, const arma::mat & psi)
{
    return arma::sum(Y % Z - A, 1) - 0.5 * arma::sum(M % M + S2 - psi - 1., 1) - logfact(Y);
}

// Sigma/Omega derived from the converged (M, C, S2) — joint variant only
// (the VE-step keeps B, C, and hence Sigma/Omega, fixed).
inline Rcpp::List rank_output_cov(
    const arma::mat & M, const arma::mat & C, const arma::mat & S2,
    const arma::vec & w, double w_bar)
{
    const arma::mat nSig  = M.t() * (M.each_col() % w) + arma::diagmat(arma::sum(S2.each_col() % w, 0));
    const arma::mat Sigma = C * nSig * C.t() / w_bar;
    const arma::mat Omega = C * arma::inv_sympd(nSig / w_bar) * C.t();
    return Rcpp::List::create(Rcpp::Named("Sigma", Sigma), Rcpp::Named("Omega", Omega));
}
