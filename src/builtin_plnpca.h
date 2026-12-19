#pragma once
#include <RcppArmadillo.h>
#include "utils.h"
#include "covariance_plnpca.h"

// ─────────────────────────────────────────────────────────────────────────────
// Profiled trust-region Newton for rank-constrained PLN (PLNPCA), fixed rank q.
//
// The variational block (M, ψ) is a concave inner problem at fixed (B, C): it is
// profiled out by a per-observation Newton VE-step, giving g(B,C) = max_{M,ψ} ELBO
// and its gradient (envelope theorem). g is then optimized by a trust-region
// Newton, aware of negative curvature (the landscape has saddles), whose reduced
// (Schur-complement) Hessian
//     H_red = L_θθ − L_θφ L_φφ⁻¹ L_φθ ,   θ = (B,C),  φ = (M,ψ)
// is applied matrix-free: L_φφ is block-diagonal per observation (2q×2q), the
// other terms come from `hess_theta` and `hess_phi`, directional Hessians of the
// joint objective.
// ─────────────────────────────────────────────────────────────────────────────

namespace builtin {

// Objective (minimisation convention, matching rank_obj_grad) at fixed (B,C).
inline double ve_obj(const PlnData & d, const arma::mat & XB, const arma::mat & C,
                     const arma::mat & C2, const arma::mat & M, const arma::mat & psi) {
    const arma::mat S2 = arma::exp(psi);
    const arma::mat Z  = d.O + XB + M * C.t();
    const arma::mat A  = arma::exp(arma::clamp(Z + 0.5 * S2 * C2.t(), -arma::datum::inf, 30.0));
    return arma::accu(d.w.t() * (A - d.Y % Z)) + 0.5 * arma::accu(d.w.t() * (M % M + S2 - psi - 1.));
}

// Same objective from Z = O + XB + M Cᵀ, A and S2 = exp(ψ) already at hand.
inline double ve_obj_at(const PlnData & d, const arma::mat & Z, const arma::mat & A,
                        const arma::mat & M, const arma::mat & S2, const arma::mat & psi) {
    return arma::accu(d.w.t() * (A - d.Y % Z)) + 0.5 * arma::accu(d.w.t() * (M % M + S2 - psi - 1.));
}

// Same objective, per observation, with Z = O + XB + M Cᵀ given.
inline arma::vec ve_obj_rows(const PlnData & d, const arma::mat & Z, const arma::mat & C2,
                             const arma::mat & M, const arma::mat & psi) {
    const arma::mat S2 = arma::exp(psi);
    const arma::mat A  = arma::exp(arma::clamp(Z + 0.5 * S2 * C2.t(), -arma::datum::inf, 30.0));
    return d.w % (arma::sum(A - d.Y % Z, 1) + 0.5 * arma::sum(M % M + S2 - psi - 1., 1));
}

// Same, with A and S2 = exp(ψ) also given.
inline arma::vec ve_obj_rows_at(const PlnData & d, const arma::mat & Z, const arma::mat & A,
                                const arma::mat & M, const arma::mat & S2, const arma::mat & psi) {
    return d.w % (arma::sum(A - d.Y % Z, 1) + 0.5 * arma::sum(M % M + S2 - psi - 1., 1));
}

// VE-step: minimise over (M, ψ) at fixed (B, C). Per-observation Newton on M
// (q×q solve, concave block) + safeguarded fixed point for S² = exp(ψ). Modifies M, ψ.
// f_start: the objective at the starting point, if the caller has it (NaN otherwise).
// Z, A and S2 are carried along: the point of the last evaluation of the line search
// on M is the next current point.
inline double ve_solve(const PlnData & d, const arma::mat & XB, const arma::mat & C,
                       const arma::mat & C2, arma::mat & M, arma::mat & psi,
                       int maxit = 50, double tol = 1e-10, int * iterations = nullptr,
                       double f_start = arma::datum::nan) {
    const arma::uword n = d.Y.n_rows, q = C.n_cols;
    const arma::mat Iq = arma::eye(q, q);
    double f0 = std::isnan(f_start) ? ve_obj(d, XB, C, C2, M, psi) : f_start;
    if (!std::isfinite(f0)) { M.zeros(); psi.fill(std::log(0.1)); f0 = ve_obj(d, XB, C, C2, M, psi); }
    arma::mat S2 = arma::exp(psi);
    arma::mat Z  = d.O + XB + M * C.t();
    arma::mat A  = arma::exp(arma::clamp(Z + 0.5 * S2 * C2.t(), -arma::datum::inf, 30.0));
    for (int it = 0; it < maxit; ++it) {
        // fixed-point for S² given M (∂/∂ψ = 0 at fixed A). A depends on S², so it is not
        // exact and may increase the objective: the step is halved, then undone, per
        // observation (the objective is separable). Otherwise ve_solve could end above its
        // starting point: the profiled objective would not be continuous, and the trust
        // region would collapse on vanishing steps (mollusk).
        const arma::mat dpsi = arma::log(1.0 / (1.0 + A * C2)) - psi;
        const arma::vec fr0  = ve_obj_rows_at(d, Z, A, M, S2, psi);
        arma::vec tp = arma::ones(n);
        arma::mat trial = psi + dpsi;
        arma::vec fr = ve_obj_rows(d, Z, C2, M, trial);
        for (int k = 0; k < 6; ++k) {
            const arma::uvec bad = arma::find_nonfinite(fr) ;
            const arma::uvec up  = arma::find(fr > fr0);
            if (bad.n_elem == 0 && up.n_elem == 0) break;
            tp.elem(bad) *= 0.5; tp.elem(up) *= 0.5;
            trial = psi + dpsi.each_col() % tp;
            fr = ve_obj_rows(d, Z, C2, M, trial);
        }
        const arma::uvec still = arma::find((fr > fr0) + (fr != fr));   // rejected rows
        tp.elem(still).zeros();
        psi += dpsi.each_col() % tp;
        S2  = arma::exp(psi);
        const arma::mat H = 0.5 * S2 * C2.t();      // fixed along the line search on M
        A   = arma::exp(arma::clamp(Z + H, -arma::datum::inf, 30.0));
        f0  = ve_obj_at(d, Z, A, M, S2, psi);
        // Newton step on M, per observation (weights cancel in the step)
        const arma::mat gM = (A - d.Y) * C + M;      // gradient of the (min) objective
        arma::mat dM(n, q);
        for (arma::uword i = 0; i < n; ++i) {
            arma::mat DC = C; DC.each_col() %= A.row(i).t();
            arma::mat H  = C.t() * DC + Iq;
            arma::vec step;                               // robust: fall back to 0 if solve fails
            // H ⪰ I is never singular; a tiny rcond only reflects huge A (clamped at e^30):
            // no rcond estimate (`fast`), which would print warnings
            if (!arma::solve(step, H, gM.row(i).t(), arma::solve_opts::likely_sympd + arma::solve_opts::fast))
                step = arma::zeros(q);
            dM.row(i) = step.t();
        }
        // objective at M - t dM, ψ fixed; Z and A of the evaluated point are kept
        auto eval_M = [&](double t) {
            Z = d.O + XB + (M - t * dM) * C.t();
            A = arma::exp(arma::clamp(Z + H, -arma::datum::inf, 30.0));
            return ve_obj_at(d, Z, A, M - t * dM, S2, psi);
        };
        double t = 1.0, f1 = eval_M(t);
        while ((!std::isfinite(f1) || f1 > f0 + 1e-12) && t > 1e-6) { t *= 0.5; f1 = eval_M(t); }
        M -= t * dM;
        if (std::isfinite(f1) && std::abs(f1 - f0) <= tol * std::abs(f1)) { f0 = f1; if (iterations) *iterations += it + 1; return f0; }
        f0 = f1;
    }
    if (iterations) *iterations += maxit;
    return f0;
}

// Analytic per-observation inner Hessian L_φφ (2q×2q, φ = (M,ψ)), returned as a
// cube of its inverses (one slice per observation) for the Schur solve.
//   H_MM = Cᵀdiag(A_i)C + I
//   H_Mψ = ½ (Cᵀdiag(A_i)C²)·diag(S²)
//   H_ψψ = ½ diag(S²(1+G)) + ¼ diag(S²)(C²ᵀdiag(A_i)C²)diag(S²),  G = C²ᵀA_i
// A and S2 are the values at the current point.
inline arma::cube inner_blocks_inv(const PlnData & d, const arma::mat & C, const arma::mat & C2,
                                   const arma::mat & A, const arma::mat & S2) {
    const arma::uword n = d.Y.n_rows, q = C.n_cols;
    const arma::mat Iq = arma::eye(q, q), I2 = arma::eye(2 * q, 2 * q);
    arma::cube Hinv(2 * q, 2 * q, n);
    for (arma::uword i = 0; i < n; ++i) {
        const arma::rowvec ai = A.row(i);
        const arma::vec    s2 = S2.row(i).t();
        arma::mat DC  = C;  DC.each_col()  %= ai.t();
        arma::mat DC2 = C2; DC2.each_col() %= ai.t();
        const arma::mat P  = C.t()  * DC;    // Cᵀdiag(a)C
        arma::mat Q        = C.t()  * DC2;   // Cᵀdiag(a)C²  (Q_{kl}=Σ a C_jk C_jl²)
        const arma::mat Rm = C2.t() * DC2;   // C²ᵀdiag(a)C²
        const arma::vec G  = C2.t() * ai.t();
        arma::mat Hmm = P + Iq;
        arma::mat Hmp = Q; Hmp.each_row() %= s2.t(); Hmp *= 0.5;              // ½ Q diag(S²)
        arma::mat Hpp = 0.5 * arma::diagmat(s2 % (1.0 + G))
                      + 0.25 * (arma::diagmat(s2) * Rm * arma::diagmat(s2));
        arma::mat Hi(2 * q, 2 * q);
        Hi.submat(0, 0, q - 1, q - 1)         = Hmm;
        Hi.submat(0, q, q - 1, 2 * q - 1)     = Hmp;
        Hi.submat(q, 0, 2 * q - 1, q - 1)     = Hmp.t();
        Hi.submat(q, q, 2 * q - 1, 2 * q - 1) = Hpp;
        Hi *= d.w(i);
        // relative ridge (large counts make Hi large) + robust fallback to pinv
        const double reg = 1e-8 * (arma::trace(Hi) / (2.0 * q) + 1.0);
        arma::mat Hii;
        if (!arma::inv_sympd(Hii, Hi + reg * I2)) Hii = arma::pinv(Hi);
        Hinv.slice(i) = Hii;
    }
    return Hinv;
}

// Hessian of the joint objective (as in `rank_obj_grad`) applied to a direction
// (dB,dC,dM,dψ): the induced change of every gradient block. The reduced Hessian only
// applies it to directions in θ = (B,C) (dM = dψ = 0, `hess_theta`) or in φ = (M,ψ)
// (dB = dC = 0, `hess_phi`, of which only the θ blocks are used): the terms of the
// null half of the direction are left out, and the quantities that only depend on
// the current point (A, S2 its values) are computed once in `HessPoint`.
struct HessPoint {
    arma::mat A, S2, AmY, AmYw, S2w, AtS2w;   // A − Y, (A − Y) and S2 weighted, Aᵀ S2w
    HessPoint() = default;
    HessPoint(const PlnData & d, const arma::mat & A_, const arma::mat & S2_)
        : A(A_), S2(S2_), AmY(A_ - d.Y) {
        AmYw = AmY; AmYw.each_col() %= d.w;
        S2w  = S2;  S2w.each_col()  %= d.w;
        AtS2w = A.t() * S2w;
    }
};

// Direction (dB, dC) in θ: the blocks of all the gradients.
inline void hess_theta(const PlnData & d, const arma::mat & Xw, const HessPoint & h,
                       const arma::mat & C, const arma::mat & C2, const arma::mat & M,
                       const arma::mat & dB, const arma::mat & dC,
                       arma::mat & dgB, arma::mat & dgC, arma::mat & dgM, arma::mat & dgPS) {
    const arma::vec & w = d.w;
    const arma::mat dC2  = 2.0 * (C % dC);      // p×q
    const arma::mat SdC2 = h.S2 * dC2.t();
    const arma::mat deta = d.X * dB + M * dC.t() + 0.5 * SdC2;   // n×p
    const arma::mat dA   = h.A % deta;

    dgB  = Xw.t() * dA;                                                   // Xwᵀ dA
    dgM  = dA * C + h.AmY * dC;                          dgM.each_col()  %= w;
    dgPS = 0.5 * (h.S2 % (dA * C2 + h.A * dC2));        dgPS.each_col() %= w;
    arma::mat dAw  = dA;  dAw.each_col()  %= w;
    dgC  = dAw.t() * M + (dA.t() * h.S2w) % C + h.AtS2w % dC;
}

// Direction (dM, dψ) in φ: the θ blocks of the gradients only.
inline void hess_phi(const PlnData & d, const arma::mat & Xw, const HessPoint & h,
                     const arma::mat & C, const arma::mat & C2, const arma::mat & M,
                     const arma::mat & dM, const arma::mat & dpsi,
                     arma::mat & dgB, arma::mat & dgC) {
    const arma::vec & w = d.w;
    const arma::mat dS2  = h.S2 % dpsi;         // n×q
    const arma::mat dSC2 = dS2 * C2.t();
    const arma::mat deta = dM * C.t() + 0.5 * dSC2;              // n×p
    const arma::mat dA   = h.A % deta;

    dgB  = Xw.t() * dA;                                                   // Xwᵀ dA
    arma::mat dAw  = dA;  dAw.each_col()  %= w;
    arma::mat dS2w = dS2; dS2w.each_col() %= w;
    dgC  = dAw.t() * M + h.AmYw.t() * dM + (dA.t() * h.S2w + h.A.t() * dS2w) % C;
}

// Diagonal of the outer-block Hessian L_θθ (strictly positive), the Jacobi
// preconditioner of the CG: it ignores the Schur correction but captures the
// B-vs-C curvature scale.
//   diag(L_BB)_{ab} = Σ_i w_i X_ia² A_ib
//   diag(L_CC)_{jk} = Σ_i w_i A_ij [(M_ik + S²_ik C_jk)² + S²_ik]
inline void precond_diag(const PlnData & d, const arma::mat & XX,   // XX = X⊙X
                         const arma::mat & C, const arma::mat & C2, const arma::mat & M,
                         const arma::mat & A, const arma::mat & S2,
                         arma::mat & pB, arma::mat & pC) {
    arma::mat Aw = A; Aw.each_col() %= d.w;
    pB = XX.t() * Aw;                                              // d×p
    pC = Aw.t() * (M % M) + 2.0 * (C % (Aw.t() * (M % S2)))
       + C2 % (Aw.t() * (S2 % S2)) + Aw.t() * S2;                 // p×q
    pB = arma::clamp(pB, 1e-8, arma::datum::inf);
    pC = arma::clamp(pC, 1e-8, arma::datum::inf);
}

// Block-Jacobi preconditioner: the species blocks of L_θθ, which is block-diagonal
// per species j on θ_j = (B_{.j}, C_{j.}) (size d+q):
//   P_j = Σ_i w_i A_ij z_ij z_ijᵀ + diag(0_d, Σ_i w_i A_ij S²_i),  z_ij = (X_i, M_i + S²_i ⊙ C_j)
// Its diagonal is `precond_diag`; it adds the B-vs-C and C-vs-C couplings within a
// species. Stores P_j and P_j⁻¹ (one slice per species).
inline void precond_block(const PlnData & d, const arma::mat & C, const arma::mat & M,
                          const arma::mat & A, const arma::mat & S2,
                          arma::cube & P, arma::cube & Pinv) {
    const arma::uword p = C.n_rows, q = C.n_cols, dX = d.X.n_cols, k = dX + q;
    P.set_size(k, k, p); Pinv.set_size(k, k, p);
    arma::mat Zj(d.X.n_rows, k);
    if (dX > 0) Zj.cols(0, dX - 1) = d.X;
    for (arma::uword j = 0; j < p; ++j) {
        const arma::vec a = d.w % A.col(j);
        Zj.cols(dX, k - 1) = M + S2.each_row() % C.row(j);
        arma::mat Za = Zj; Za.each_col() %= a;
        arma::mat G = Zj.t() * Za;
        G.submat(dX, dX, k - 1, k - 1).diag() += S2.t() * a;
        G.diag() += 1e-8 * (arma::trace(G) / k + 1.0);
        arma::mat Gi;
        if (!arma::inv_sympd(Gi, G)) { G = arma::diagmat(arma::clamp(G.diag(), 1e-8, arma::datum::inf)); Gi = arma::inv(G); }
        P.slice(j) = G; Pinv.slice(j) = Gi;
    }
}

} // namespace builtin
