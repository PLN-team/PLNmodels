#pragma once
#include <RcppArmadillo.h>
#include "utils.h"

// ─────────────────────────────────────────────────────────────────────────────
// CRTP base shared by all covariance traits: the optimization machinery, in
// terms of the primitives each trait (Derived) supplies on its own State:
//   - times_Omega(M, s)     = M * Omega                              (n×p)
//   - diag_scale(S2, s)     = S2 ⊙ diag(Omega), broadcast over rows  (n×p)
//   - add_diag(X, s)        = X + diag(Omega), broadcast over rows   (n×p)
//   - penalty_S(S2, s, w)   = ½ Σ w ⊙ S2 ⊙ diag(Omega)               (scalar)
//   - elbo_cov(s, w_bar, p) = -½ w_bar log|Sigma|                    (scalar)
//
// The methods are templated on State rather than using `typename Derived::State`:
// Derived is incomplete where the traits inherit from CovTraitsBase<Derived>.
// ─────────────────────────────────────────────────────────────────────────────

// ─────────────────────────────────────────────────────────────────────────────
// Coarse space of the profiling of B, for the preconditioner of the Newton system
// of the VE step. Along the directions of B, V = X C (with ψ moved by its cell-wise
// optimal response -h_mp/h_pp ⊙ X C), the penalty is flat (Q X = 0): the curvature
// is the data term only, w ⊙ dS with dS = A - h_mp²/(w h_pp) > 0, far below the
// cell-wise curvature A + diag(Omega) on small counts. The cell-wise step then
// moves B by a fraction A / (A + diag(Omega)) of its Newton step. The Galerkin
// matrix of this space is block diagonal over the species, E_j = X' diag(w dS_j) X
// (d × d), the Hessian of a Poisson GLM; neither it nor the two-level
// preconditioner below need any product by Omega (Q X = 0, X'WQ = 0).
// E_j is damped by a fraction tau of the cell-wise curvature, w ⊙ diag(Omega): no effect
// as long as A >> tau diag(Omega), but a species (almost) absent from a level of a factor
// (structural zeros, no finite optimum: B -> -inf) keeps the self-limiting cell-wise step
// in that direction, instead of a Newton step of constant length towards -inf (then 0/0
// once A underflows).
// With a ridge penalty on B (see builtin_optimize_pln_impl), E_j gains its curvature Kc.
// ─────────────────────────────────────────────────────────────────────────────
struct CoarseB {
    const arma::mat * X = nullptr;
    arma::mat wd, ratio;     // w ⊙ dS and h_mp / h_pp (n × p)
    arma::cube Einv;         // inverses of the equilibrated E_j (d × d × p)
    arma::mat  sc;           // equilibration: E_j^-1 = diag(sc_j) Einv_j diag(sc_j)  (d × p)
    static constexpr double tau = 1e-4;

    bool active() const { return X != nullptr; }

    CoarseB() = default;
    CoarseB(const arma::mat & X_, const arma::mat & A, const arma::vec & w,
            const arma::mat & h_mm, const arma::mat & h_mp, const arma::mat & h_pp,
            const arma::mat & Kc = arma::mat()) {
        if (X_.n_cols == 0) return;
        X = &X_;
        const arma::uword n = X_.n_rows, d = X_.n_cols, p = A.n_cols;
        ratio.set_size(n, p); wd.set_size(n, p);
        arma::mat wd_damped(n, p);
        bool finite = true;
        for (arma::uword j = 0; j < p; j++) {
            const double *a = A.colptr(j), *mm = h_mm.colptr(j), *mp = h_mp.colptr(j), *pp = h_pp.colptr(j);
            double *ra = ratio.colptr(j), *wdj = wd.colptr(j), *wdd = wd_damped.colptr(j);
            for (arma::uword i = 0; i < n; i++) {
                const double wa = w[i] * a[i];
                ra[i]  = mp[i] / pp[i];
                wdj[i] = wa - mp[i] * ra[i];
                wdd[i] = wdj[i] + tau * (mm[i] - wa);   // h_mm - w A = w diag(Omega)
                finite = finite && std::isfinite(wdd[i]);
            }
        }
        // overflowed point (e.g. extrapolated by SQUAREM, then rejected): cell-wise step only
        if (!finite) { X = nullptr; return; }
        // all the E_j at once: column j of XX' wd_damped is vec(E_j), XX[i, (k, l)] = X_ik X_il
        arma::mat XX(n, d * d);
        for (arma::uword k = 0; k < d; k++)
            for (arma::uword l = 0; l < d; l++) XX.col(k * d + l) = X_.col(k) % X_.col(l);
        const arma::mat Eall = XX.t() * wd_damped;
        // ridge: diag(Omega) = sum_i (h_mm - w A) / sum_i w
        arma::rowvec omega_diag;
        if (!Kc.is_empty()) omega_diag = arma::sum(h_mm - A.each_col() % w, 0) / arma::accu(w);
        Einv.set_size(d, d, p); sc.set_size(d, p);
        for (arma::uword j = 0; j < p; j++) {
            arma::mat E = arma::reshape(Eall.col(j), d, d);
            if (!Kc.is_empty()) E += omega_diag[j] * Kc;
            // equilibrated on its diagonal: the curvature of a species can be tiny in the
            // direction of a level where it is (almost) absent (structural zeros), where the
            // Newton step is nevertheless well defined
            const arma::vec s = 1.0 / arma::sqrt(arma::clamp(E.diag(), 1e-300, arma::datum::inf));
            E = (E.each_col() % s).each_row() % s.t();
            E = 0.5 * (E + E.t());
            E.diag().ones();
            arma::mat Ei;
            if (!arma::inv_sympd(Ei, E)) {
                E.diag() += 1e-8;
                if (!arma::inv_sympd(Ei, E)) Ei.eye(d, d);
            }
            Einv.slice(j) = Ei; sc.col(j) = s;
        }
    }

    // E^-1 C, column j solved with E_j (C is d × p); d is small: explicit inverses
    arma::mat solve(const arma::mat & C) const {
        arma::mat out = sc % C;
        for (arma::uword j = 0; j < C.n_cols; j++) out.col(j) = Einv.slice(j) * out.col(j);
        return sc % out;
    }
};

template <typename Derived>
struct CovTraitsBase {
    static double penalty_M(const arma::mat & MO, const arma::mat & M, const arma::vec & w) {
        return 0.5 * arma::as_scalar(w.t() * arma::sum(MO % M, 1));
    }

    // Objective value only, for the line search of the builtin Newton solver
    // (A and MO are passed in rather than recomputed)
    template <typename State>
    static double objective(
        const arma::mat & M_res, const arma::mat & Z,
        const arma::mat & S2,   const arma::mat & logS2,
        const arma::mat & MO,
        const State & s,
        const arma::mat & Y,    const arma::vec & w,
        const arma::mat & A)
    {
        return arma::accu(w.t() * (A - Y % Z - 0.5 * logS2)) + penalty_M(MO, M_res, w) + Derived::penalty_S(S2, s, w);
    }

    // VE-step objective + gradient: B and Omega fixed, only (M, S²) optimized.
    template <typename State>
    static double vestep_obj_grad(
        const arma::mat & M_res, const arma::mat & Z,
        const arma::mat & S2,   const arma::mat & logS2,
        const State & s,
        const arma::mat & Y,    const arma::vec & w,
        arma::mat & gM, arma::mat & gPS,
        const arma::mat & mask = arma::mat())
    {
        return vestep_obj_grad_A(M_res, Z, S2, logS2, expected(Z, S2, mask), s, Y, w, gM, gPS);
    }

    // The same at given expected counts A (ZIPLN: A_eff = (1-R) ⊙ A, see covariance_zipln.h)
    template <typename State>
    static double vestep_obj_grad_A(
        const arma::mat & M_res, const arma::mat & Z,
        const arma::mat & S2,   const arma::mat & logS2,
        const arma::mat & A,    const State & s,
        const arma::mat & Y,    const arma::vec & w,
        arma::mat & gM, arma::mat & gPS)
    {
        arma::mat MO;
        const double data_term = vestep_core(M_res, Z, S2, logS2, A, s, Y, w, gM, gPS, MO);
        return data_term + penalty_M(MO, M_res, w) + Derived::penalty_S(S2, s, w);
    }

    // M step: Omega profiled from (M_res, S2) by State::update (the fixed covariance
    // overrides it by a no-op)
    template <typename State>
    static void mstep(State & s, const arma::mat & M_res, const arma::mat & S2,
                      const arma::vec & w, double w_bar, arma::uword /*p*/) {
        s.update(M_res, S2, w, w_bar);
    }

    // Profiled joint objective + gradient: Omega is profiled from (M_res, S2) at
    // every eval. Same gradient as with a fixed Omega (envelope theorem); in the
    // value, the quadratic penalty collapses to elbo_cov.
    template <typename State>
    static double profile_and_grad(
        State & s,
        const arma::mat & M_res, const arma::mat & Z,
        const arma::mat & S2,   const arma::mat & logS2,
        const arma::mat & Y,    const arma::vec & w,
        double w_bar, arma::uword p,
        arma::mat & gM, arma::mat & gPS,
        const arma::mat & mask = arma::mat())
    {
        s.update(M_res, S2, w, w_bar);
        arma::mat MO;
        const double data_term = vestep_core(M_res, Z, S2, logS2, expected(Z, S2, mask), s, Y, w, gM, gPS, MO);
        return data_term - Derived::elbo_cov(s, w_bar, p);
    }

    // Gradient in (M, ψ) and the cell-wise 2×2 diagonal blocks of the Hessian
    // (h_mm, h_mp, h_pp, with det their clamped determinant), used by the cell-wise
    // Newton step and as the preconditioner of the Newton-CG step (newton_cg_step).
    template <typename State>
    static void joint_blocks(
        const arma::mat & M, const State & s,
        const arma::mat & A, const arma::mat & S2,
        const arma::mat & Y, const arma::vec & w,
        arma::mat & grad_M, arma::mat & grad_psi, arma::mat & MO,
        arma::mat & h_mm, arma::mat & h_mp, arma::mat & h_pp, arma::mat & det)
    {
        MO = Derived::times_Omega(M, s);
        const arma::mat AS2      = A % S2;
        const arma::mat diag_AS2 = Derived::diag_scale(S2, s);

        grad_M   = MO + A - Y;                   grad_M.each_col()   %= w;
        grad_psi = 0.5 * (AS2 + diag_AS2 - 1.0); grad_psi.each_col() %= w;

        h_pp = 0.5 * (S2 % Derived::add_diag(A % (1.0 + 0.5*S2), s)); h_pp.each_col() %= w;
        h_mp = 0.5 * AS2;                                             h_mp.each_col() %= w;
        h_mm = Derived::add_diag(A, s);                               h_mm.each_col() %= w;

        det = h_mm % h_pp - h_mp % h_mp;
        det.clamp(1e-20, arma::datum::inf);
    }

    // Solves the cell-wise 2×2 systems [h_mm h_mp; h_mp h_pp] (out_M, out_psi) = (r_M, r_psi)
    static void solve_blocks(
        const arma::mat & h_mm, const arma::mat & h_mp, const arma::mat & h_pp, const arma::mat & det,
        const arma::mat & r_M, const arma::mat & r_psi,
        arma::mat & out_M, arma::mat & out_psi)
    {
        out_M   = (h_pp % r_M   - h_mp % r_psi) / det;
        out_psi = (h_mm % r_psi - h_mp % r_M  ) / det;
    }

    // Two-level (balancing) preconditioner: the cell-wise 2×2 blocks, corrected on the
    // coarse space Z of the directions of B (see CoarseB; exactly, up to the damping of E),
    //   P = (I - Z E^-1 Z'H) blocks^-1 (I - H Z E^-1 Z') + Z E^-1 Z',
    // with Z C = (X C, -ratio ⊙ X C), Z'r = X'(r_M - ratio ⊙ r_psi), H Z C = (wd ⊙ X C, 0).
    // Symmetric positive definite; cost O(n d p) on top of the blocks.
    static void solve_two_level(
        const arma::mat & h_mm, const arma::mat & h_mp, const arma::mat & h_pp, const arma::mat & det,
        const CoarseB & cb, const arma::mat & r_M, const arma::mat & r_psi,
        arma::mat & out_M, arma::mat & out_psi)
    {
        if (!cb.active()) { solve_blocks(h_mm, h_mp, h_pp, det, r_M, r_psi, out_M, out_psi); return; }
        // element-wise work fused in three passes (it dominates the cost of this step)
        const arma::mat & X = *cb.X;
        const arma::uword N = r_M.n_elem;
        const double *rm = r_M.memptr(), *rp = r_psi.memptr(), *ra = cb.ratio.memptr(), *wd = cb.wd.memptr(),
                     *mm = h_mm.memptr(), *mp = h_mp.memptr(), *pp = h_pp.memptr(), *dt = det.memptr();
        arma::mat T(arma::size(r_M));
        double * t = T.memptr();
        for (arma::uword k = 0; k < N; k++) t[k] = rm[k] - ra[k] * rp[k];               // Z'r = X' T
        const arma::mat XC1 = X * cb.solve(X.t() * T);
        out_M.set_size(arma::size(r_M)); out_psi.set_size(arma::size(r_M));
        double *om = out_M.memptr(), *op = out_psi.memptr();
        const double * x1 = XC1.memptr();
        for (arma::uword k = 0; k < N; k++) {                                            // blocks^-1 (r - H Z c1)
            const double a = rm[k] - wd[k] * x1[k];
            om[k] = (pp[k] * a - mp[k] * rp[k]) / dt[k];
            op[k] = (mm[k] * rp[k] - mp[k] * a) / dt[k];
            t[k]  = wd[k] * om[k];                                                       // (HZ)' z = X' T
        }
        const arma::mat XC2 = X * cb.solve(X.t() * T);
        const double * x2 = XC2.memptr();
        for (arma::uword k = 0; k < N; k++) {
            const double D = x1[k] - x2[k];
            om[k] += D;
            op[k] -= ra[k] * D;
        }
    }

    // Truncated Newton step (Newton-CG) in (M, ψ = log S²), Omega fixed, B profiled.
    // The cell-wise 2×2 step ignores the coupling of the cells through Omega (off its
    // diagonal) and through the profiling of B; on small counts (A ≈ 0) the diagonal of the
    // Hessian is far from dominant and that step converges slowly. Here the Newton system
    //   H_mm v = w ⊙ (A ⊙ v + Q v Omega),  H_mp = h_mp,  H_pp = h_pp  (cell-wise)
    // is solved by at most cg_max conjugate gradient iterations preconditioned by the 2×2
    // blocks (the first iterate is the cell-wise step, up to its length), stopped at a
    // relative residual cg_tol. With a non-empty coarse basis Xc (= X, when B is profiled),
    // the preconditioner is two-level (solve_two_level): the directions of B, the slowest
    // ones of the cell-wise step, are solved exactly at no extra product by Omega. Q is the projection of the profiling of B (`project`,
    // V -> V - X P_X V, with P_X = (X'WX)^{-1} X'W, or (X'WX + K)^{-1} X'W with a ridge, Kc its
    // curvature on the coarse space). Each iteration
    // costs one product by Omega; the step, Q step and Q step Omega are accumulated along
    // the iterations, so that the line search needs no further product.
    // Outputs: the gradient (grad_M, grad_psi), MO = M Omega, the step and its projections.
    template <typename State, typename Project>
    static void newton_cg_step(
        const arma::mat & M, const State & s,
        const arma::mat & A, const arma::mat & S2,
        const arma::mat & Y, const arma::vec & w,
        Project && project, const arma::mat & Xc, int cg_max, double cg_tol,
        arma::mat & grad_M, arma::mat & grad_psi, arma::mat & MO,
        arma::mat & step_M, arma::mat & step_psi,
        arma::mat & Q_step, arma::mat & QstepO,
        const arma::mat & Kc = arma::mat())
    {
        arma::mat h_mm, h_mp, h_pp, det;
        joint_blocks(M, s, A, S2, Y, w, grad_M, grad_psi, MO, h_mm, h_mp, h_pp, det);
        const CoarseB cb(Xc, A, w, h_mm, h_mp, h_pp, Kc);
        if (cg_max <= 1) {
            // a single preconditioned step (two-level, or cell-wise), of unit length as the
            // cell-wise Newton step: no conjugate gradient bookkeeping
            solve_two_level(h_mm, h_mp, h_pp, det, cb, grad_M, grad_psi, step_M, step_psi);
            Q_step = project(step_M);
            QstepO = Derived::times_Omega(Q_step, s);
            return;
        }
        step_M.zeros(arma::size(grad_M)); step_psi.zeros(arma::size(grad_M));
        Q_step.zeros(arma::size(grad_M)); QstepO.zeros(arma::size(grad_M));
        arma::mat r_M = grad_M, r_psi = grad_psi, z_M, z_psi;
        solve_two_level(h_mm, h_mp, h_pp, det, cb, r_M, r_psi, z_M, z_psi);
        arma::mat s_M = z_M, s_psi = z_psi;
        double rz = arma::accu(r_M % z_M) + arma::accu(r_psi % z_psi);
        const double tol = cg_tol * std::sqrt(arma::accu(arma::square(grad_M)) + arma::accu(arma::square(grad_psi)));
        for (int k = 0; k < cg_max; k++) {
            const arma::mat Qs  = project(s_M);
            const arma::mat QsO = Derived::times_Omega(Qs, s);
            arma::mat H_M = A % s_M + QsO;  H_M.each_col() %= w;  H_M += h_mp % s_psi;
            const arma::mat H_psi = h_mp % s_M + h_pp % s_psi;
            const double curv = arma::accu(s_M % H_M) + arma::accu(s_psi % H_psi);
            if (curv <= 0.0) {
                // negative curvature: keep the iterate, or the preconditioned gradient
                if (k == 0) { step_M = s_M; step_psi = s_psi; Q_step = Qs; QstepO = QsO; }
                break;
            }
            const double a = rz / curv;
            step_M += a * s_M; step_psi += a * s_psi; Q_step += a * Qs; QstepO += a * QsO;
            r_M -= a * H_M; r_psi -= a * H_psi;
            if (k == cg_max - 1 ||
                std::sqrt(arma::accu(arma::square(r_M)) + arma::accu(arma::square(r_psi))) <= tol) break;
            solve_two_level(h_mm, h_mp, h_pp, det, cb, r_M, r_psi, z_M, z_psi);
            const double rz_new = arma::accu(r_M % z_M) + arma::accu(r_psi % z_psi);
            s_M   = z_M   + (rz_new / rz) * s_M;
            s_psi = z_psi + (rz_new / rz) * s_psi;
            rz = rz_new;
        }
    }

private:
    // Expected counts A = exp(Z + S2/2), masked on the missing counts, if any (see PlnData)
    static arma::mat expected(const arma::mat & Z, const arma::mat & S2, const arma::mat & mask) {
        arma::mat A = arma::exp(Z + 0.5 * S2);
        if (mask.n_elem > 0) A %= mask;
        return A;
    }

    // Shared core: MO, gradients and the data-fit term (no covariance penalty —
    // callers above add either the explicit penalty_M/penalty_S or -elbo_cov)
    template <typename State>
    static double vestep_core(
        const arma::mat & M_res, const arma::mat & Z,
        const arma::mat & S2,   const arma::mat & logS2,
        const arma::mat & A,    const State & s,
        const arma::mat & Y,    const arma::vec & w,
        arma::mat & gM, arma::mat & gPS, arma::mat & MO)
    {
        MO  = Derived::times_Omega(M_res, s);
        gM  = MO + A - Y;                                            gM.each_col()  %= w;
        gPS = 0.5 * (Derived::diag_scale(S2, s) + S2 % A - 1.0);   gPS.each_col() %= w;
        return arma::accu(w.t() * (A - Y % Z - 0.5 * logS2));
    }
};

// ─────────────────────────────────────────────────────────────────────────────
// Line search of the Newton VE steps (builtin_optim_pln.h, builtin_optim_zipln.h).
//
// VePoint: a point (M, M_res = M - X B, psi = log S2) and the quantities derived from
// it, S2 = exp(psi), Z = O + M and the expected counts A, carried along instead of
// recomputed: the point accepted by the line search becomes the current point as is.
//
// armijo_line_search: backtracking along a Newton step (step_M on M, Q_step on M_res,
// step_psi on psi) from the objective f0 and the directional derivative slope at pt,
// halving the step until a sufficient decrease (Armijo), at most 20 times; the last
// halved step is taken otherwise. expected(Z, S2) gives A, objective(t, alpha) the
// objective at the trial point t, for a step of length alpha. Returns the objective
// at the new point.
// ─────────────────────────────────────────────────────────────────────────────
struct VePoint { arma::mat M, M_res, psi, S2, Z, A; };

template <typename Expected, typename Objective>
double armijo_line_search(VePoint & pt, const arma::mat & O,
                          const arma::mat & step_M, const arma::mat & Q_step, const arma::mat & step_psi,
                          double f0, double slope, Expected && expected, Objective && objective)
{
    constexpr double c1 = 1e-4;
    VePoint t;
    auto trial = [&](double alpha) -> double {
        t.M_res = pt.M_res - alpha * Q_step;
        t.psi   = pt.psi   - alpha * step_psi;
        t.S2    = arma::exp(t.psi);
        t.M     = pt.M     - alpha * step_M;
        t.Z     = O + t.M;
        t.A     = expected(t.Z, t.S2);
        return objective(t, alpha);
    };
    double alpha = 1.0, obj = trial(alpha);
    for (int ls = 1; ls <= 20 && !(obj <= f0 + c1 * alpha * slope); ls++) {   // (a NaN is no decrease)
        alpha *= 0.5;
        obj = trial(alpha);
    }
    pt = std::move(t);
    return obj;
}

// ─────────────────────────────────────────────────────────────────────────────
// Shared base for the dense Omega variants (Full, Fixed, Genetic): the
// primitives required by CovTraitsBase, plus final_loglik.
// ─────────────────────────────────────────────────────────────────────────────
struct DenseOmegaImpl {
    struct State {
        arma::mat Omega;
        arma::vec diag_Omega;
    };

    static arma::mat times_Omega(const arma::mat & M, const State & s) { return M * s.Omega; }

    static arma::mat diag_scale(const arma::mat & S2, const State & s) {
        return S2.each_row() % s.diag_Omega.t();
    }

    static arma::mat add_diag(arma::mat X, const State & s) {
        X.each_row() += s.diag_Omega.t();
        return X;
    }

    static double penalty_S(const arma::mat & S2, const State & s, const arma::vec & w) {
        return 0.5 * arma::dot(s.diag_Omega, (w.t() * S2).t());
    }

    static arma::vec final_loglik(const arma::mat & Y, const arma::vec & kY, const arma::mat & Z, const arma::mat & A,
                                   const arma::mat & M, const arma::mat & psi, const State & s) {
        const arma::mat S2 = arma::exp(psi);
        return arma::sum(Y % Z - A + 0.5 * psi
                       - 0.5 * ((M * s.Omega) % M + S2 * arma::diagmat(s.Omega)), 1)
             + 0.5 * std::real(arma::log_det(s.Omega)) + kY;
    }
};

// ─────────────────────────────────────────────────────────────────────────────
// Full (dense p×p) covariance
// ─────────────────────────────────────────────────────────────────────────────
struct FullCovTraits : DenseOmegaImpl, CovTraitsBase<FullCovTraits> {
    struct State : DenseOmegaImpl::State {
        arma::mat Sigma;
        double log_det_Sigma = 0.0;  // cached by update() — avoids a second Cholesky in elbo_cov

        State(const arma::mat & M, const arma::mat & S2, const arma::vec & w, double w_bar) {
            update(M, S2, w, w_bar);
        }
        explicit State(const arma::mat & omega) {
            Omega      = omega;
            diag_Omega = arma::diagvec(omega);
        }
        void update(const arma::mat & M, const arma::mat & S2, const arma::vec & w, double w_bar) {
            Sigma      = (1./w_bar) * (M.t() * (M.each_col() % w) + arma::diagmat(w.t() * S2));
            Omega      = arma::inv_sympd(Sigma);
            diag_Omega = arma::diagvec(Omega);
            // log det by a Cholesky factorization, half the cost of an LU (a single Cholesky
            // for both is slower for large p: R⁻¹ R⁻ᵀ is a general product, unlike potri)
            if (!arma::log_det_sympd(log_det_Sigma, Sigma)) {
                double sign;
                arma::log_det(log_det_Sigma, sign, Sigma);
            }
        }
    };

    static double elbo_cov(const State & s, double w_bar, arma::uword /*p*/) {
        return -0.5 * w_bar * s.log_det_Sigma;
    }

    static Rcpp::List output_cov(const arma::mat & /*M*/, const arma::mat & /*S2*/,
                                  const arma::vec & /*w*/, double /*w_bar*/, const State & s) {
        return Rcpp::List::create(Rcpp::Named("Sigma", s.Sigma), Rcpp::Named("Omega", s.Omega));
    }

    static constexpr bool has_em = true;
};

// ─────────────────────────────────────────────────────────────────────────────
// Diagonal covariance
// ─────────────────────────────────────────────────────────────────────────────
struct DiagonalCovTraits : CovTraitsBase<DiagonalCovTraits> {
    struct State {
        arma::rowvec omega2;
        arma::rowvec sigma2;

        State(const arma::mat & M, const arma::mat & S2, const arma::vec & w, double w_bar) {
            update(M, S2, w, w_bar);
        }
        explicit State(const arma::mat & omega_mat) {
            omega2 = arma::diagvec(omega_mat).t();
            sigma2 = arma::pow(omega2, -1);
        }
        void update(const arma::mat & M, const arma::mat & S2, const arma::vec & w, double w_bar) {
            sigma2 = arma::clamp(w.t() * (M % M + S2) / w_bar, 1e-20, arma::datum::inf);
            omega2 = arma::pow(sigma2, -1);
        }
    };

    static arma::mat times_Omega(const arma::mat & M, const State & s) { return M.each_row() % s.omega2; }

    static arma::mat diag_scale(const arma::mat & S2, const State & s) { return S2.each_row() % s.omega2; }

    static arma::mat add_diag(arma::mat X, const State & s) {
        X.each_row() += s.omega2;
        return X;
    }

    static double penalty_S(const arma::mat & S2, const State & s, const arma::vec & w) {
        return 0.5 * arma::as_scalar((w.t() * S2) * s.omega2.t());
    }

    static double elbo_cov(const State & s, double w_bar, arma::uword /*p*/) {
        return -0.5 * w_bar * arma::accu(arma::log(s.sigma2));
    }

    static arma::vec final_loglik(const arma::mat & Y, const arma::vec & kY, const arma::mat & Z, const arma::mat & A,
                                   const arma::mat & M, const arma::mat & psi, const State & s) {
        const arma::mat S2    = arma::exp(psi);
        const arma::vec omega2_v = s.omega2.t();
        return arma::sum(Y % Z - A + 0.5 * psi, 1)
             - 0.5 * (M % M + S2) * omega2_v
             + 0.5 * arma::accu(arma::log(omega2_v)) + kY;
    }

    static Rcpp::List output_cov(const arma::mat & /*M*/, const arma::mat & /*S2*/,
                                  const arma::vec & /*w*/, double /*w_bar*/, const State & s) {
        arma::uword p = s.omega2.n_elem;
        arma::sp_mat Sigma_out(p, p); Sigma_out.diag() = s.sigma2.t();
        arma::sp_mat Omega_out(p, p); Omega_out.diag() = s.omega2.t();
        return Rcpp::List::create(Rcpp::Named("Sigma", Sigma_out), Rcpp::Named("Omega", Omega_out));
    }

    static constexpr bool has_em = true;
};

// ─────────────────────────────────────────────────────────────────────────────
// Spherical covariance (scalar sigma²)
// ─────────────────────────────────────────────────────────────────────────────
struct SphericalCovTraits : CovTraitsBase<SphericalCovTraits> {
    struct State {
        double omega2;
        double sigma2;

        State(const arma::mat & M, const arma::mat & S2, const arma::vec & w, double w_bar) {
            update(M, S2, w, w_bar);
        }
        explicit State(const arma::mat & omega_mat)
            : omega2(omega_mat(0, 0)), sigma2(1.0 / omega_mat(0, 0)) {}
        void update(const arma::mat & M, const arma::mat & S2, const arma::vec & w, double w_bar) {
            arma::uword p = M.n_cols;
            sigma2 = arma::accu(w.t() * (M % M + S2)) / (double(p) * w_bar);
            omega2 = 1.0 / sigma2;
        }
    };

    static arma::mat times_Omega(const arma::mat & M, const State & s) { return s.omega2 * M; }

    static arma::mat diag_scale(const arma::mat & S2, const State & s) { return s.omega2 * S2; }

    static arma::mat add_diag(arma::mat X, const State & s) { return X + s.omega2; }

    static double penalty_S(const arma::mat & S2, const State & s, const arma::vec & w) {
        return 0.5 * s.omega2 * arma::dot(w, arma::sum(S2, 1));
    }

    static double elbo_cov(const State & s, double w_bar, arma::uword p) {
        return -0.5 * w_bar * double(p) * std::log(s.sigma2);
    }

    static arma::vec final_loglik(const arma::mat & Y, const arma::vec & kY, const arma::mat & Z, const arma::mat & A,
                                   const arma::mat & M, const arma::mat & psi, const State & s) {
        const arma::mat S2 = arma::exp(psi);
        return arma::sum(Y % Z - A - 0.5 * (M % M + S2) / s.sigma2 + 0.5 * (psi - std::log(s.sigma2)), 1)
             + kY;
    }

    static Rcpp::List output_cov(const arma::mat & M, const arma::mat & /*S2*/,
                                  const arma::vec & /*w*/, double /*w_bar*/, const State & s) {
        arma::uword p = M.n_cols;
        arma::sp_mat Sigma_out(p, p); Sigma_out.diag().fill(s.sigma2);
        arma::sp_mat Omega_out(p, p); Omega_out.diag().fill(s.omega2);
        return Rcpp::List::create(Rcpp::Named("Sigma", Sigma_out), Rcpp::Named("Omega", Omega_out));
    }

    static constexpr bool has_em = true;
};

// ─────────────────────────────────────────────────────────────────────────────
// Fixed covariance (Omega provided externally, not estimated)
// ─────────────────────────────────────────────────────────────────────────────
struct FixedCovTraits : DenseOmegaImpl, CovTraitsBase<FixedCovTraits> {
    struct State : DenseOmegaImpl::State {
        explicit State(const arma::mat & omega) {
            Omega      = omega;
            diag_Omega = arma::diagvec(omega);
        }
    };

    static void mstep(State & /*s*/, const arma::mat & /*M*/, const arma::mat & /*S2*/,
                      const arma::vec & /*w*/, double /*w_bar*/, arma::uword /*p*/) {}

    static double elbo_cov(const State & /*s*/, double /*w_bar*/, arma::uword /*p*/) {
        return 0.0;
    }

    static Rcpp::List output_cov(const arma::mat & M, const arma::mat & S2,
                                  const arma::vec & w, double w_bar, const State & s) {
        arma::mat Sigma = (M.t() * (M.each_col() % w) + arma::diagmat(w.t() * S2)) / w_bar;
        return Rcpp::List::create(Rcpp::Named("Sigma", Sigma), Rcpp::Named("Omega", s.Omega));
    }

    static constexpr bool has_em = false;
};

// ─────────────────────────────────────────────────────────────────────────────
// Genetic / heritability covariance: Sigma = sigma2 * (rho * C + (1-rho) * I_p),
// C a fixed p×p correlation matrix supplied by the user (e.g. a genetic
// relationship matrix). With C = V * diag(Lambda) * V' (eigendecomposition,
// computed once and cached in State — never recomputed by update()):
//   Sigma  = sigma2 * V * diag(u) * V',  u_j = rho * Lambda_j + (1 - rho)
//   Omega  =          V * diag(1 / (sigma2 * u)) * V'
// sigma2 has a closed form given rho; rho is found by 1-D bisection on its
// profiled gradient (see VEM-PLN-struct_var.tex, section "A covariance modeling
// heritability"). Omega being dense, the primitives are those of DenseOmegaImpl.
// ─────────────────────────────────────────────────────────────────────────────
struct GeneticCovTraits : DenseOmegaImpl, CovTraitsBase<GeneticCovTraits> {
    struct State : DenseOmegaImpl::State {
        arma::mat V;
        arma::vec Lambda;
        double sigma2 = 1.0;
        double rho    = 0.5;

        State() = default;
        // VE-step use: Omega given externally (already the result of a previous
        // M-step) — V/Lambda/sigma2/rho are not needed by the VE-step itself.
        explicit State(const arma::mat & omega) {
            Omega      = omega;
            diag_Omega = arma::diagvec(omega);
        }
        // One-time eigendecomposition of the fixed correlation matrix C; call
        // update() right after to get (rho, sigma2, Omega).
        static State from_correlation(const arma::mat & C) {
            State s;
            arma::eig_sym(s.Lambda, s.V, C);
            s.Lambda = arma::clamp(s.Lambda, 0.0, arma::datum::inf);  // guard tiny negative eigenvalues
            return s;
        }
        void update(const arma::mat & M, const arma::mat & S2, const arma::vec & w, double w_bar) {
            const arma::uword p = M.n_cols;
            const arma::mat R = V.t() * (M.t() * (M.each_col() % w) + arma::diagmat(w.t() * S2)) * V;
            const arma::vec Rdiag = arma::diagvec(R);

            rho = solve_rho(Rdiag, w_bar);
            const arma::vec u = arma::clamp(rho * Lambda + (1.0 - rho), 1e-12, arma::datum::inf);
            sigma2 = arma::accu(Rdiag / u) / (double(p) * w_bar);

            Omega      = V * arma::diagmat(1.0 / (sigma2 * u)) * V.t();
            diag_Omega = arma::diagvec(Omega);
        }

    private:
        // Profiled dJ/drho (sigma2 substituted at its closed-form optimum via the
        // envelope theorem) — see proposition "Gradient of J" (heritability) in
        // VEM-PLN-struct_var.tex.
        double dJ_drho(double r, const arma::vec & Rdiag, double w_bar) const {
            const arma::vec u      = arma::clamp(r * Lambda + (1.0 - r), 1e-12, arma::datum::inf);
            const arma::vec lam_m1 = Lambda - 1.0;
            const double s2        = arma::accu(Rdiag / u) / (double(Rdiag.n_elem) * w_bar);
            return -0.5 * w_bar * arma::accu(lam_m1 / u)
                  + 0.5 / s2 * arma::accu(Rdiag % lam_m1 / arma::square(u));
        }
        // Bisection on the sign of dJ/drho over (0,1), where J is unimodal in
        // practice; the nearest boundary if the gradient never changes sign.
        double solve_rho(const arma::vec & Rdiag, double w_bar) const {
            constexpr double eps = 1e-8;
            double lo = eps, hi = 1.0 - eps;
            const double g_lo = dJ_drho(lo, Rdiag, w_bar);
            const double g_hi = dJ_drho(hi, Rdiag, w_bar);
            if (g_lo <= 0.0) return lo;
            if (g_hi >= 0.0) return hi;
            for (int it = 0; it < 60; it++) {
                const double mid = 0.5 * (lo + hi);
                if (dJ_drho(mid, Rdiag, w_bar) > 0.0) lo = mid; else hi = mid;
            }
            return 0.5 * (lo + hi);
        }
    };

    static double elbo_cov(const State & s, double w_bar, arma::uword p) {
        const arma::vec u = arma::clamp(s.rho * s.Lambda + (1.0 - s.rho), 1e-12, arma::datum::inf);
        return -0.5 * w_bar * (double(p) * std::log(s.sigma2) + arma::accu(arma::log(u)));
    }

    static Rcpp::List output_cov(const arma::mat & /*M*/, const arma::mat & /*S2*/,
                                  const arma::vec & /*w*/, double /*w_bar*/, const State & s) {
        const arma::vec u = arma::clamp(s.rho * s.Lambda + (1.0 - s.rho), 1e-12, arma::datum::inf);
        const arma::mat Sigma = s.V * arma::diagmat(s.sigma2 * u) * s.V.t();
        return Rcpp::List::create(
            Rcpp::Named("Sigma",  Sigma),    Rcpp::Named("Omega", s.Omega),
            Rcpp::Named("sigma2", s.sigma2), Rcpp::Named("rho",   s.rho));
    }

    static constexpr bool has_em = true;
};
