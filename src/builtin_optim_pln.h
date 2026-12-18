#pragma once
#include <RcppArmadillo.h>
#include "utils.h"
#include "covariance_pln.h"

// M is the full variational mean of Z_i (= X_i*B + M_res), on input and output.
// B is profiled at every Newton step: B = P_X * M = (X'WX)^{-1} X'W M, and the
// gradient w.r.t. M is the one w.r.t. M_res = M - X*B (envelope theorem).
//
// Outer EM loop (max_em) over an inner VE-step optimizing (M, ψ) jointly at fixed
// Omega, then one M-step for Omega. The VE step is a Newton method: cell-wise 2×2
// step (opts.cg_max <= 1), or truncated Newton step by preconditioned conjugate
// gradients (opts.cg_max > 1, see CovTraitsBase::newton_cg_step). With opts.coarse,
// the preconditioner is two-level (directions of B solved exactly, see CoarseB); with
// cg_max <= 1, the step is then the two-level preconditioned gradient, of unit length.
//
// The EM loop converges linearly, slowly when the latent means of small counts are
// poorly determined (rate 0.994 on microcosm). With opts.accelerate, it is accelerated
// by SQUAREM (Varadhan and Roland, 2008, scheme S3, adaptive bound on the step length):
// the map F is one EM iteration (VE step, then M step) on the state (M, ψ), B being
// profiled; two iterations, then one from the extrapolated state, kept if it does
// better. max_em counts the EM iterations (VE steps).
//
// Ridge (opts.ridge_kappa, opts.ridge_xi): the objective gains the penalty
//   1/2 tr((B - Xi)' K (B - Xi) Omega),  K = diag(kappa),
// kappa sets the weight per covariate, Xi the value B is shrunk towards. Scaled by Omega,
// the profiled B stays affine in M (B = P_X M + B_off). The returned loglik is the bound,
// without the penalty.
template<typename Traits>
Rcpp::List builtin_optimize_pln_impl(
    const PlnData & d,
    arma::mat B, arma::mat M, arma::mat S2,
    typename Traits::State state,
    int maxiter, double ftol, int max_em, double em_tol, double f_shift = 0.0,
    const SolverOptions & opts = SolverOptions()
) {
    const int n          = d.Y.n_rows;
    const arma::uword p  = d.Y.n_cols;
    const double w_bar   = arma::accu(d.w);
    const double c1      = 1e-4;

    const arma::mat Xw   = d.X.each_col() % d.w;
    const arma::mat XtWX = d.X.t() * Xw;

    // ridge penalty (see above): none if kappa is empty or null
    const arma::vec & kappa = opts.ridge_kappa;
    const bool ridge = d.X.n_cols > 0 && kappa.n_elem == d.X.n_cols && arma::any(kappa > 0);
    arma::mat G = XtWX;
    if (ridge) G.diag() += kappa;
    const arma::mat P_X  = (d.X.n_cols > 0) ? arma::solve(G, Xw.t()) : arma::mat(0, n);
    auto project = [&](const arma::mat & V) -> arma::mat { return V - d.X * (P_X * V); };
    arma::mat B_off, Kc;   // B = P_X M + B_off; curvature of the penalty along the directions of B
    arma::vec kappa_inv;
    if (ridge) {
        const arma::mat Xi = opts.ridge_xi.is_empty() ? arma::mat(d.X.n_cols, p, arma::fill::zeros) : opts.ridge_xi;
        B_off     = arma::solve(G, arma::diagmat(kappa) * Xi);
        Kc        = XtWX * arma::solve(G, arma::diagmat(kappa));
        Kc        = 0.5 * (Kc + Kc.t());
        kappa_inv = arma::vec(kappa.n_elem, arma::fill::zeros);
        for (arma::uword k = 0; k < kappa.n_elem; k++) if (kappa[k] > 0) kappa_inv[k] = 1.0 / kappa[k];
    }
    // M_res = M - X B, B profiled
    auto residual = [&](const arma::mat & M) -> arma::mat {
        arma::mat R = project(M);
        if (ridge) R -= d.X * B_off;
        return R;
    };
    // B - Xi = K^{-1} X'W M_res (0 where kappa is null), and the penalty
    auto deviation = [&](const arma::mat & M_res) -> arma::mat {
        return arma::diagmat(kappa_inv) * (Xw.t() * M_res);
    };
    auto penalty = [&](const arma::mat & M_res) -> double {
        if (!ridge) return 0.0;
        const arma::mat E = deviation(M_res);
        return 0.5 * arma::accu((arma::diagmat(kappa) * E) % Traits::times_Omega(E, state));
    };
    // M step of Omega, on the residuals augmented by sqrt(K) (B - Xi) with ridge
    auto mstep = [&](const arma::mat & M_res, const arma::mat & S2) {
        if (!ridge) { Traits::mstep(state, M_res, S2, d.w, w_bar, p); return; }
        const arma::mat E = arma::diagmat(arma::sqrt(kappa)) * deviation(M_res);
        Traits::mstep(state, arma::join_cols(M_res, E), arma::join_cols(S2, arma::mat(E.n_rows, p, arma::fill::zeros)),
                      arma::join_cols(d.w, arma::vec(E.n_rows, arma::fill::ones)), w_bar, p);
    };

    std::vector<double> objective_vec;
    int last_status  = 5;
    // tolerance of the VE steps: ftol, or the final one (the tighter of ftol and em_tol)
    // when the VE step is the whole optimization (fixed covariance)
    double ve_tol = Traits::has_em ? ftol : std::min(ftol, em_tol);

    // Current point: (M, M_res, psi) and the quantities derived from them, S2 = exp(psi),
    // Z = O + M and A = exp(Z + S2/2), carried along instead of recomputed: the point accepted
    // by the line search becomes the current point as is.
    struct Point { arma::mat M, M_res, psi, S2, Z, A; };
    auto make_point = [&](arma::mat M_, arma::mat M_res_, arma::mat psi_, arma::mat S2_) -> Point {
        Point pt;
        pt.M = std::move(M_); pt.M_res = std::move(M_res_); pt.psi = std::move(psi_); pt.S2 = std::move(S2_);
        pt.Z = d.O + pt.M;
        pt.A = arma::exp(pt.Z + 0.5 * pt.S2);
        return pt;
    };

    // ── VE step: optimize (M, ψ) at the current Omega/state, to ftol (relative change of
    // the objective, shifted by f_shift). M_res = M - X*B is carried along: B is implicitly
    // re-profiled from the new M at every step (envelope theorem).
    auto ve_step = [&](Point & pt) {
        double inner_prev = arma::datum::inf;
        for (int it = 0; it < maxiter; it++) {
            arma::mat grad_M, step_M, grad_psi, step_psi, MresO, Q_step, QstepO;
            // Newton step (cell-wise, two-level or Newton-CG, see newton_cg_step), which also
            // returns MO = M_res * Omega and the step times Omega, for a line search free of
            // products by Omega
            Traits::newton_cg_step(pt.M_res, state, pt.A, pt.S2, d.Y, d.w, project, opts.coarse ? d.X : arma::mat(),
                                   std::max(1, opts.cg_max), opts.cg_tol,
                                   grad_M, grad_psi, MresO, step_M, step_psi, Q_step, QstepO, Kc);
            // exact directional derivative (W M_res Omega is orthogonal to (I - Q) step)
            double slope = -arma::accu(grad_M % step_M) - arma::accu(grad_psi % step_psi);
            if (slope >= 0) slope = -(arma::accu(arma::square(grad_M)) + arma::accu(arma::square(grad_psi)));
            const double f0 = Traits::objective(pt.M_res, pt.Z, pt.S2, pt.psi, MresO, state, d.Y, d.w, pt.A) + penalty(pt.M_res);
            // overflowed starting point (e.g. extrapolated by SQUAREM, which then rejects it):
            // no descent is possible, and the convergence test would never pass
            if (!std::isfinite(f0)) { objective_vec.push_back(f0); break; }
            // Line search. M_res -= alpha*Q_step and MresO -= alpha*QstepO follow from the
            // envelope theorem (B is implicitly re-profiled from the new M), so they're carried
            // forward without ever recomputing B = P_X*M or X*B inside this loop.
            double alpha = 1.0, obj = 0.0;
            bool accepted = false;
            Point t;
            for (int ls = 0; ls < 20; ls++) {
                t.M_res = pt.M_res - alpha * Q_step;
                t.psi   = pt.psi   - alpha * step_psi;
                t.S2    = arma::exp(t.psi);
                t.M     = pt.M     - alpha * step_M;
                t.Z     = d.O + t.M;
                t.A     = arma::exp(t.Z + 0.5 * t.S2);
                obj = Traits::objective(t.M_res, t.Z, t.S2, t.psi, MresO - alpha * QstepO, state, d.Y, d.w, t.A)
                      + penalty(t.M_res);
                if (obj <= f0 + c1 * alpha * slope) { accepted = true; break; }
                alpha *= 0.5;
            }
            if (accepted) {
                pt = std::move(t);
            } else {
                // no sufficient decrease within 20 halvings: the last (halved) step, evaluated
                pt.M_res -= alpha * Q_step;
                MresO    -= alpha * QstepO;
                pt.M     -= alpha * step_M;
                pt.psi   -= alpha * step_psi;
                pt.S2     = arma::exp(pt.psi);
                pt.Z      = d.O + pt.M;
                pt.A      = arma::exp(pt.Z + 0.5 * pt.S2);
                obj = Traits::objective(pt.M_res, pt.Z, pt.S2, pt.psi, MresO, state, d.Y, d.w, pt.A) + penalty(pt.M_res);
            }
            objective_vec.push_back(obj);
            if (it > 0 && converged(obj + f_shift, inner_prev + f_shift, ve_tol)) break;
            inner_prev = obj;
        }
    };

    // ── Outer ELBO (Omega profiled after the M step), minus the ridge penalty, without the
    // constant f_shift
    auto bound = [&](const Point & pt) -> double {
        return arma::accu(d.w.t() * (d.Y % pt.Z - pt.A + 0.5 * pt.psi)) + Traits::elbo_cov(state, w_bar, p) - penalty(pt.M_res);
    };

    arma::mat psi = arma::log(S2);
    // M_res = M - X*B with B = P_X*M; carried across iterations from here on (see above),
    // so B itself only needs to be recomputed once, at the very end for the returned value.
    Point cur;

    if (!Traits::has_em) {
        // S2 is used as given (not exp(log(S2))), to keep the cell-wise path bit-exact
        cur = make_point(M, residual(M), psi, S2);
        ve_step(cur);
        last_status = 3;   // fixed covariance: inner loop already converged
    } else if (!opts.accelerate) {
        cur = make_point(M, residual(M), psi, S2);
        double elbo_prev = -arma::datum::inf;
        for (int em_iter = 0; em_iter < std::max(1, max_em); em_iter++) {
            ve_step(cur);
            mstep(cur.M_res, cur.S2);
            const double elbo = bound(cur);
            if (em_iter > 0 && converged(elbo - f_shift, elbo_prev - f_shift, em_tol)) { last_status = 3; break; }
            elbo_prev = elbo;
        }
    } else {
        // SQUAREM. The state (Omega) is the M step of the current point on entry of each
        // map evaluation, and of the point returned on exit.
        auto em_map = [&](Point & pt) -> double {
            ve_step(pt);
            mstep(pt.M_res, pt.S2);
            return bound(pt);
        };
        cur = make_point(M, residual(M), psi, arma::exp(psi));
        double elbo = em_map(cur);
        int n_em = 1;
        double step_max = 1.0;
        while (n_em < max_em) {
            Point P1 = cur;
            const double e1 = em_map(P1);
            Point P2 = P1;
            double e_new = em_map(P2);
            n_em += 2;
            const arma::mat rM = P1.M - cur.M,  rP = P1.psi - cur.psi;
            const arma::mat vM = P2.M - P1.M - rM, vP = P2.psi - P1.psi - rP;
            const double nr = arma::accu(arma::square(rM)) + arma::accu(arma::square(rP));
            const double nv = arma::accu(arma::square(vM)) + arma::accu(arma::square(vP));
            const double alpha = (nv > 0.0) ? std::max(1.0, std::min(step_max, std::sqrt(nr / nv))) : 1.0;
            bool keep_2 = true;
            if (alpha > 1.0 && n_em < max_em) {
                arma::mat Mc = cur.M   + 2.0 * alpha * rM + alpha * alpha * vM;
                arma::mat Pc = cur.psi + 2.0 * alpha * rP + alpha * alpha * vP;
                double ec = -arma::datum::inf;
                Point Pt;
                if (Pc.is_finite() && Mc.is_finite()) {
                    arma::mat Rc = residual(Mc);
                    arma::mat S2c = arma::exp(Pc);
                    Pt = make_point(std::move(Mc), std::move(Rc), std::move(Pc), std::move(S2c));
                    mstep(Pt.M_res, Pt.S2);
                    ec = em_map(Pt);
                    n_em++;
                }
                if (std::isfinite(ec) && ec >= e_new) {
                    cur = std::move(Pt); e_new = ec; keep_2 = false;
                    if (alpha == step_max) step_max *= 4.0;
                } else {
                    step_max = std::max(1.0, step_max / 4.0);
                    mstep(P2.M_res, P2.S2);   // back to the M step of point 2
                }
            } else if (alpha == step_max) step_max *= 4.0;
            if (keep_2) cur = std::move(P2);
            (void) e1;
            const bool done = converged(e_new - f_shift, elbo - f_shift, em_tol);
            elbo = e_new;
            if (done) { last_status = 3; break; }
        }
    }

    M = std::move(cur.M);
    const arma::mat M_res = std::move(cur.M_res);
    psi = std::move(cur.psi);
    S2 = std::move(cur.S2);
    const arma::mat Z = std::move(cur.Z);
    const arma::mat A = std::move(cur.A);
    B = P_X * M;  // only needed for the returned value — computed once here
    if (ridge) B += B_off;

    arma::vec loglik = Traits::final_loglik(d.Y, d.ki_Y(), Z, A, M_res, psi, state);
    Rcpp::List cov_out = Traits::output_cov(M_res, S2, d.w, w_bar, state);
    return make_pln_result(B, M, S2, Z, A, cov_out, loglik, last_status, "newton", objective_vec, (int)objective_vec.size());
}

// ─────────────────────────────────────────────────────────────────────────────
// Generic VE-step Newton optimizer (B and Omega fixed, only M and S updated).
// State must be initialized from a fixed Omega via the explicit constructor.
template<typename Traits>
Rcpp::List builtin_vestep_pln_impl(
    const PlnData & d,
    arma::mat M, arma::mat S2,
    const arma::mat & B, const typename Traits::State & state,
    int maxiter, double ftol, double f_shift = 0.0,
    const SolverOptions & opts = SolverOptions()
) {
    const double c1 = 1e-4;
    const arma::mat XB = d.X * B;

    arma::mat psi = arma::log(S2);

    std::vector<double> objective_vec;
    double obj_prev = arma::datum::inf;
    int total_iter  = 0;

    arma::mat Z     = d.O + M;
    arma::mat A     = arma::exp(Z + 0.5 * S2);
    arma::mat M_res = M - XB;  // carried across iterations: XB is fixed, so M_res moves by the same increment as M

    for (int it = 0; it < maxiter; it++) {
        // Newton step, B fixed (no projection, no coarse space): cell-wise with cg_max <= 1,
        // Newton-CG above. MO = M_res * Omega and dMO = step * Omega are returned for the
        // line search, which then needs no product by Omega.
        arma::mat grad_M, step_M, grad_psi, step_psi, MO, dMO, step_copy;
        Traits::newton_cg_step(M_res, state, A, S2, d.Y, d.w, [](const arma::mat & V) { return V; },
                               arma::mat(), opts.cg_max, opts.cg_tol, grad_M, grad_psi, MO, step_M, step_psi, step_copy, dMO);
        double f0    = Traits::objective(M_res, Z, S2, psi, MO, state, d.Y, d.w, A);
        double slope = -arma::accu(grad_M % step_M) - arma::accu(grad_psi % step_psi);
        // Line search. M_res and MO move by the same alpha*step increments as M (B/XB fixed
        // here, so no re-profiling needed); the accepted trial point (and its objective)
        // becomes the current point as is.
        double alpha = 1.0, obj = 0.0;
        bool accepted = false;
        arma::mat MresT, MOt, psit, S2t, Mt, Zt, At;
        for (int ls = 0; ls < 20; ls++) {
            MresT = M_res - alpha * step_M;
            MOt   = MO    - alpha * dMO;
            psit  = psi   - alpha * step_psi;
            S2t   = arma::exp(psit);
            Mt    = M     - alpha * step_M;
            Zt    = d.O + Mt;
            At    = arma::exp(Zt + 0.5 * S2t);
            obj = Traits::objective(MresT, Zt, S2t, psit, MOt, state, d.Y, d.w, At);
            if (obj <= f0 + c1 * alpha * slope) { accepted = true; break; }
            alpha *= 0.5;
        }
        if (accepted) {
            M_res = std::move(MresT); MO = std::move(MOt); M = std::move(Mt); psi = std::move(psit);
            S2 = std::move(S2t); Z = std::move(Zt); A = std::move(At);
        } else {
            // no sufficient decrease within 20 halvings: the last (halved) step, evaluated
            M_res -= alpha * step_M;
            MO    -= alpha * dMO;
            M     -= alpha * step_M;
            psi   -= alpha * step_psi;
            S2     = arma::exp(psi);
            Z      = d.O + M;
            A      = arma::exp(Z + 0.5 * S2);
            obj = Traits::objective(M_res, Z, S2, psi, MO, state, d.Y, d.w, A);
        }
        objective_vec.push_back(obj);
        total_iter++;

        if (it > 0 && converged(obj + f_shift, obj_prev + f_shift, ftol)) break;
        obj_prev = obj;
    }

    arma::vec loglik = Traits::final_loglik(d.Y, d.ki_Y(), Z, A, M_res, psi, state);

    return make_vestep_result(M, S2, loglik, 3, "newton", objective_vec, total_iter);
}
