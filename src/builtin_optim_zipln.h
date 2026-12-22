#pragma once
#include <RcppArmadillo.h>
#include "utils.h"
#include "covariance_zipln.h"

// ─────────────────────────────────────────────────────────────────────────────
// Builtin Newton VE-step for ZIPLN: joint (M, ψ = log S², R), Omega fixed.
//
// Same as the inner loop of builtin_optimize_pln_impl (B profiled, joint 2x2
// Newton step), plus:
//   - R set to its conditional optimum R* = σ(A + logit(Pi)) where Y = 0, else 0,
//     at the top of every iteration, and frozen during the Newton step and its
//     line search (∂f/∂R = 0 at R*);
//   - A replaced by A_eff = (1-R) ⊙ A (see covariance_zipln.h);
//   - unit weights (ZIPLN has no observation weights).
// B is re-profiled at every Newton step, which the joint (M, ψ, R) step needs
// to track the optimum.
//
// cg_max > 1: truncated Newton step (Newton-CG). The cell-wise 2×2 step ignores
// the coupling of the cells through Omega (off its diagonal) and through the
// profiling of B (projection Q = I - X P_X). It is slow on the zero counts,
// where A_eff ≈ 0 leaves the diagonal of the Hessian far from dominant. The
// Newton system in (M, ψ), coupling included, is solved by at most cg_max
// conjugate gradient iterations, preconditioned by the 2×2 blocks (the first
// iterate is the cell-wise step, up to its length), stopped at a relative
// residual of cg_tol. Each iteration costs one product by Omega; the step and
// its product by Omega are combinations of the CG directions and of their
// products, so the line search stays free of products (CovTraitsBase::newton_cg_step,
// with unit weights). coarse = true: two-level preconditioner, the directions of B being
// solved exactly (see CoarseB); with cg_max = 1, the step is then the two-level
// preconditioned gradient, of unit length.
template <typename Traits>
Rcpp::List builtin_vestep_zipln_impl(
    const PlnData & d,
    const arma::mat & init_M, const arma::mat & init_S2,
    const arma::mat & Pi, const arma::mat & B,
    const typename Traits::State & state,
    int maxiter, double ftol_rel, const SolverOptions & opts = SolverOptions()
) {
    const int cg_max = opts.cg_max;
    const bool coarse = opts.coarse;
    const bool      do_profile = (d.X.n_cols > 0);
    const arma::mat P_X = do_profile
        ? arma::solve(d.X.t() * d.X, d.X.t(), arma::solve_opts::likely_sympd)
        : arma::mat(0, d.Y.n_rows);

    const ZiplnRContext ctx(Pi, d);
    // expected counts, before the weight 1 - R of the Poisson term
    const auto expected = [](const arma::mat & Z, const arma::mat & S2) -> arma::mat {
        return arma::trunc_exp(Z + 0.5 * S2);
    };

    VePoint pt;
    pt.M     = init_M;                // M_full
    pt.M_res = init_M - d.X * B;      // in null(X') by construction (B = P_X * init_M)
    pt.psi   = arma::log(init_S2);
    pt.S2    = arma::exp(pt.psi);
    pt.Z     = d.O + pt.M;
    pt.A     = expected(pt.Z, pt.S2);

    // V -> Q V, projection on null(X') (identity without covariates)
    auto project = [&](const arma::mat & V) -> arma::mat {
        return do_profile ? arma::mat(V - d.X * (P_X * V)) : V;
    };

    // The objective omits the constant sum log(Y!), which dominates it on large counts (e.g.
    // 5.6e7 against a bound of 2e5 on microcosm) and makes a relative tolerance far looser
    // than it reads. The Newton-CG step tests convergence on the objective shifted back by
    // this constant (the cell-wise step keeps its historical test).
    const bool use_cg = (cg_max > 1) || coarse;
    const double f_shift = use_cg ? arma::accu(d.lgamma_Y1()) : 0.0;

    arma::mat R(arma::size(pt.A), arma::fill::zeros);
    std::vector<double> objective_vec;
    int status = STATUS_MAXIT;

    for (int iter = 0; iter < maxiter; iter++) {
        // Exact conditional optimum of R, frozen for this Newton step + line search.
        R = zipln_update_R(pt.A, ctx);
        const arma::mat one_m_R = ctx.poisson_weight(R);  // 1 - R, 0 on the missing counts
        const arma::mat A_eff   = one_m_R % pt.A;

        // Newton step (cell-wise, two-level or Newton-CG, see newton_cg_step)
        arma::mat grad_M, step_M, grad_psi, step_psi, MresO, Q_step, QstepO;
        CovTraitsBase<Traits>::newton_cg_step(pt.M_res, state, A_eff, pt.S2, d.Y, d.w, project,
                                              (coarse && do_profile) ? d.X : arma::mat(),
                                              std::max(1, cg_max), opts.cg_tol,
                                              grad_M, grad_psi, MresO, step_M, step_psi, Q_step, QstepO);
        // exact directional derivative: Q M Omega = M_res Omega is in null(X')
        double slope = -arma::accu(grad_M % step_M) - arma::accu(grad_psi % step_psi);
        const double f0 = CovTraitsBase<Traits>::objective(pt.M_res, pt.Z, pt.S2, pt.psi, MresO, state, d.Y, d.w, A_eff);
        if (!std::isfinite(f0)) { objective_vec.push_back(f0); break; }   // overflowed starting point
        if (slope >= 0.0) slope = -(arma::accu(arma::square(grad_M)) + arma::accu(arma::square(grad_psi)));

        const double obj = armijo_line_search(pt, d.O, step_M, Q_step, step_psi, f0, slope, expected,
            [&](const VePoint & t, double alpha) {
                return CovTraitsBase<Traits>::objective(t.M_res, t.Z, t.S2, t.psi, MresO - alpha * QstepO,
                                                        state, d.Y, d.w, one_m_R % t.A);
            });
        objective_vec.push_back(obj);
        if (converged(obj + f_shift, f0 + f_shift, ftol_rel)) { status = STATUS_FTOL; break; }
    }

    return make_zipln_vestep_result(pt.M, pt.S2, R, status, "newton", objective_vec, (int)objective_vec.size());
}

// Extracts params/config and calls builtin_vestep_zipln_impl (one instantiation
// per covariance structure in wrappers_builtin_optim_zipln.cpp)
template <typename Traits>
Rcpp::List builtin_optimize_vestep_zipln_wrapper(
    const Rcpp::List & data, const Rcpp::List & params, const Rcpp::List & config
) {
    const PlnData d(data);
    const auto init_M  = Rcpp::as<arma::mat>(params["M"]);
    const auto init_S2 = Rcpp::as<arma::mat>(params["S2"]);
    const auto Pi      = Rcpp::as<arma::mat>(params["Pi"]);
    const auto B       = Rcpp::as<arma::mat>(params["B"]);
    const auto Omega   = Rcpp::as<arma::mat>(params["Omega"]);
    const NewtonConfig cfg(config);   // cg_max = 1 (default) gives the cell-wise step
    typename Traits::State state(Omega);
    return builtin_vestep_zipln_impl<Traits>(d, init_M, init_S2, Pi, B, state, cfg.maxiter, cfg.ftol, cfg.opts);
}
