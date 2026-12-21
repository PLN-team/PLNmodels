#pragma once

#include <RcppArmadillo.h>

inline arma::vec logfact(arma::mat y) {
    y.replace(0., 1.);
    return sum(y % log(y) - y + log(8 * pow(y, 3) + 4 * pow(y, 2) + y + 1. / 30.) / 6. + std::log(M_PI) / 2., 1);
}

inline arma::mat logfact_mat(arma::mat y) {
    y.replace(0., 1.);
    return y % log(y) - y + log(8 * pow(y, 3) + 4 * pow(y, 2) + y + 1. / 30.) / 6. + std::log(M_PI) / 2.;
}

inline arma::vec ki(arma::mat y) {
    arma::uword p = y.n_cols;
    return -logfact(std::move(y)) + 0.5 * double(p) ;
}

inline arma::mat logistic(arma::mat M) {
  arma::mat e = arma::trunc_exp(M);
  return e / (1. + e);
}

inline arma::mat logit(arma::mat M) {
  return arma::trunc_log(M) - arma::trunc_log(1 - M) ;
}

// ---- Relative convergence test: |val - prev| < tol * (1 + |prev|) ----
inline bool converged(double val, double prev, double tol) {
    return std::abs(val - prev) < tol * (1.0 + std::abs(prev));
}

// ---- Config extraction for builtin Newton optimizers ----
// Centralises the containsElementNamed pattern used by builtin_optim_pln.*, nlopt_optim_pln.h
// and builtin_optim_plnpca.cpp. Defaults are constructor arguments (not in-class initializers)
// so callers with different historical defaults (e.g. PLNPCA's 10000/1e-9) can opt in without
// changing behavior for the rest of the codebase.
// Options of the builtin PLN solver beyond the tolerances: Newton-CG VE step (cg_max > 1,
// see CovTraitsBase::newton_cg_step) and SQUAREM acceleration of the EM loop (accelerate).
struct SolverOptions {
    int    cg_max     = 1;
    double cg_tol     = 0.1;
    bool   accelerate = false;
    bool   coarse     = false;   // two-level preconditioner (directions of B), see CoarseB
    // ridge penalty on the profiled B (builtin_optimize_pln_impl): 1/2 tr((B - Xi)' K (B - Xi) Omega),
    // K = diag(ridge_kappa) (d), Xi = ridge_xi (d x p); none when ridge_kappa is empty
    arma::vec ridge_kappa;
    arma::mat ridge_xi;
};

struct NewtonConfig {
    int    maxiter;
    double ftol;
    int    max_em;
    double em_tol;
    bool   objective_constant = false;   // see objective_shift()
    SolverOptions opts;
    explicit NewtonConfig(const Rcpp::List & cfg,
                           int default_maxiter = 200, double default_ftol = 1e-8,
                           int default_max_em = 50,    double default_em_tol = 1e-8)
        : maxiter(default_maxiter), ftol(default_ftol), max_em(default_max_em), em_tol(default_em_tol) {
        if (cfg.containsElementNamed("maxeval"))  maxiter = Rcpp::as<int>(cfg["maxeval"]);
        if (cfg.containsElementNamed("ftol_in"))  ftol    = Rcpp::as<double>(cfg["ftol_in"]);
        if (cfg.containsElementNamed("maxit_em")) max_em  = Rcpp::as<int>(cfg["maxit_em"]);
        if (cfg.containsElementNamed("ftol_em"))  em_tol  = Rcpp::as<double>(cfg["ftol_em"]);
        if (cfg.containsElementNamed("objective_constant")) objective_constant = Rcpp::as<bool>(cfg["objective_constant"]);
        if (cfg.containsElementNamed("cg_max"))     opts.cg_max     = Rcpp::as<int>(cfg["cg_max"]);
        if (cfg.containsElementNamed("cg_tol"))     opts.cg_tol     = Rcpp::as<double>(cfg["cg_tol"]);
        if (cfg.containsElementNamed("accelerate")) opts.accelerate = Rcpp::as<bool>(cfg["accelerate"]);
        if (cfg.containsElementNamed("coarse"))     opts.coarse     = Rcpp::as<bool>(cfg["coarse"]);
        if (cfg.containsElementNamed("ridge_kappa")) opts.ridge_kappa = Rcpp::as<arma::vec>(cfg["ridge_kappa"]);
        if (cfg.containsElementNamed("ridge_xi"))    opts.ridge_xi    = Rcpp::as<arma::mat>(cfg["ridge_xi"]);
    }
    // tolerance of a VE step solved on its own (prediction, fixed covariance): the final
    // tolerance, the tighter of ftol_in (inner VE steps of the EM loop) and ftol_em
    double ve_tol() const { return std::min(ftol, em_tol); }
};

// ---- PLN data extraction: Y, X, O, w from the R-side `data` list ----
// Centralises the Rcpp::as<...> pattern replicated across all PLN optimizers (builtin and nlopt).
// The constants of Y below can be given in `data` (see pln_constants()) by the R loops
// that call an optimizer at each of their iterations on the same counts (network and
// ZIPLN fits); they are computed at each call otherwise.
//
// Missing counts (NA, assumed missing at random): the cells of Y that are not finite are
// left out of the Poisson part of the bound, the Gaussian part keeping the whole latent
// vector. They are recorded in `mask` (1 = observed, 0 = missing; empty when every count
// is observed) and set to 0 in Y. Every expression of the bound in A = exp(O + M + S2/2)
// then holds with A replaced by mask ⊙ A (see expected()): data term, gradient, Hessian
// blocks, final log-likelihood; log(0!) = 0 leaves the constants unchanged.
struct PlnData {
    arma::mat Y, X, O;
    arma::vec w;
    arma::mat mask;             // 1 = observed, 0 = missing; empty if no count is missing
    arma::mat lgamma_Y1_given;  // lgamma(Y + 1), empty if not given
    arma::vec ki_Y_given;       // ki(Y), empty if not given
    explicit PlnData(const Rcpp::List & data) :
        Y(Rcpp::as<arma::mat>(data["Y"])),
        X(Rcpp::as<arma::mat>(data["X"])),
        O(Rcpp::as<arma::mat>(data["O"])),
        w(Rcpp::as<arma::vec>(data["w"])) {
        if (!Y.is_finite()) {
            mask.ones(arma::size(Y));
            const arma::uvec miss = arma::find_nonfinite(Y);
            mask.elem(miss).zeros();
            Y.elem(miss).zeros();
        }
        if (data.containsElementNamed("lgamma_Y1")) lgamma_Y1_given = Rcpp::as<arma::mat>(data["lgamma_Y1"]);
        if (data.containsElementNamed("ki_Y"))      ki_Y_given      = Rcpp::as<arma::vec>(data["ki_Y"]);
        if (masked()) {
            if (lgamma_Y1_given.n_elem > 0) lgamma_Y1_given.elem(arma::find(mask == 0)).zeros();
            ki_Y_given.reset();   // computed from the zero-filled counts
        }
    }
    bool masked() const { return mask.n_elem > 0; }
    // A = exp(Z + S2/2), masked: the expected counts seen by the bound
    arma::mat expected(const arma::mat & Z, const arma::mat & S2) const {
        arma::mat A = arma::exp(Z + 0.5 * S2);
        if (masked()) A %= mask;
        return A;
    }
    // the expected counts of every cell (missing ones included), for the fitted values
    arma::mat unmasked(const arma::mat & A, const arma::mat & Z, const arma::mat & S2) const {
        return masked() ? arma::mat(arma::exp(Z + 0.5 * S2)) : A;
    }
    arma::mat lgamma_Y1() const {
        return lgamma_Y1_given.n_elem > 0 ? lgamma_Y1_given : arma::mat(arma::lgamma(Y + 1.0));
    }
    arma::vec ki_Y() const { return ki_Y_given.n_elem > 0 ? ki_Y_given : ki(Y); }
};

// ---- Constant omitted by the PLN objectives ----
// The objectives and ELBOs of the optimizers omit sum_i w_i sum_j log(Y_ij!), which dominates
// them on large counts and makes their relative convergence tests looser than they read. With
// config$objective_constant = TRUE, the tests are made on the objective shifted back by it
// (the values returned are unchanged).
inline double objective_shift(bool objective_constant, const PlnData & d) {
    return objective_constant ? arma::accu(d.w.t() * d.lgamma_Y1()) : 0.0;
}
inline double objective_shift(const Rcpp::List & cfg, const PlnData & d) {
    return objective_shift(cfg.containsElementNamed("objective_constant") && Rcpp::as<bool>(cfg["objective_constant"]), d);
}

// ---- Result assembly for PLN optimizers ----
// Centralises the two Rcpp::List::create shapes replicated across all PLN optimizers.
// "Full" result: joint (B, Sigma/Omega) optimizers (nlopt EM/profiled, builtin Newton).
inline Rcpp::List make_pln_result(
    const arma::mat & B, const arma::mat & M, const arma::mat & S2,
    const arma::mat & Z, const arma::mat & A,
    const Rcpp::List & cov_out,   // List(Sigma, Omega)
    const arma::vec & loglik,     // per-observation log-likelihood Ji (auto-wrapped by Rcpp::Named)
    int status, const char * backend,
    const std::vector<double> & objective_vec, int iterations
) {
    return Rcpp::List::create(
        Rcpp::Named("B",     B               ),
        Rcpp::Named("M",     M               ),
        Rcpp::Named("S2",    S2              ),
        Rcpp::Named("Z",     Z               ),
        Rcpp::Named("A",     A               ),
        Rcpp::Named("Sigma", cov_out["Sigma"]),
        Rcpp::Named("Omega", cov_out["Omega"]),
        Rcpp::Named("Ji",    loglik          ),
        Rcpp::Named("monitoring", Rcpp::List::create(
            Rcpp::Named("status",     status        ),
            Rcpp::Named("backend",    backend       ),
            Rcpp::Named("objective",  objective_vec ),
            Rcpp::Named("iterations", iterations    )
        ))
    );
}

// "Rank" result: like the "Full" shape above, plus the loadings matrix C (PLNPCA only).
inline Rcpp::List make_plnpca_result(
    const arma::mat & B, const arma::mat & C, const arma::mat & M, const arma::mat & S2,
    const arma::mat & Z, const arma::mat & A,
    const Rcpp::List & cov_out,   // List(Sigma, Omega)
    const arma::vec & loglik,
    int status, const char * backend,
    const std::vector<double> & objective_vec, int iterations
) {
    return Rcpp::List::create(
        Rcpp::Named("B",     B               ),
        Rcpp::Named("C",     C               ),
        Rcpp::Named("M",     M               ),
        Rcpp::Named("S2",    S2              ),
        Rcpp::Named("Z",     Z               ),
        Rcpp::Named("A",     A               ),
        Rcpp::Named("Sigma", cov_out["Sigma"]),
        Rcpp::Named("Omega", cov_out["Omega"]),
        Rcpp::Named("Ji",    loglik          ),
        Rcpp::Named("monitoring", Rcpp::List::create(
            Rcpp::Named("status",     status        ),
            Rcpp::Named("backend",    backend       ),
            Rcpp::Named("objective",  objective_vec ),
            Rcpp::Named("iterations", iterations    )
        ))
    );
}

// "VE-step" result: B and Omega fixed, only (M, S2) optimized.
inline Rcpp::List make_vestep_result(
    const arma::mat & M, const arma::mat & S2,
    const arma::vec & loglik,
    int status, const char * backend,
    const std::vector<double> & objective_vec, int iterations
) {
    return Rcpp::List::create(
        Rcpp::Named("M")  = M,
        Rcpp::Named("S2") = S2,
        Rcpp::Named("Ji") = loglik,
        Rcpp::Named("monitoring", Rcpp::List::create(
            Rcpp::Named("status",     status        ),
            Rcpp::Named("backend",    backend       ),
            Rcpp::Named("objective",  objective_vec ),
            Rcpp::Named("iterations", iterations    )
        ))
    );
}

// "ZIPLN VE-step" result: like the "VE-step" shape above, but for the joint
// (M, S2, R) VE-step (B and Omega fixed): R replaces Ji (the R caller computes
// the log-likelihood separately via zipln_vloglik). No B field: the converged
// B was only ever re-profiled for an "informational" return value that no R
// call site reads — dropped along with the solve()/P_X*M that computed it.
inline Rcpp::List make_zipln_vestep_result(
    const arma::mat & M, const arma::mat & S2, const arma::mat & R,
    int status, const char * backend,
    const std::vector<double> & objective_vec, int iterations
) {
    return Rcpp::List::create(
        Rcpp::Named("M")  = M,
        Rcpp::Named("S2") = S2,
        Rcpp::Named("R")  = R,
        Rcpp::Named("monitoring", Rcpp::List::create(
            Rcpp::Named("status",     status        ),
            Rcpp::Named("backend",    backend       ),
            Rcpp::Named("objective",  objective_vec ),
            Rcpp::Named("iterations", iterations    )
        ))
    );
}
