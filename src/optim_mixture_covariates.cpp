#include <RcppArmadillo.h>

// [[Rcpp::depends(RcppArmadillo)]]

// ─────────────────────────────────────────────────────────────────────────────
// M step of the covariate effects Theta (d x p) shared by the components of a PLN
// mixture (PLNmixturefit$optimize_covariates() and $profile_covariates()).
//
// Theta enters the Poisson part of the bound through the full latent means
// F_k = M_k + X Theta of the components, the same way as their latent means M_k:
// a step on Theta at fixed M_k alone zigzags with the VE steps of the components.
// The M step chains two steps:
//   - optim_mixture_theta_poisson: Poisson part at fixed M_k (F_k moves along X);
//   - optim_mixture_theta_profiled: Gaussian part at fixed F_k, Theta profiled as B
//     in PLN, the M_k shifted by X (Theta_old - Theta).
// ─────────────────────────────────────────────────────────────────────────────

// Relative damping of systems that can be singular (a factor with all its levels, a species
// absent from a level); increments are solved, to stay close to the current point.
static arma::mat damped(arma::mat H) {
    H.diag() += 1e-10 * std::max(arma::trace(H) / H.n_rows, 1e-300);
    return H;
}

// Poisson part of the bound in Theta, at fixed latent means M_k and variances S2_k:
//   sum_ij tau_A_ij exp((X Theta)_ij) - tau_Y_ij (X Theta)_ij,
// with tau_A = sum_k tau_k * exp(O + M_k + S2_k / 2) and tau_Y = (sum_k tau_k) * Y.
// Separable by species, each a Poisson regression with offsets, convex in dimension d:
// Newton's method, step halved until a sufficient decrease, warm-started at Theta.
// Missing counts (non-finite Y) are left out.
// [[Rcpp::export]]
arma::mat optim_mixture_theta_poisson(
    const arma::mat & X,       // covariates (n, d)
    const arma::mat & Y,       // counts (n, p)
    const arma::mat & O,       // offsets, without the covariate effects (n, p)
    const arma::mat & tau,     // posterior probabilities (n, K)
    const Rcpp::List & M,      // latent means of the components, K matrices (n, p)
    const Rcpp::List & S2,     // latent variances of the components, K matrices (n, p)
    const arma::mat & Theta,   // starting point (d, p)
    int maxit = 50, double tol = 1e-12
) {
    const arma::uword p = Y.n_cols, K = tau.n_cols;
    // the posterior probabilities are fixed: tau_A and tau_Y are computed once
    arma::mat tau_A(arma::size(Y), arma::fill::zeros);
    for (arma::uword k = 0; k < K; k++) {
        const arma::mat M_k  = Rcpp::as<arma::mat>(M[k]);
        const arma::mat S2_k = Rcpp::as<arma::mat>(S2[k]);
        tau_A += arma::exp(O + M_k + 0.5 * S2_k).eval().each_col() % tau.col(k);
    }
    arma::mat tau_Y = Y.each_col() % arma::sum(tau, 1);
    if (!Y.is_finite()) {
        const arma::uvec miss = arma::find_nonfinite(Y);
        tau_A.elem(miss).zeros();
        tau_Y.elem(miss).zeros();
    }

    arma::mat Theta_out = Theta;
    for (arma::uword j = 0; j < p; j++) {
        const arma::vec a = tau_A.col(j), y = tau_Y.col(j);
        arma::vec theta = Theta.col(j);
        auto objective = [&](const arma::vec & t) {
            const arma::vec eta = X * t;
            return arma::accu(a % arma::exp(eta) - y % eta);
        };
        double f = objective(theta);
        for (int it = 0; it < maxit; it++) {
            const arma::vec A = a % arma::exp(X * theta);
            const arma::vec g = X.t() * (A - y);
            const arma::mat H = damped(X.t() * (X.each_col() % A));
            arma::vec step;
            if (!arma::solve(step, H, g, arma::solve_opts::likely_sympd)) break;
            const double decrement = arma::dot(g, step);
            if (decrement <= tol * std::max(std::abs(f), 1.0)) break;
            double alpha = 1.0, f_new = f;
            arma::vec theta_new;
            do {
                theta_new = theta - alpha * step;
                f_new = objective(theta_new);
                if (f_new <= f - 1e-4 * alpha * decrement) break;
                alpha /= 2.0;
            } while (alpha > 1e-10);
            if (!(f_new <= f)) break;
            theta = theta_new; f = f_new;
        }
        Theta_out.col(j) = theta;
    }
    return Theta_out;
}

// Solves sum_k C_k Theta Omega_k = D in Theta (d x p) by conjugate gradient, the
// operator being symmetric positive definite; preconditioned by the d x d block of each
// species, sum_k Omega_k[j, j] C_k, and warm-started at Theta0.
static arma::mat mixture_theta_cg(
    const std::vector<arma::mat> & C, const std::vector<arma::mat> & Omega,
    const arma::mat & D, const arma::mat & Theta0, double tol = 1e-10, int maxit = 500
) {
    const arma::uword d = D.n_rows, p = D.n_cols, K = C.size();
    auto op = [&](const arma::mat & T) {
        arma::mat out(d, p, arma::fill::zeros);
        for (arma::uword k = 0; k < K; k++) out += C[k] * T * Omega[k];
        return out;
    };
    std::vector<arma::mat> blocks_inv(p);
    for (arma::uword j = 0; j < p; j++) {
        arma::mat block(d, d, arma::fill::zeros);
        for (arma::uword k = 0; k < K; k++) block += Omega[k](j, j) * C[k];
        blocks_inv[j] = arma::inv_sympd(damped(block));
    }
    auto precond = [&](const arma::mat & R) {
        arma::mat Z(d, p);
        for (arma::uword j = 0; j < p; j++) Z.col(j) = blocks_inv[j] * R.col(j);
        return Z;
    };
    arma::mat T = Theta0, R = D - op(T), Z = precond(R), P = Z;
    double rz = arma::accu(R % Z);
    const double norm_D = arma::norm(D, "fro");
    for (int it = 0; it < maxit; it++) {
        if (arma::norm(R, "fro") <= tol * norm_D) break;
        const arma::mat AP = op(P);
        const double alpha = rz / arma::accu(P % AP);
        T += alpha * P; R -= alpha * AP;
        Z = precond(R);
        const double rz_new = arma::accu(R % Z);
        P = Z + (rz_new / rz) * P; rz = rz_new;
    }
    return T;
}

// Gaussian part of the bound in (Theta, mu_k), at fixed full latent means
// F_k = M_k + X Theta_old, ridge on the group means included:
//   sum_k sum_i tau_ik (F_ik - mu_k - Theta' x_i)' Omega_k (F_ik - mu_k - Theta' x_i)
//   + kappa sum_k (mu_k - xi)' Omega_k (mu_k - xi).
// The group means are eliminated, mu_k(Theta) = a_k - b_k' X Theta with
// a_k = (tau_k' F_k + kappa xi) / n_k, b_k = tau_k / n_k, n_k = sum_i tau_ik + kappa, and
// Theta solves the normal equations sum_k C_k Theta Omega_k = sum_k G_k Omega_k, with
// C_k = X' T_k X - X' tau_k tau_k' X / n_k and G_k = X' T_k (F_k - 1 a_k):
//   - diagonal precisions: one d x d system per species;
//   - proportional precisions Omega_k = c_k Omega_1 (one component, or tied covariances):
//     Omega_1 cancels, a single d x d system;
//   - distinct full precisions: conjugate gradient.
// Returns Theta, the group means mu (K x p) and the latent means M_k shifted by
// X (Theta_old - Theta), which leaves F_k unchanged.
// [[Rcpp::export]]
Rcpp::List optim_mixture_theta_profiled(
    const arma::mat & X,        // covariates (n, d)
    const arma::mat & tau,      // posterior probabilities (n, K)
    const Rcpp::List & M,       // latent means of the components, K matrices (n, p)
    const arma::mat & Theta,    // current covariate effects (d, p)
    const Rcpp::List & Omega,   // precisions of the components, K matrices (p, p)
    double kappa,               // ridge on the group means (0: none)
    const arma::rowvec & xi,    // center of the ridge (p)
    bool diagonal,              // diagonal precisions
    bool proportional           // proportional precisions (one component, or tied)
) {
    const arma::uword d = X.n_cols, p = Theta.n_cols, K = tau.n_cols;
    const arma::mat XTheta = X * Theta;
    std::vector<arma::mat> F(K), Om(K), C(K), G(K);
    std::vector<arma::rowvec> a(K);
    std::vector<arma::vec> Xt(K);
    arma::vec n_k = arma::sum(tau, 0).t() + kappa;
    for (arma::uword k = 0; k < K; k++) {
        F[k]  = Rcpp::as<arma::mat>(M[k]) + XTheta;
        Om[k] = Rcpp::as<arma::mat>(Omega[k]);
        const arma::vec t = tau.col(k);
        a[k]  = (t.t() * F[k] + kappa * xi) / n_k(k);
        Xt[k] = X.t() * t;
        C[k]  = X.t() * (X.each_col() % t) - Xt[k] * Xt[k].t() / n_k(k);
        arma::mat TF = F[k].each_row() - a[k];
        TF.each_col() %= t;
        G[k]  = X.t() * TF;
    }

    arma::mat Theta_new(d, p);
    if (diagonal) {
        for (arma::uword j = 0; j < p; j++) {
            arma::mat H(d, d, arma::fill::zeros);
            arma::vec r(d, arma::fill::zeros);
            for (arma::uword k = 0; k < K; k++) {
                H += Om[k](j, j) * C[k];
                r += Om[k](j, j) * G[k].col(j);
            }
            Theta_new.col(j) = Theta.col(j) +
                arma::solve(damped(H), r - H * Theta.col(j), arma::solve_opts::likely_sympd);
        }
    } else if (proportional) {
        const double trace_1 = arma::trace(Om[0]);
        arma::mat H(d, d, arma::fill::zeros), R(d, p, arma::fill::zeros);
        for (arma::uword k = 0; k < K; k++) {
            const double c_k = arma::trace(Om[k]) / trace_1;
            H += c_k * C[k]; R += c_k * G[k];
        }
        Theta_new = Theta + arma::solve(damped(H), R - H * Theta, arma::solve_opts::likely_sympd);
    } else {
        arma::mat D(d, p, arma::fill::zeros);
        for (arma::uword k = 0; k < K; k++) D += G[k] * Om[k];
        Theta_new = mixture_theta_cg(C, Om, D, Theta);
    }

    // group means at their optimum, latent means shifted
    const arma::mat shift = X * (Theta_new - Theta);
    arma::mat mu(K, p);
    Rcpp::List M_new(K);
    for (arma::uword k = 0; k < K; k++) {
        mu.row(k) = a[k] - Xt[k].t() * Theta_new / n_k(k);
        M_new[k]  = Rcpp::wrap(arma::mat(Rcpp::as<arma::mat>(M[k]) - shift));
    }
    return Rcpp::List::create(
        Rcpp::Named("Theta") = Theta_new,
        Rcpp::Named("mu")    = mu,
        Rcpp::Named("M")     = M_new);
}
