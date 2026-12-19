#include "RcppArmadillo.h"
// [[Rcpp::depends(RcppArmadillo)]]

#include "utils.h"
#include "covariance_plnpca.h"
#include "builtin_plnpca.h"

using arma::mat; using arma::vec; using arma::cube;

// A point in θ-space = (B, C). Small helpers for the CG on θ.
namespace {
struct Th { mat B, C; };
inline double dot(const Th & a, const Th & b) { return arma::accu(a.B % b.B) + arma::accu(a.C % b.C); }
inline double nrm(const Th & a) { return std::sqrt(dot(a, a)); }
inline Th axpy(double s, const Th & x, const Th & y) { return { s * x.B + y.B, s * x.C + y.C }; } // s*x + y
inline Th scal(double s, const Th & x) { return { s * x.B, s * x.C }; }
// Preconditioner P of the CG and metric of the trust region: Jacobi (diagonal of L_θθ,
// stored as a Th of positive entries) or block-Jacobi (species blocks of L_θθ).
struct Precond {
    bool block = false;
    Th diag;                 // Jacobi
    cube P, Pinv;            // block-Jacobi, one (d+q)×(d+q) slice per species
    Th blockmul(const Th & v, const cube & K) const {
        const arma::uword dX = v.B.n_rows, p = v.C.n_rows;
        Th out{ mat(arma::size(v.B)), mat(arma::size(v.C)) };
        for (arma::uword j = 0; j < p; ++j) {
            const vec y = K.slice(j) * arma::join_cols(v.B.col(j), v.C.row(j).t());
            out.B.col(j) = y.head(dX);
            out.C.row(j) = y.tail(y.n_elem - dX).t();
        }
        return out;
    }
    Th mul(const Th & v) const { return block ? blockmul(v, P)    : Th{ diag.B % v.B, diag.C % v.C }; }
    Th inv(const Th & r) const { return block ? blockmul(r, Pinv) : Th{ r.B / diag.B, r.C / diag.C }; }
};
inline double dotP(const Th & a, const Th & b, const Precond & p) { return dot(a, p.mul(b)); }
inline Th Pinv(const Th & r, const Precond & p) { return p.inv(r); }
} // namespace

// [[Rcpp::export]]
Rcpp::List builtin_optimize_rank(
    const Rcpp::List & data  , // List(Y, X, O, w)
    const Rcpp::List & params, // List(B, C, M, S2)
    const Rcpp::List & config  // List(maxit_out, ftol_out, cg_maxit, gtol, delta0, precond, trace)
) {
    const PlnData d(data);
    mat B   = Rcpp::as<mat>(params["B"]);
    mat C   = Rcpp::as<mat>(params["C"]);
    mat M   = Rcpp::as<mat>(params["M"]);
    mat psi = arma::log(Rcpp::as<mat>(params["S2"]));

    const int    maxit_out = config.containsElementNamed("maxit_out") ? Rcpp::as<int>(config["maxit_out"]) : 50;
    const double ftol_out  = config.containsElementNamed("ftol_out")  ? Rcpp::as<double>(config["ftol_out"]) : 1e-8;
    const int    cg_maxit  = config.containsElementNamed("cg_maxit")  ? Rcpp::as<int>(config["cg_maxit"]) : 25;
    const double gtol      = config.containsElementNamed("gtol")      ? Rcpp::as<double>(config["gtol"]) : 1e-4;
    double       Delta     = config.containsElementNamed("delta0")    ? Rcpp::as<double>(config["delta0"]) : 1.0;
    const int    trace     = config.containsElementNamed("trace")     ? Rcpp::as<int>(config["trace"]) : 0;
    const std::string precond = config.containsElementNamed("precond") ? Rcpp::as<std::string>(config["precond"]) : "block";
    if (precond != "block" && precond != "jacobi") Rcpp::stop("precond must be \"block\" or \"jacobi\".");
    auto ve = [&](const mat & XB_, const mat & C_, const mat & C2_, mat & M_, mat & psi_, int * its,
                  double f_start = arma::datum::nan) {
        return builtin::ve_solve(d, XB_, C_, C2_, M_, psi_, 50, 1e-10, its, f_start); };
    const double f_shift   = objective_shift(config, d);   // tests on the bound with its constants (option)

    const arma::uword n = d.Y.n_rows, q = C.n_cols;
    const mat Xw = d.X.each_col() % d.w;

    std::vector<double> objective_vec;
    int status = 5;

    mat XB = d.X * B, C2 = C % C;   // kept in sync with B, C across accepted steps
    const mat XX = d.X % d.X;       // for the Jacobi preconditioner (diag L_BB, precond = "jacobi")

    // base gradients at (B,C,M,psi); envelope grad = (gB0,gC0)
    mat gB0, gC0, gM0, gPS0;
    // Schur reduced Hessian-vector product H_red·v = L_θθ v − L_θφ L_φφ⁻¹ L_φθ v.
    // All blocks computed ANALYTICALLY: `hess_theta` with the θ-direction v yields
    // L_θθ v (θ part) and L_φθ v (φ part); `hess_phi` with the φ-direction w=L_φφ⁻¹(…)
    // yields L_θφ w (θ part). hp holds the current values (recomputed once per outer iter).
    auto hessvec = [&](const Th & v, const cube & Hinv, const builtin::HessPoint & hp,
                       mat * wM_out = nullptr, mat * wP_out = nullptr) -> Th {
        mat Ltt_B, Ltt_C, Lft_M, Lft_P;
        builtin::hess_theta(d, Xw, hp, C, C2, M, v.B, v.C, Ltt_B, Ltt_C, Lft_M, Lft_P);
        mat wM(n, q), wP(n, q);
        for (arma::uword i = 0; i < n; ++i) {          // w = L_φφ⁻¹ (L_φθ v), per observation
            vec x = Hinv.slice(i) * arma::join_cols(Lft_M.row(i).t(), Lft_P.row(i).t());
            wM.row(i) = x.head(q).t();
            wP.row(i) = x.tail(q).t();
        }
        mat Ltf_B, Ltf_C;
        builtin::hess_phi(d, Xw, hp, C, C2, M, wM, wP, Ltf_B, Ltf_C);
        if (wM_out) *wM_out = wM;
        if (wP_out) *wP_out = wP;
        return { Ltt_B - Ltf_B, Ltt_C - Ltf_C };
    };

    // Preconditioned Steihaug-CG: approx-minimise m(s)=g·s+½ sᵀH s over the P-norm
    // ball ‖s‖_P ≤ Δ (P = species blocks of L_θθ, or its diagonal). Handles negative curvature; the
    // P-metric absorbs the B-vs-C scale disparity, cutting the CG iteration count.
    int cg_it_out = 0, cg_exit_out = 0; double cg_res_out = 0.0;  // CG diagnostics (trace)
    int cg_total = 0; std::vector<int> cg_exits(4, 0);
    auto steihaug = [&](const Th & g, const cube & Hinv, const builtin::HessPoint & hp, const Precond & p) -> Th {
        Th z{ arma::zeros(B.n_rows, B.n_cols), arma::zeros(C.n_rows, C.n_cols) };
        Th r = g;                       // ∇m at z=0
        Th y = Pinv(r, p);
        Th dvec = scal(-1.0, y);        // preconditioned steepest descent
        double ry = dot(r, y);
        const double r0 = std::sqrt(std::abs(ry)), tol = 1e-8 * r0;
        auto to_boundary = [&](const Th & zz, const Th & dd) -> Th {  // ‖zz+τ dd‖_P = Δ, τ>0
            double a = dotP(dd, dd, p), b = 2 * dotP(zz, dd, p), c = dotP(zz, zz, p) - Delta * Delta;
            double tau = (-b + std::sqrt(std::max(b * b - 4 * a * c, 0.0))) / (2 * a);
            return axpy(tau, dd, zz);
        };
        int j = 0;
        for (; j < cg_maxit; ++j) {
            cg_res_out = std::sqrt(std::abs(ry)) / (r0 + 1e-300);
            if (std::sqrt(std::abs(ry)) <= tol) { cg_it_out = j; cg_exit_out = 0; return z; }  // converged
            Th Hd = hessvec(dvec, Hinv, hp);
            double dHd = dot(dvec, Hd);
            if (dHd <= 0) { cg_it_out = j; cg_exit_out = 1; return to_boundary(z, dvec); }      // neg curvature
            double alpha = ry / dHd;
            Th z_new = axpy(alpha, dvec, z);
            if (dotP(z_new, z_new, p) >= Delta * Delta) { cg_it_out = j; cg_exit_out = 2; return to_boundary(z, dvec); } // TR bound
            z = z_new;
            Th r_new = axpy(alpha, Hd, r);
            Th y_new = Pinv(r_new, p);
            double ry_new = dot(r_new, y_new);
            dvec = axpy(ry_new / ry, dvec, scal(-1.0, y_new));        // d = -y_new + β d
            r = r_new; y = y_new; ry = ry_new;
        }
        cg_it_out = j; cg_exit_out = 3; cg_res_out = std::sqrt(std::abs(ry)) / (r0 + 1e-300);   // hit cg_maxit
        return z;
    };

    int ve_total = 0;
    double f = ve(XB, C, C2, M, psi, &ve_total);   // profile out (M,ψ) at start
    objective_vec.push_back(f);

    int it = 0;
    double g0norm = 0.0, gnorm = 0.0;   // ‖∇g‖ (current and at start) for a scale-invariant stop
    Th g; Precond pcond; pcond.block = (precond == "block"); cube Hinv; builtin::HessPoint hp;
    bool recompute = true;              // only the gradient/Hessian/preconditioner (point-dependent)
                                        // are refreshed on ACCEPT; a rejected step leaves the point
                                        // unchanged, so the expensive quantities are reused.
    for (; it < maxit_out; ++it) {
        if (recompute) {
            rank_obj_grad(d, Xw, B, C, M, psi, gB0, gC0, gM0, gPS0);  // envelope grad = gB0,gC0
            g = Th{ gB0, gC0 };
            gnorm = nrm(g);
            if (it == 0) g0norm = gnorm;
            // relative tolerance: absolute ‖g‖ scales with n and the counts.
            if (gnorm <= gtol * std::max(g0norm, 1.0)) { status = 3; break; }
            {
                const mat S2cur = arma::exp(psi);
                hp = builtin::HessPoint(d, arma::exp(arma::clamp(d.O + XB + M * C.t() + 0.5 * S2cur * C2.t(),
                                                                 -arma::datum::inf, 30.0)), S2cur);
            }
            Hinv  = builtin::inner_blocks_inv(d, C, C2, hp.A, hp.S2);
            if (pcond.block) builtin::precond_block(d, C, M, hp.A, hp.S2, pcond.P, pcond.Pinv);
            else             builtin::precond_diag(d, XX, C, C2, M, hp.A, hp.S2, pcond.diag.B, pcond.diag.C);
            if (it == 0) Delta = std::max(1e-6, 0.25 * std::sqrt(dot(g, Pinv(g, pcond))));
            recompute = false;
        }
        Th s = steihaug(g, Hinv, hp, pcond);
        cg_total += cg_it_out; cg_exits[cg_exit_out] += 1;

        // predicted reduction  -m(s) = -(g·s + ½ sᵀH s)
        mat wM, wP;                                     // first-order change of the profiled (M, ψ): −(wM, wP)
        Th Hs = hessvec(s, Hinv, hp, &wM, &wP);
        double pred = -(dot(g, s) + 0.5 * dot(s, Hs));

        // actual reduction: profile at trial (B+sB, C+sC)
        mat Bt = B + s.B, Ct = C + s.C, C2t = Ct % Ct, XBt = d.X * Bt;
        mat Mt = M, psit = psi;
        double f_start;   // the objective at the start of the VE step
        {   // start the VE step from the first-order prediction of the profiled (M, ψ), if better
            mat Mp = M - wM, Pp = psi - wP;
            const double fp = builtin::ve_obj(d, XBt, Ct, C2t, Mp, Pp);
            f_start = builtin::ve_obj(d, XBt, Ct, C2t, Mt, psit);
            if (std::isfinite(fp) && fp < f_start) { Mt = Mp; psit = Pp; f_start = fp; }
        }
        double f_new = ve(XBt, Ct, C2t, Mt, psit, &ve_total, f_start);
        double ared = f - f_new;
        double rho = (std::abs(pred) > 1e-14 && std::isfinite(f_new)) ? ared / pred : -1.0;

        if (rho > 0.1 && std::isfinite(f_new)) {       // accept: point moves, refresh next round
            B = Bt; C = Ct; C2 = C2t; XB = XBt; M = Mt; psi = psit;
            double df = f - f_new; f = f_new;
            objective_vec.push_back(f);
            recompute = true;
            if (std::abs(df) <= ftol_out * std::abs(f + f_shift)) { status = 3; break; }
        }
        // trust-region radius update (in the P-norm): shrink to a fraction of the failed step,
        // grow only on strong agreement at the boundary.
        double snorm = std::sqrt(dotP(s, s, pcond));
        if (rho < 0.25)                             Delta = 0.25 * snorm;
        else if (rho > 0.75 && snorm > 0.9 * Delta) Delta = std::min(2.0 * Delta, 1e8);
        if (Delta < 1e-12) { status = 4; break; }
        if (trace > 1) Rcpp::Rcout << "  TR it " << it << " f=" << f << " |g|=" << gnorm
                                   << " rho=" << rho << " Delta=" << Delta
                                   << " cg=" << cg_it_out << " ex=" << cg_exit_out
                                   << " cgres=" << cg_res_out << "\n";
    }

    // outputs
    mat S2 = arma::exp(psi);
    mat Z  = d.O + d.X * B + M * C.t();
    mat A  = arma::exp(Z + 0.5 * S2 * (C % C).t());
    const double w_bar = arma::accu(d.w);
    Rcpp::List cov_out = rank_output_cov(M, C, S2, d.w, w_bar);
    vec loglik = rank_final_loglik(d.Y, Z, A, M, S2, psi);

    Rcpp::List res = make_plnpca_result(B, C, M, S2, Z, A, cov_out, loglik, status, "builtin", objective_vec, it);
    Rcpp::List mon = res["monitoring"];
    mon.push_back(cg_total, "cg_iterations");
    mon.push_back(Rcpp::wrap(cg_exits), "cg_exits");
    mon.push_back(ve_total, "ve_iterations");
    res["monitoring"] = mon;
    return res;
}
