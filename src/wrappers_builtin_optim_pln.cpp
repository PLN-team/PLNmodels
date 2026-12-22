#include "RcppArmadillo.h"

// [[Rcpp::depends(RcppArmadillo)]]

#include "utils.h"
#include "builtin_optim_pln.h"

// ---------------------------------------------------------------------------------------
// Builtin Newton optimizer for PLN — all covariance structures. Each exported function
// instantiates the generic wrappers of builtin_optim_pln.h on its covariance traits:
// full optimization (params: B, M, S2, plus Omega or C when fixed) and VE step at fixed
// B and Omega (params: M, S2, B, Omega).

// [[Rcpp::export]]
Rcpp::List builtin_optimize_full(const Rcpp::List & data, const Rcpp::List & params, const Rcpp::List & config) {
    return builtin_optimize_pln_wrapper<FullCovTraits>(data, params, config, estimated_state<FullCovTraits>);
}

// [[Rcpp::export]]
Rcpp::List builtin_optimize_vestep_full(const Rcpp::List & data, const Rcpp::List & params, const Rcpp::List & config) {
    return builtin_vestep_pln_wrapper<FullCovTraits>(data, params, config);
}

// [[Rcpp::export]]
Rcpp::List builtin_optimize_diagonal(const Rcpp::List & data, const Rcpp::List & params, const Rcpp::List & config) {
    return builtin_optimize_pln_wrapper<DiagonalCovTraits>(data, params, config, estimated_state<DiagonalCovTraits>);
}

// [[Rcpp::export]]
Rcpp::List builtin_optimize_vestep_diagonal(const Rcpp::List & data, const Rcpp::List & params, const Rcpp::List & config) {
    return builtin_vestep_pln_wrapper<DiagonalCovTraits>(data, params, config);
}

// [[Rcpp::export]]
Rcpp::List builtin_optimize_spherical(const Rcpp::List & data, const Rcpp::List & params, const Rcpp::List & config) {
    return builtin_optimize_pln_wrapper<SphericalCovTraits>(data, params, config, estimated_state<SphericalCovTraits>);
}

// [[Rcpp::export]]
Rcpp::List builtin_optimize_vestep_spherical(const Rcpp::List & data, const Rcpp::List & params, const Rcpp::List & config) {
    return builtin_vestep_pln_wrapper<SphericalCovTraits>(data, params, config);
}

// Fixed covariance: Omega given in params (no VE step exported: that of the full covariance)
// [[Rcpp::export]]
Rcpp::List builtin_optimize_fixed(const Rcpp::List & data, const Rcpp::List & params, const Rcpp::List & config) {
    return builtin_optimize_pln_wrapper<FixedCovTraits>(data, params, config,
        [&](const PlnData &, const arma::mat &, const arma::mat &, const arma::mat &) {
            return FixedCovTraits::State(Rcpp::as<arma::mat>(params["Omega"]));
        });
}

// Genetic / heritability covariance: the fixed p x p correlation matrix C given in params
// [[Rcpp::export]]
Rcpp::List builtin_optimize_genetic(const Rcpp::List & data, const Rcpp::List & params, const Rcpp::List & config) {
    return builtin_optimize_pln_wrapper<GeneticCovTraits>(data, params, config,
        [&](const PlnData & d, const arma::mat & B, const arma::mat & M, const arma::mat & S2) {
            GeneticCovTraits::State state = GeneticCovTraits::State::from_correlation(Rcpp::as<arma::mat>(params["C"]));
            state.update(M - d.X * B, S2, d.w, arma::accu(d.w));
            return state;
        });
}

// [[Rcpp::export]]
Rcpp::List builtin_optimize_vestep_genetic(const Rcpp::List & data, const Rcpp::List & params, const Rcpp::List & config) {
    return builtin_vestep_pln_wrapper<GeneticCovTraits>(data, params, config);
}
