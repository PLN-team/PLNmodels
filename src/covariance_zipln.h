#pragma once
#include <RcppArmadillo.h>
#include "utils.h"
#include "covariance_pln.h"

// ─────────────────────────────────────────────────────────────────────────────
// ZIPLN VE-step math, on top of CovTraitsBase<Traits> (covariance_pln.h).
//
// At fixed R and with unit weights, the objective, gradient and Newton step of
// the ZIPLN VE step are those of CovTraitsBase with A replaced by
// A_eff = (1-R) ⊙ A. The ZIPLN ELBO also weights Y⊙Z by (1-R), which changes
// nothing: R is zero wherever Y > 0. Both backends call CovTraitsBase directly
// (vestep_obj_grad_A for nlopt).
// ─────────────────────────────────────────────────────────────────────────────

// Quantities derived from (Y, Pi) that stay constant through a VE-step call —
// computed once and shared by both backends (builtin_optim_zipln.h, nlopt_optim_zipln.h).
//
// Missing counts (PlnData::mask, missing at random): their Poisson term is left out
// (weight 0 instead of 1 - R) and R is set to Pi, which leaves out their Bernoulli
// term too (R log Pi + (1-R) log(1-Pi) + entropy of R = 0 at R = Pi). A missing
// count is not a structural zero: R = 1 would keep log Pi in the bound.
struct ZiplnRContext {
    arma::mat logit_Pi;
    arma::mat Y_zero;      // 1 where Y == 0 is observed, else 0 — R is restricted to these entries by construction
    arma::mat mask;        // PlnData::mask: 1 observed, 0 missing; empty if no count is missing
    arma::mat Pi_missing;  // Pi on the missing counts, 0 elsewhere; empty if none
    ZiplnRContext(const arma::mat & Pi, const PlnData & d)
        : logit_Pi(logit(Pi)), Y_zero(arma::conv_to<arma::mat>::from(d.Y < 0.5)), mask(d.mask) {
        if (d.masked()) {
            Y_zero    %= d.mask;
            Pi_missing = Pi % (1.0 - d.mask);
        }
    }
    bool masked() const { return mask.n_elem > 0; }
    // Weight of the Poisson term of each cell: 1 - R, 0 on the missing counts
    arma::mat poisson_weight(const arma::mat & R) const {
        return masked() ? arma::mat((1.0 - R) % mask) : arma::mat(1.0 - R);
    }
};

// Exact conditional optimum of R given (A, Pi): σ(A + logit(Pi)) where Y = 0, 0 where
// Y > 0, Pi where Y is missing.
inline arma::mat zipln_update_R(const arma::mat & A, const ZiplnRContext & ctx) {
    arma::mat R = (1.0 / (1.0 + arma::exp(-(A + ctx.logit_Pi)))) % ctx.Y_zero;
    if (ctx.masked()) R += ctx.Pi_missing;
    return R;
}
