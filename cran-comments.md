Submitting PLNmodels version 1.4.0 to CRAN

This release changes the default optimizers of most models and the default
penalty of the network models, and adds tools for inference on the regression
coefficients. Fitted values change for most models: every change of default is
listed in NEWS.md, with the arguments that restore the former behavior. No
exported function is removed; one argument is deprecated, with a warning, and a
few arguments that had no effect are removed.

## Main changes

* `PLN()`, `PLNLDA()`, `PLNmixture()`, `PLNnetwork()` and `PLNPCA()` now use
  the package's own C++ Newton optimizer by default instead of NLOPT, which
  remains available. It reaches a better variational bound in the same time or
  faster. `ZIPLN()` keeps this optimizer and gets better starting points.
* `PLNnetwork()` and `ZIPLNnetwork()` penalize residual correlations instead of
  covariances, which removes artificial hubs; penalty paths and selected
  networks change.
* New `confint()` method, `test_coefficients()` and `test_covariates()`, based
  on an exact sandwich estimator of the variance of the regression
  coefficients, computed on demand. New `structural_zeros()`.
* Missing counts (`NA`, missing at random) are handled by all the models but
  `PLNPCA()`.
* `PLNmixture()` gets tied and proportional covariance models (the default is
  now proportional diagonal covariances), a ridge penalty on the group means,
  and a better exploration of the numbers of clusters.

## Reverse dependencies

There are two reverse dependencies on CRAN:

* colvR (Imports): colvR passes the default configuration of `PLNPCA_param()`
  to its own NLOPT code, which fails now that NLOPT is no longer the default of
  `PLNPCA()`. Its maintainer was notified, and a fix sent to her
  (`PLNPCA_param(backend = "nlopt")`, which works with both versions of
  PLNmodels): with it, `R CMD check` of colvR against this version is OK.
  TODO before submission: state whether the fixed colvR is on CRAN.
* mzimp (Suggests): it lists PLNmodels in Suggests without calling it.

## Test environments

* local Linux (Ubuntu 24.04, R 4.6.2): `R CMD check --as-cran`, no ERROR, no
  WARNING. Its NOTE is specific to the local machine (a non-portable
  compilation flag from Ubuntu's R toolchain defaults).
* GitHub Actions: Linux (R-devel, R-release), macOS (R-release) and Windows
  (R-release, R-oldrel).
* R-hub containers, given the amount of new C++ code in this release:
  `clang-asan` (ASAN), `clang-ubsan` (UBSAN) and `atlas` (ATLAS BLAS).
* win-builder: R-devel and R-release OK; R-oldrel 1 NOTE (see below).

## R CMD check results

Possibly these NOTEs:

* (win-builder, R-oldrel) the two ORCID URLs of the authors returned 403: the
  ORCID site refuses automated requests; both URLs are valid, and the same
  check passed on R-devel and R-release.

* installed size, unchanged from previous submissions (~40Mb, of which 34Mb
  in `libs`: the shared library of templated C++ code built on RcppArmadillo).
