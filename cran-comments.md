Submitting PLNmodels version 1.4.0 to CRAN

This release changes the default optimizers of most models and the default
penalty of the network models, and adds tools for inference on the regression
coefficients. Fitted values change for most models: every change of default is
listed in NEWS.md, with the arguments that restore the former behavior. No
exported function is removed; one argument is deprecated, with a warning.

## Main changes

* `PLN()`, `PLNLDA()`, `PLNmixture()` and `PLNnetwork()` now use the package's
  own C++ Newton optimizer by default instead of NLOPT, which remains
  available. It reaches a better variational bound in the same time or faster.
  `ZIPLN()` keeps this optimizer and gets better starting points. `PLNPCA()`
  keeps NLOPT by default.
* `PLNnetwork()` and `ZIPLNnetwork()` penalize residual correlations instead of
  covariances, which removes artificial hubs; penalty paths and selected
  networks change.
* New `confint()` method, `test_coefficients()` and `test_covariates()`, based
  on an exact sandwich estimator of the variance of the regression
  coefficients, computed on demand. New `structural_zeros()`.

## Reverse dependencies

There are two reverse dependencies on CRAN:

* colvR (Imports): `R CMD check` against this version is OK. colvR passes the
  configuration of `PLNPCA_param()` to its own NLOPT code; this is why the
  default optimizer of `PLNPCA()` is left unchanged.
* mzimp (Suggests): it lists PLNmodels in Suggests without calling it.

## Test environments

* local Linux (Ubuntu 24.04, R 4.6.2): `R CMD check --as-cran`, no ERROR, no
  WARNING. Its NOTE is specific to the local machine (a non-portable
  compilation flag from Ubuntu's R toolchain defaults).
* GitHub Actions: Linux (R-devel, R-release), macOS (R-release) and Windows
  (R-release, R-oldrel).
* R-hub containers, given the amount of new C++ code in this release:
  `gcc-asan` (ASAN + UBSAN), `clang-asan`, `clang-ubsan` and `atlas`.
* win-builder (R-devel, R-release, R-oldrel).

## R CMD check results

Possibly one NOTE, unchanged from previous submissions:

* installed size (~40Mb, of which 34Mb in `libs`: the shared library of
  templated C++ code built on RcppArmadillo).
