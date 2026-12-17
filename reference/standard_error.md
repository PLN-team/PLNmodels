# Component-wise standard errors of B

Extracts univariate standard errors for the estimated coefficient of B.

## Usage

``` r
# S3 method for class 'PLNPCAfit'
standard_error(
  object,
  type = c("variational", "jackknife", "sandwich"),
  parameter = c("B", "Omega")
)

standard_error(
  object,
  type = c("sandwich", "variational", "jackknife", "bootstrap"),
  parameter = c("B", "Omega")
)

# S3 method for class 'PLNfit'
standard_error(
  object,
  type = c("sandwich", "variational", "jackknife", "bootstrap"),
  parameter = c("B", "Omega")
)

# S3 method for class 'PLNfit_fixedcov'
standard_error(
  object,
  type = c("sandwich", "variational", "jackknife", "bootstrap"),
  parameter = c("B", "Omega")
)

# S3 method for class 'PLNmixturefit'
standard_error(
  object,
  type = c("variational", "jackknife", "sandwich"),
  parameter = c("B", "Omega")
)

# S3 method for class 'PLNnetworkfit'
standard_error(
  object,
  type = c("variational", "jackknife", "sandwich"),
  parameter = c("B", "Omega")
)
```

## Arguments

- object:

  an R6 object with class PLNfit

- type:

  string describing the type of variance approximation: "sandwich",
  "variational", "jackknife" or "bootstrap". Default is "sandwich".

- parameter:

  string describing the target parameter: either B (regression
  coefficients) or Omega (inverse residual covariance)

## Value

A p \* d positive matrix (same size as \\B\\) with standard errors for
the coefficients of \\B\\

## Details

The variational estimator of B is an M-estimator: its asymptotic
variance is given by a sandwich formula (Westling and McCormick, 2019;
Batardière, Chiquet and Mariadassou, 2024). `"sandwich"` is this
estimator, computed exactly through the Schur complement of the block of
the covariance parameters (`Omega`, or `sigma2` and `rho` for the
`genpop` covariance; a `rho` on the boundary of `[0, 1]` is held fixed).
`"variational"` (the inverse of the variational Fisher information)
severely underestimates the variance and is deprecated. `"jackknife"`
and `"bootstrap"` refit the model on resampled data; the jackknife
starts each fit from the full one.

None of them is computed by
[`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md) by
default: the estimator requested is computed on the first call (see
`PLNfit$compute_variance()`), then stored in the fit. Its cost may
exceed that of the fit: the sandwich with a full covariance costs O(n d
p^3) per conjugate gradient iteration, the jackknife n fits started from
the full fit. The sandwich relies on asymptotics in n with p fixed: when
p is not small compared to n, it underestimates the variance, and the
jackknife is preferable. The fits of the jackknife and of the bootstrap
are dispatched with
[`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html): set
the number of workers with `options(mc.cores = )` (Unix-like systems
only), preferably with a single BLAS thread (see the vignette "PLN").

## Methods (by class)

- `standard_error(PLNPCAfit)`: Component-wise standard errors of B in
  [`PLNPCAfit`](https://pln-team.github.io/PLNmodels/reference/PLNPCAfit.md)
  (not implemented yet)

- `standard_error(PLNfit)`: Component-wise standard errors of B in
  [`PLNfit`](https://pln-team.github.io/PLNmodels/reference/PLNfit.md)

- `standard_error(PLNfit_fixedcov)`: Component-wise standard errors of B
  in
  [`PLNfit_fixedcov`](https://pln-team.github.io/PLNmodels/reference/PLNfit_fixedcov.md)

- `standard_error(PLNmixturefit)`: Component-wise standard errors of B
  in
  [`PLNmixturefit`](https://pln-team.github.io/PLNmodels/reference/PLNmixturefit.md)
  (not implemented yet)

- `standard_error(PLNnetworkfit)`: Component-wise standard errors of B
  in
  [`PLNnetworkfit`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfit.md)
  (not implemented yet)

## See also

[`vcov.PLNfit()`](https://pln-team.github.io/PLNmodels/reference/vcov.PLNfit.md)
for the complete variance covariance estimation of the coefficient

## Examples

``` r
data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
myPLN <- PLN(Abundance ~ 1 + offset(log(Offset)), data = trichoptera)
#> 
#>  Initialization...
#>  Adjusting a full covariance PLN model with builtin optimizer
#>  Post-treatments...
#>  DONE!
standard_error(myPLN) ## computed now, then stored in myPLN
#>                   Che       Hyc      Hym       Hys        Psy       Aga
#> (Intercept) 0.8498825 0.7732308 0.200268 0.6593007 0.05429879 0.2671325
#>                   Glo       Ath       Cea       Ced       Set       All
#> (Intercept) 0.4768589 0.3985274 0.4319066 0.1970471 0.3417018 0.3287696
#>                   Han       Hfo       Hsp      Hve       Sta
#> (Intercept) 0.5403034 0.5985525 0.4161885 0.449131 0.2186593
```
