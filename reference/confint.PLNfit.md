# Confidence intervals for the regression coefficients of a fitted [`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md) model

Wald confidence intervals for the entries of B, based on an estimator of
their variance (the sandwich by default, see
[`standard_error()`](https://pln-team.github.io/PLNmodels/reference/standard_error.md)).
The intervals are marginal: they are not corrected for multiplicity.

## Usage

``` r
# S3 method for class 'PLNfit'
confint(object, parm, level = 0.95, estimator = NULL, ...)
```

## Arguments

- object:

  an R6 object with class
  [`PLNfit`](https://pln-team.github.io/PLNmodels/reference/PLNfit.md)

- parm:

  the coefficients, given by names (`"species_covariate"`) or by indices
  in vec(B) (species varying slowest). All of them by default.

- level:

  the confidence level.

- estimator:

  estimator of the variance of B: `"sandwich"`, `"jackknife"`,
  `"bootstrap"` or `"variational"` (see
  [`standard_error()`](https://pln-team.github.io/PLNmodels/reference/standard_error.md)).
  It is computed now if it was not yet (see
  `PLNfit$compute_variance()`). By default, the first one already
  computed in this order, else the sandwich.

- ...:

  additional parameters for S3 compatibility. Not used

## Value

A matrix with one row per coefficient and two columns, the lower and
upper bounds.

## See also

[`test_coefficients()`](https://pln-team.github.io/PLNmodels/reference/test_coefficients.md),
[`standard_error()`](https://pln-team.github.io/PLNmodels/reference/standard_error.md)

## Examples

``` r
data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
myPLN <- PLN(Abundance ~ 1 + Temperature + offset(log(Offset)), data = trichoptera)
#> 
#>  Initialization...
#>  Adjusting a full covariance PLN model with builtin optimizer
#>  Post-treatments...
#>  DONE!
confint(myPLN, parm = c("Hym_Temperature", "Hys_Temperature"))
#>                      2.5 %      97.5 %
#> Hym_Temperature -0.3273054 -0.15797487
#> Hys_Temperature -0.4261996 -0.05306512
```
