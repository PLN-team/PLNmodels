# Tests of the regression coefficients of a fitted [`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md) model

`test_coefficients()` gives, for each entry of B, the estimate, its
standard error and the Wald test of its nullity. `test_covariates()`
tests, for each covariate, that its coefficients are null for all
species, by combining the per-species tests.

## Usage

``` r
test_coefficients(object, estimator = NULL, adjust = "BH")

test_covariates(
  object,
  estimator = NULL,
  method = c("simes", "bonferroni", "cauchy"),
  covariates = NULL,
  min_nonzero = 10
)
```

## Arguments

- object:

  an R6 object with class
  [`PLNfit`](https://pln-team.github.io/PLNmodels/reference/PLNfit.md)

- estimator:

  estimator of the variance of B: `"sandwich"`, `"jackknife"`,
  `"bootstrap"` or `"variational"` (see
  [`standard_error()`](https://pln-team.github.io/PLNmodels/reference/standard_error.md)).
  It is computed now if it was not yet (see
  `PLNfit$compute_variance()`). By default, the first one already
  computed in this order, else the sandwich.

- adjust:

  correction for multiple testing applied to the p-values of the
  coefficients, see
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Default
  `"BH"`.

- method:

  procedure combining the per-species tests of a covariate: `"simes"`,
  `"bonferroni"` or `"cauchy"`.

- covariates:

  the covariates to test, by name. All of them by default.

- min_nonzero:

  species observed in fewer samples are left out of the combined tests.

## Value

`test_coefficients()`: a data frame with one row per coefficient and
columns `species`, `covariate`, `estimate`, `std.error`, `statistic`
(Wald z statistic), `n_nonzero` (number of samples where the species is
observed), `p.value` and `p.adjusted`. `test_covariates()`: a data frame
with one row per covariate and columns `covariate`, `p.value` (of the
combined test), `method` and `n_species` (number of species combined).

## Details

The per-species tests of a covariate are combined by the procedure of
Simes (the default), Bonferroni or the Cauchy combination (Liu and Xie,
2020), which remain valid when the tests are dependent (positively
dependent for Simes). The Wald test of the whole row of B, with the
sandwich variance, is not proposed: the sandwich estimate of a p x p
covariance matrix is too noisy when p is not small compared to n, and
the test is then strongly anti-conservative, whereas the combined tests
keep a level close to the nominal one.

Species observed in few samples (fewer than `min_nonzero`) are left out
of the combined tests: no estimator of the variance is reliable for
them, and a single one of them can make the combined test reject. Their
coefficients are still given by `test_coefficients()`, with their number
of nonzero counts.

When p is not small compared to n, the sandwich underestimates the
variance: prefer the jackknife (`estimator = "jackknife"`).

## See also

[`confint.PLNfit()`](https://pln-team.github.io/PLNmodels/reference/confint.PLNfit.md),
[`standard_error()`](https://pln-team.github.io/PLNmodels/reference/standard_error.md)

## Examples

``` r
data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
myPLN <- PLN(Abundance ~ 1 + Temperature + Wind + offset(log(Offset)), data = trichoptera)
#> 
#>  Initialization...
#>  Adjusting a full covariance PLN model with builtin optimizer
#>  Post-treatments...
#>  DONE!
head(test_coefficients(myPLN))
#>                 species   covariate    estimate std.error statistic n_nonzero
#> Che_(Intercept)     Che (Intercept) -12.6842427 3.1821474 -3.986064         3
#> Che_Temperature     Che Temperature   0.1823063 0.1311216  1.390360         3
#> Che_Wind            Che        Wind  -0.6320871 0.1377935 -4.587207         3
#> Hyc_(Intercept)     Hyc (Intercept)  -3.1274470 2.6916307 -1.161915         3
#> Hyc_Temperature     Hyc Temperature  -0.2332552 0.1118487 -2.085453         3
#> Hyc_Wind            Hyc        Wind   0.1662844 0.1463048  1.136562         3
#>                      p.value   p.adjusted
#> Che_(Intercept) 6.717846e-05 6.182990e-04
#> Che_Temperature 1.644194e-01 2.704965e-01
#> Che_Wind        4.492148e-06 7.636652e-05
#> Hyc_(Intercept) 2.452698e-01 3.679048e-01
#> Hyc_Temperature 3.702825e-02 8.583820e-02
#> Hyc_Wind        2.557216e-01 3.726230e-01
test_covariates(myPLN)
#> 6 species observed in fewer than 10 samples are left out of the tests (see `min_nonzero`).
#>     covariate      p.value method n_species
#> 1 (Intercept) 4.429325e-06  simes        11
#> 2 Temperature 1.264256e-06  simes        11
#> 3        Wind 1.083627e-01  simes        11
```
