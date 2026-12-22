# An R6 Class to represent a ZIPLNfit in a standard, general framework, with fixed (inverse) residual covariance

An R6 Class to represent a ZIPLNfit in a standard, general framework,
with fixed (inverse) residual covariance

## Super class

[`ZIPLNfit`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.md)
-\> `ZIPLNfit_fixed`

## Active bindings

- `nb_param_pln`:

  number of parameters in the PLN part of the current model

- `vcov_model`:

  character: the model used for the residual covariance

## Methods

### Public methods

- [`ZIPLNfit_fixed$new()`](#method-ZIPLNfit_fixed-initialize)

- [`ZIPLNfit_fixed$clone()`](#method-ZIPLNfit_fixed-clone)

Inherited methods

- [`ZIPLNfit$optimize()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.html#method-optimize)
- [`ZIPLNfit$optimize_vestep()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.html#method-optimize_vestep)
- [`ZIPLNfit$predict()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.html#method-predict)
- [`ZIPLNfit$print()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.html#method-print)
- [`ZIPLNfit$show()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.html#method-show)
- [`ZIPLNfit$update()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.html#method-update)

------------------------------------------------------------------------

### `ZIPLNfit_fixed$new()`

Initialize a `ZIPLNfit_fixed` model

#### Usage

    ZIPLNfit_fixed$new(data, control)

#### Arguments

- `data`:

  a named list used internally to carry the data matrices

- `control`:

  a list for controlling the optimization. See details.

------------------------------------------------------------------------

### `ZIPLNfit_fixed$clone()`

The objects of this class are cloneable with this method.

#### Usage

    ZIPLNfit_fixed$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
# \donttest{
# See other examples in function ZIPLN
data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
myPLN <- ZIPLN(Abundance ~ 1, data = trichoptera,
    control = ZIPLN_param(Omega = diag(ncol(trichoptera$Abundance))))
#> 
#>  Adjusting a ZI-PLN model with fixed covariance model and single specific parameter(s) in Zero inflation component.
#>  DONE!
class(myPLN)
#> [1] "ZIPLNfit_fixed" "ZIPLNfit"       "R6"            
print(myPLN)
#> A multivariate Zero Inflated Poisson Lognormal fit with fixed covariance model.
#> ================================================================================
#>  nb_param    loglik       BIC       AIC       ICL
#>        18 -1357.516 -1392.542 -1375.516 -2545.106
#> ================================================================================
#> * Useful fields
#>     $model_par, $var_par, $optim_par, $nb_param
#>     $loglik, $BIC, $ICL, $loglik_vec, $criteria
#> * Useful S3 methods
#>     print(), coef(), sigma(), fitted()
# }
```
