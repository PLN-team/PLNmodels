# An R6 Class to represent a ZIPLNfit in a standard, general framework, with spherical residual covariance

An R6 Class to represent a ZIPLNfit in a standard, general framework,
with spherical residual covariance

## Super class

[`ZIPLNfit`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.md)
-\> `ZIPLNfit_spherical`

## Active bindings

- `nb_param_pln`:

  number of parameters in the PLN part of the current model

- `vcov_model`:

  character: the model used for the residual covariance

## Methods

### Public methods

- [`ZIPLNfit_spherical$new()`](#method-ZIPLNfit_spherical-initialize)

- [`ZIPLNfit_spherical$clone()`](#method-ZIPLNfit_spherical-clone)

Inherited methods

- [`ZIPLNfit$optimize()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.html#method-optimize)
- [`ZIPLNfit$optimize_vestep()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.html#method-optimize_vestep)
- [`ZIPLNfit$predict()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.html#method-predict)
- [`ZIPLNfit$print()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.html#method-print)
- [`ZIPLNfit$show()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.html#method-show)
- [`ZIPLNfit$update()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.html#method-update)

------------------------------------------------------------------------

### `ZIPLNfit_spherical$new()`

Initialize a `ZIPLNfit_spherical` model

#### Usage

    ZIPLNfit_spherical$new(data, control)

#### Arguments

- `data`:

  a named list used internally to carry the data matrices

- `control`:

  a list for controlling the optimization. See details.

------------------------------------------------------------------------

### `ZIPLNfit_spherical$clone()`

The objects of this class are cloneable with this method.

#### Usage

    ZIPLNfit_spherical$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
# \donttest{
# See other examples in function ZIPLN
data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
myPLN <- ZIPLN(Abundance ~ 1, data = trichoptera, control = ZIPLN_param(covariance = "spherical"))
#> 
#>  Adjusting a ZI-PLN model with spherical covariance model and single specific parameter(s) in Zero inflation component.
#>  DONE!
class(myPLN)
#> [1] "ZIPLNfit_spherical" "ZIPLNfit"           "R6"                
print(myPLN)
#> A multivariate Zero Inflated Poisson Lognormal fit with spherical covariance model.
#> ================================================================================
#>  nb_param    loglik       BIC       AIC       ICL
#>        19 -1351.611 -1388.583 -1370.611 -2630.568
#> ================================================================================
#> * Useful fields
#>     $model_par, $var_par, $optim_par, $nb_param
#>     $loglik, $BIC, $ICL, $loglik_vec, $criteria
#> * Useful S3 methods
#>     print(), coef(), sigma(), fitted()
# }
```
