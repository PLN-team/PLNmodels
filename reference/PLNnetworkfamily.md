# An R6 Class to represent a collection of [`PLNnetworkfit`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfit.md)s

The function
[`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
produces an instance of this class.

This class comes with a set of methods mostly used to compare network
fits (in terms of goodness of fit) or extract one from the family (based
on penalty parameter and/or goodness of it). See the documentation for
[`getBestModel()`](https://pln-team.github.io/PLNmodels/reference/getBestModel.md),
[`getModel()`](https://pln-team.github.io/PLNmodels/reference/getModel.md)
and
[plot()](https://pln-team.github.io/PLNmodels/reference/plot.Networkfamily.md)
for the user-facing ones.

## See also

The function
[`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md),
the class
[`PLNnetworkfit`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfit.md)

## Super classes

[`PLNfamily`](https://pln-team.github.io/PLNmodels/reference/PLNfamily.md)
-\>
[`Networkfamily`](https://pln-team.github.io/PLNmodels/reference/Networkfamily.md)
-\> `PLNnetworkfamily`

## Methods

### Public methods

- [`PLNnetworkfamily$new()`](#method-PLNnetworkfamily-initialize)

- [`PLNnetworkfamily$stability_selection()`](#method-PLNnetworkfamily-stability_selection)

- [`PLNnetworkfamily$clone()`](#method-PLNnetworkfamily-clone)

Inherited methods

- [`PLNfamily$getModel()`](https://pln-team.github.io/PLNmodels/reference/PLNfamily.html#method-getModel)
- [`PLNfamily$print()`](https://pln-team.github.io/PLNmodels/reference/PLNfamily.html#method-print)
- [`Networkfamily$coefficient_path()`](https://pln-team.github.io/PLNmodels/reference/Networkfamily.html#method-coefficient_path)
- [`Networkfamily$getBestModel()`](https://pln-team.github.io/PLNmodels/reference/Networkfamily.html#method-getBestModel)
- [`Networkfamily$optimize()`](https://pln-team.github.io/PLNmodels/reference/Networkfamily.html#method-optimize)
- [`Networkfamily$plot()`](https://pln-team.github.io/PLNmodels/reference/Networkfamily.html#method-plot)
- [`Networkfamily$plot_objective()`](https://pln-team.github.io/PLNmodels/reference/Networkfamily.html#method-plot_objective)
- [`Networkfamily$plot_stars()`](https://pln-team.github.io/PLNmodels/reference/Networkfamily.html#method-plot_stars)
- [`Networkfamily$postTreatment()`](https://pln-team.github.io/PLNmodels/reference/Networkfamily.html#method-postTreatment)
- [`Networkfamily$show()`](https://pln-team.github.io/PLNmodels/reference/Networkfamily.html#method-show)

------------------------------------------------------------------------

### `PLNnetworkfamily$new()`

Initialize all models in the collection

#### Usage

    PLNnetworkfamily$new(penalties, data, control)

#### Arguments

- `penalties`:

  a vector of positive real number controlling the level of sparsity of
  the underlying network.

- `data`:

  a named list used internally to carry the data matrices

- `control`:

  a list for controlling the optimization.

#### Returns

Update current
[`PLNnetworkfit`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfit.md)
with smart starting values

------------------------------------------------------------------------

### `PLNnetworkfamily$stability_selection()`

Compute the stability path by stability selection

#### Usage

    PLNnetworkfamily$stability_selection(
      subsamples = NULL,
      control = PLNnetwork_param()
    )

#### Arguments

- `subsamples`:

  a list of vectors describing the subsamples. The number of vectors (or
  list length) determines the number of subsamples used in the stability
  selection. Automatically set to 20 subsamples with size `10*sqrt(n)`
  if `n >= 144` and `0.8*n` otherwise following Liu et al. (2010)
  recommendations.

- `control`:

  a list controlling the main optimization process in each call to
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md).
  See
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
  and
  [`PLN_param()`](https://pln-team.github.io/PLNmodels/reference/PLN_param.md)
  for details.

------------------------------------------------------------------------

### `PLNnetworkfamily$clone()`

The objects of this class are cloneable with this method.

#### Usage

    PLNnetworkfamily$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
fits <- PLNnetwork(Abundance ~ 1, data = trichoptera)
#> 
#>  Initialization...
#>  Adjusting 30 PLN with sparse inverse covariance estimation
#>  Joint optimization alternating gradient descent and graphical-lasso
#>  sparsifying penalty = 0.5246001 
    sparsifying penalty = 0.4845578 
    sparsifying penalty = 0.4475719 
    sparsifying penalty = 0.4134091 
    sparsifying penalty = 0.381854 
    sparsifying penalty = 0.3527074 
    sparsifying penalty = 0.3257855 
    sparsifying penalty = 0.3009186 
    sparsifying penalty = 0.2779497 
    sparsifying penalty = 0.2567341 
    sparsifying penalty = 0.2371378 
    sparsifying penalty = 0.2190373 
    sparsifying penalty = 0.2023183 
    sparsifying penalty = 0.1868756 
    sparsifying penalty = 0.1726115 
    sparsifying penalty = 0.1594362 
    sparsifying penalty = 0.1472666 
    sparsifying penalty = 0.1360259 
    sparsifying penalty = 0.1256431 
    sparsifying penalty = 0.1160529 
    sparsifying penalty = 0.1071947 
    sparsifying penalty = 0.09901259 
    sparsifying penalty = 0.09145504 
    sparsifying penalty = 0.08447436 
    sparsifying penalty = 0.0780265 
    sparsifying penalty = 0.07207081 
    sparsifying penalty = 0.0665697 
    sparsifying penalty = 0.0614885 
    sparsifying penalty = 0.05679513 
    sparsifying penalty = 0.05246001 

#>  Post-treatments
#>  DONE!
#> Warning: ! 1 species is degenerate, in 15 of the 30 models: "Hve".
#> ℹ Their zeros are fitted by latent means going to minus infinity: their latent
#>   variance exceeds 100, or is kept from growing by the latent floor (see
#>   `latent_floor` in `PLNnetwork_param()`).
#> ℹ This happens to species that are often absent but abundant when present,
#>   notably those absent from a whole group of samples: adding the covariate that
#>   explains the absences helps for these (see `structural_zeros()`).
#> ℹ See the fields degenerate_species and floored_species of a fit, and
#>   `options(PLNmodels.latent_variance_threshold = )` to change the threshold.
#> Warning: ! 1 of the 30 fits stopped at the maximal number of iterations (`maxit_out`)
#>   before convergence, for penalties 0.159.
#> ℹ Their criteria may be irregular along the penalty path. Increase `maxit_out`
#>   in `config_optim`; non-converged fits are circled in `plot()`, and their
#>   iterations are shown by `plot(type = "diagnostic")`.
class(fits)
#> [1] "PLNnetworkfamily" "Networkfamily"    "PLNfamily"        "R6"              
```
