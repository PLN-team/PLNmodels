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
#>  sparsifying penalty = 0.5246191 
    sparsifying penalty = 0.4845754 
    sparsifying penalty = 0.4475881 
    sparsifying penalty = 0.4134241 
    sparsifying penalty = 0.3818678 
    sparsifying penalty = 0.3527202 
    sparsifying penalty = 0.3257973 
    sparsifying penalty = 0.3009295 
    sparsifying penalty = 0.2779598 
    sparsifying penalty = 0.2567434 
    sparsifying penalty = 0.2371464 
    sparsifying penalty = 0.2190452 
    sparsifying penalty = 0.2023257 
    sparsifying penalty = 0.1868823 
    sparsifying penalty = 0.1726178 
    sparsifying penalty = 0.159442 
    sparsifying penalty = 0.1472719 
    sparsifying penalty = 0.1360308 
    sparsifying penalty = 0.1256477 
    sparsifying penalty = 0.1160571 
    sparsifying penalty = 0.1071986 
    sparsifying penalty = 0.09901618 
    sparsifying penalty = 0.09145836 
    sparsifying penalty = 0.08447742 
    sparsifying penalty = 0.07802933 
    sparsifying penalty = 0.07207342 
    sparsifying penalty = 0.06657212 
    sparsifying penalty = 0.06149072 
    sparsifying penalty = 0.05679719 
    sparsifying penalty = 0.05246191 

#>  Post-treatments
#>  DONE!
class(fits)
#> [1] "PLNnetworkfamily" "Networkfamily"    "PLNfamily"        "R6"              
```
