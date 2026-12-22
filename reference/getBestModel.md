# Best model extraction from a collection of models

Best model extraction from a collection of models

## Usage

``` r
# S3 method for class 'PLNPCAfamily'
getBestModel(Robject, crit = c("ICL", "BIC"), ...)

getBestModel(Robject, crit, ...)

# S3 method for class 'PLNmixturefamily'
getBestModel(Robject, crit = c("ICL", "BIC", "loglik"), ...)

# S3 method for class 'Networkfamily'
getBestModel(Robject, crit = c("BIC", "EBIC", "StARS"), ...)

# S3 method for class 'PLNnetworkfamily'
getBestModel(Robject, crit = c("BIC", "EBIC", "StARS"), ...)

# S3 method for class 'ZIPLNnetworkfamily'
getBestModel(Robject, crit = c("BIC", "EBIC", "StARS"), ...)
```

## Arguments

- Robject:

  an R6 object with class
  [`PLNPCAfamily`](https://pln-team.github.io/PLNmodels/reference/PLNPCAfamily.md),
  [`PLNmixturefamily`](https://pln-team.github.io/PLNmodels/reference/PLNmixturefamily.md),
  [`PLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfamily.md)
  or
  [`ZIPLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetworkfamily.md)

- crit:

  a character for the criterion used to perform the selection:

  - `"ICL"` (default) or `"BIC"` for `PLNPCA`;

  - `"ICL"` (default), `"BIC"` or `"loglik"` for `PLNmixture`;

  - `"BIC"` (default), `"EBIC"` or `"StARS"` for `PLNnetwork` and
    `ZIPLNnetwork`. If StARS (Stability Approach to Regularization
    Selection) is chosen and stability selection was not yet performed,
    the function calls
    [`stability_selection()`](https://pln-team.github.io/PLNmodels/reference/stability_selection.md)
    with its default arguments.

- ...:

  additional parameters for the StARS criterion (only for the networks):
  `stability`, a scalar indicating the target stability (= 1 - 2 beta)
  at which the network is selected. Default is `0.9`.

## Value

an R6 object with class
[`PLNPCAfit`](https://pln-team.github.io/PLNmodels/reference/PLNPCAfit.md),
[`PLNmixturefit`](https://pln-team.github.io/PLNmodels/reference/PLNmixturefit.md),
[`PLNnetworkfit`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfit.md)
or
[`ZIPLNfit_sparse`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit_sparse.md)

## Methods (by class)

- `getBestModel(PLNPCAfamily)`: Model extraction for
  [`PLNPCAfamily`](https://pln-team.github.io/PLNmodels/reference/PLNPCAfamily.md)

- `getBestModel(PLNmixturefamily)`: Model extraction for
  [`PLNmixturefamily`](https://pln-team.github.io/PLNmodels/reference/PLNmixturefamily.md)

- `getBestModel(Networkfamily)`: Model extraction for
  [`PLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfamily.md)
  or
  [`ZIPLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetworkfamily.md)

- `getBestModel(PLNnetworkfamily)`: Model extraction for
  [`PLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfamily.md)

- `getBestModel(ZIPLNnetworkfamily)`: Model extraction for
  [`ZIPLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetworkfamily.md)

## Examples

``` r
# \donttest{
data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
myPCA <- PLNPCA(Abundance ~ 1 + offset(log(Offset)), data = trichoptera, ranks = 1:4)
#> 
#>  Initialization...
#> 
#>  Adjusting 4 PLN models for PCA analysis.
#>   Rank approximation = 1 
     Rank approximation = 2 
     Rank approximation = 3 
     Rank approximation = 4 

#>  Post-treatments
#>  DONE!
myModel <- getBestModel(myPCA)
# }
```
