# Model extraction from a collection of models

Model extraction from a collection of models

## Usage

``` r
# S3 method for class 'PLNPCAfamily'
getModel(Robject, var, index = NULL)

getModel(Robject, var, index)

# S3 method for class 'PLNmixturefamily'
getModel(Robject, var, index = NULL)

# S3 method for class 'Networkfamily'
getModel(Robject, var, index = NULL)

# S3 method for class 'PLNnetworkfamily'
getModel(Robject, var, index = NULL)

# S3 method for class 'ZIPLNnetworkfamily'
getModel(Robject, var, index = NULL)
```

## Arguments

- Robject:

  an R6 object with class
  [`PLNPCAfamily`](https://pln-team.github.io/PLNmodels/reference/PLNPCAfamily.md),
  [`PLNmixturefamily`](https://pln-team.github.io/PLNmodels/reference/PLNmixturefamily.md),
  [`PLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfamily.md)
  or
  [`ZIPLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetworkfamily.md)

- var:

  value of the parameter that identifies the model to be extracted from
  the collection: the rank for `PLNPCA`, the number of clusters for
  `PLNmixture`, the penalty for the networks. If no exact match is
  found, the model with closest parameter value is returned with a
  warning.

- index:

  Integer index of the model to be returned. Only the first value is
  taken into account.

## Value

an R6 object with class
[`PLNPCAfit`](https://pln-team.github.io/PLNmodels/reference/PLNPCAfit.md),
[`PLNmixturefit`](https://pln-team.github.io/PLNmodels/reference/PLNmixturefit.md),
[`PLNnetworkfit`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfit.md)
or
[`ZIPLNfit_sparse`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit_sparse.md)

## Methods (by class)

- `getModel(PLNPCAfamily)`: Model extraction for
  [`PLNPCAfamily`](https://pln-team.github.io/PLNmodels/reference/PLNPCAfamily.md)

- `getModel(PLNmixturefamily)`: Model extraction for
  [`PLNmixturefamily`](https://pln-team.github.io/PLNmodels/reference/PLNmixturefamily.md)

- `getModel(Networkfamily)`: Model extraction for
  [`PLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfamily.md)
  or
  [`ZIPLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetworkfamily.md)

- `getModel(PLNnetworkfamily)`: Model extraction for
  [`PLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfamily.md)

- `getModel(ZIPLNnetworkfamily)`: Model extraction for
  [`ZIPLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetworkfamily.md)

## Examples

``` r
# \donttest{
data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
myPCA <- PLNPCA(Abundance ~ 1 + offset(log(Offset)), data = trichoptera, ranks = 1:5)
#> 
#>  Initialization...
#> 
#>  Adjusting 5 PLN models for PCA analysis.
#>   Rank approximation = 1 
     Rank approximation = 2 
     Rank approximation = 3 
     Rank approximation = 4 
     Rank approximation = 5 

#>  Post-treatments
#>  DONE!
myModel <- getModel(myPCA, 2)
# }
```
