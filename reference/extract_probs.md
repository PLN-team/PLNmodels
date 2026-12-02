# Extract edge selection frequency in bootstrap subsamples

Extracts edge selection frequency in networks reconstructed from
bootstrap subsamples during the stars stability selection procedure, as
either a matrix or a named vector. In the latter case, edge names follow
igraph naming convention.

## Usage

``` r
extract_probs(
  Robject,
  penalty = NULL,
  index = NULL,
  crit = c("StARS", "BIC", "EBIC"),
  format = c("matrix", "vector"),
  tol = 1e-05
)
```

## Arguments

- Robject:

  an object with class
  [`PLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfamily.md),
  i.e. an output from
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)

- penalty:

  penalty used for the bootstrap subsamples

- index:

  Integer index of the model to be returned. Only the first value is
  taken into account.

- crit:

  a character for the criterion used to performed the selection. Either
  "BIC", "ICL", "EBIC", "StARS", "R_squared". Default is `ICL` for
  `PLNPCA`, and `BIC` for `PLNnetwork`. If StARS (Stability Approach to
  Regularization Selection) is chosen and stability selection was not
  yet performed, the function will call the method
  [`stability_selection()`](https://pln-team.github.io/PLNmodels/reference/stability_selection.md)
  with default argument.

- format:

  output format. Either a matrix (default) or a named vector.

- tol:

  tolerance for rounding error when comparing penalties.

## Value

Either a matrix or named vector of edge-wise probabilities. In the
latter case, edge names follow igraph convention.

## Examples

``` r
data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
nets <- PLNnetwork(Abundance ~ 1 + offset(log(Offset)), data = trichoptera)
#> 
#>  Initialization...
#>  Adjusting 30 PLN with sparse inverse covariance estimation
#>  Joint optimization alternating gradient descent and graphical-lasso
#>  sparsifying penalty = 0.3942411 
    sparsifying penalty = 0.364149 
    sparsifying penalty = 0.3363538 
    sparsifying penalty = 0.3106802 
    sparsifying penalty = 0.2869663 
    sparsifying penalty = 0.2650624 
    sparsifying penalty = 0.2448304 
    sparsifying penalty = 0.2261427 
    sparsifying penalty = 0.2088814 
    sparsifying penalty = 0.1929377 
    sparsifying penalty = 0.1782109 
    sparsifying penalty = 0.1646082 
    sparsifying penalty = 0.1520438 
    sparsifying penalty = 0.1404384 
    sparsifying penalty = 0.1297189 
    sparsifying penalty = 0.1198176 
    sparsifying penalty = 0.110672 
    sparsifying penalty = 0.1022245 
    sparsifying penalty = 0.09442179 
    sparsifying penalty = 0.08721465 
    sparsifying penalty = 0.08055763 
    sparsifying penalty = 0.07440874 
    sparsifying penalty = 0.06872918 
    sparsifying penalty = 0.06348314 
    sparsifying penalty = 0.05863753 
    sparsifying penalty = 0.05416178 
    sparsifying penalty = 0.05002766 
    sparsifying penalty = 0.04620909 
    sparsifying penalty = 0.04268199 
    sparsifying penalty = 0.03942411 

#>  Post-treatments
#>  DONE!
if (FALSE) { # \dontrun{
stability_selection(nets)
probs <- extract_probs(nets, crit = "StARS", format = "vector")
probs
} # }

if (FALSE) { # \dontrun{
## Add edge attributes to graph using igraph
net_stars <- getBestModel(nets, "StARS")
g <- plot(net_stars, type = "partial_cor", plot=F)
library(igraph)
E(g)$prob <- probs[as_ids(E(g))]
g
} # }
```
