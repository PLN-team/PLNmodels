# Extract and plot the network (partial correlation, support or inverse covariance) from a [`PLNnetworkfit`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfit.md) object

Extract and plot the network (partial correlation, support or inverse
covariance) from a
[`PLNnetworkfit`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfit.md)
object

## Usage

``` r
# S3 method for class 'PLNnetworkfit'
plot(
  x,
  type = c("partial_cor", "support"),
  output = c("igraph", "corrplot"),
  edge.color = c("#F8766D", "#00BFC4"),
  remove.isolated = FALSE,
  node.labels = NULL,
  layout = layout_in_circle,
  edge.alpha = 0.2,
  plot = TRUE,
  ...
)
```

## Arguments

- x:

  an R6 object with class
  [`PLNnetworkfit`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfit.md)

- type:

  character. Value of the weight of the edges in the network, either
  "partial_cor" (partial correlation) or "support" (binary). Default is
  `"partial_cor"`.

- output:

  the type of output used: either 'igraph' or 'corrplot'. Default is
  `'igraph'`.

- edge.color:

  Length 2 color vector. Color for positive/negative edges. Default is
  `c("#F8766D", "#00BFC4")`. Only relevant for igraph output.

- remove.isolated:

  if `TRUE`, isolated node are remove before plotting. Only relevant for
  igraph output.

- node.labels:

  vector of character. The labels of the nodes. The default will use the
  column names ot the response matrix.

- layout:

  an optional igraph layout. Only relevant for igraph output.

- edge.alpha:

  opacity of the weakest edge, the strongest one being fully opaque, so
  that the strength of an edge can be read off a dense network. Default
  is `0.2`. Set it to `1` for uniformly opaque edges. Only relevant for
  igraph output with `type = "partial_cor"`.

- plot:

  logical. Should the final network be displayed or only sent back to
  the user. Default is `TRUE`.

- ...:

  Not used (S3 compatibility).

## Value

Send back an invisible object (igraph or Matrix, depending on the output
chosen) and optionally displays a graph (via igraph or corrplot for
large ones)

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
myNet <- getBestModel(fits)
if (FALSE) { # \dontrun{
plot(myNet)
} # }
```
