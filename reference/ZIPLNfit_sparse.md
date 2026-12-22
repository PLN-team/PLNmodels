# An R6 Class to represent a ZIPLNfit in a standard, general framework, with sparse inverse residual covariance

An R6 Class to represent a ZIPLNfit in a standard, general framework,
with sparse inverse residual covariance

## Super class

[`ZIPLNfit`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.md)
-\> `ZIPLNfit_sparse`

## Active bindings

- `penalty`:

  the global level of sparsity in the current model

- `penalty_weights`:

  a matrix of weights controlling the amount of penalty element-wise.

- `penalty_scale`:

  the scale on which the penalty applies, `"covariance"` or
  `"correlation"` (see
  [`PLNnetwork_param()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork_param.md))

- `latent_floor`:

  the lower bound on `exp(O + M)` for the species in `floored_species`,
  `NULL` if none (see
  [`PLNnetwork_param()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork_param.md))

- `floored_species`:

  names of the species whose variational means are bounded by
  `latent_floor`, as in
  [`PLNnetworkfit`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfit.md)

- `n_edges`:

  number of edges of the network (non-null coefficients of the sparse
  precision matrix)

- `nb_param_pln`:

  number of parameters in the PLN part of the current model

- `vcov_model`:

  character: the model used for the residual covariance

- `pen_loglik`:

  variational lower bound of the l1-penalized loglikelihood, as in
  [`PLNnetworkfit`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfit.md)

- `ebic_gamma`:

  the tuning parameter gamma of the EBIC, as in
  [`PLNnetworkfit`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfit.md)

- `EBIC`:

  variational lower bound of the EBIC of Foygel and Drton (2010), that
  is the BIC with the additional penalty 2 gamma \|E\| log(p) on the
  edge set

- `density`:

  proportion of non-null edges in the network

- `criteria`:

  a vector with loglik, penalized loglik, BIC, EBIC, ICL, R_squared,
  number of parameters, number of edges and graph density

## Methods

### Public methods

- [`ZIPLNfit_sparse$new()`](#method-ZIPLNfit_sparse-initialize)

- [`ZIPLNfit_sparse$optimize()`](#method-ZIPLNfit_sparse-optimize)

- [`ZIPLNfit_sparse$latent_network()`](#method-ZIPLNfit_sparse-latent_network)

- [`ZIPLNfit_sparse$plot_network()`](#method-ZIPLNfit_sparse-plot_network)

- [`ZIPLNfit_sparse$clone()`](#method-ZIPLNfit_sparse-clone)

Inherited methods

- [`ZIPLNfit$optimize_vestep()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.html#method-optimize_vestep)
- [`ZIPLNfit$predict()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.html#method-predict)
- [`ZIPLNfit$print()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.html#method-print)
- [`ZIPLNfit$show()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.html#method-show)
- [`ZIPLNfit$update()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.html#method-update)

------------------------------------------------------------------------

### `ZIPLNfit_sparse$new()`

Initialize a
[`ZIPLNfit_fixed`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit_fixed.md)
model

#### Usage

    ZIPLNfit_sparse$new(data, control)

#### Arguments

- `data`:

  a named list used internally to carry the data matrices

- `control`:

  a list for controlling the optimization. See details.

------------------------------------------------------------------------

### `ZIPLNfit_sparse$optimize()`

Call to the optimizer and update of the relevant fields. Reports
non-convergence of the graphical Lasso on top of
[`ZIPLNfit`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.md)'s
method.

#### Usage

    ZIPLNfit_sparse$optimize(data, control)

#### Arguments

- `data`:

  a named list used internally to carry the data matrices

- `control`:

  a list for controlling the optimization. See details.

------------------------------------------------------------------------

### `ZIPLNfit_sparse$latent_network()`

Extract interaction network in the latent space

#### Usage

    ZIPLNfit_sparse$latent_network(type = c("partial_cor", "support", "precision"))

#### Arguments

- `type`:

  edge value in the network. Can be "support" (binary edges),
  "precision" (coefficient of the precision matrix) or "partial_cor"
  (partial correlation between species)

#### Returns

a square matrix of size `ZIPLNfit_sparse$n`

------------------------------------------------------------------------

### `ZIPLNfit_sparse$plot_network()`

plot the latent network.

#### Usage

    ZIPLNfit_sparse$plot_network(
      type = c("partial_cor", "support"),
      output = c("igraph", "corrplot"),
      edge.color = c("#F8766D", "#00BFC4"),
      remove.isolated = FALSE,
      node.labels = NULL,
      layout = layout_in_circle,
      edge.alpha = 0.2,
      plot = TRUE
    )

#### Arguments

- `type`:

  edge value in the network. Either "precision" (coefficient of the
  precision matrix) or "partial_cor" (partial correlation between
  species).

- `output`:

  Output type. Either `igraph` (for the network) or `corrplot` (for the
  adjacency matrix)

- `edge.color`:

  Length 2 color vector. Color for positive/negative edges. Default is
  `c("#F8766D", "#00BFC4")`. Only relevant for igraph output.

- `remove.isolated`:

  if `TRUE`, isolated nodes are removed before plotting. Only relevant
  for igraph output.

- `node.labels`:

  vector of character. The labels of the nodes. The default uses the
  column names of the response matrix.

- `layout`:

  an optional igraph layout. Only relevant for igraph output.

- `edge.alpha`:

  opacity of the weakest edge, the strongest one being fully opaque, so
  that the strength of an edge can be read off a dense network. Default
  is `0.2`. Set it to `1` for uniformly opaque edges. Only relevant for
  igraph output with `type = "partial_cor"`.

- `plot`:

  logical. Should the final network be displayed or only sent back to
  the user. Default is `TRUE`.

------------------------------------------------------------------------

### `ZIPLNfit_sparse$clone()`

The objects of this class are cloneable with this method.

#### Usage

    ZIPLNfit_sparse$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
# \donttest{
# See other examples in function ZIPLN
data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
myPLN <- ZIPLN(Abundance ~ 1, data = trichoptera, control=  ZIPLN_param(penalty = 1))
#> ℹ The penalty now applies on the correlation scale by default: the penalties
#>   given are taken as such, between 0 and 1. Until version 1.3.2 they were on
#>   the covariance scale.
#> ℹ Set `penalty_scale = "covariance"` in the control parameters to get the
#>   former behavior back, or `penalty_scale = "correlation"` to keep the
#>   penalties as they are, without this message.
#> This message is displayed once per session.
#> 
#>  Adjusting a ZI-PLN model with sparse covariance model and single specific parameter(s) in Zero inflation component.
#>  DONE!
class(myPLN)
#> [1] "ZIPLNfit_sparse" "ZIPLNfit"        "R6"             
print(myPLN)
#> A multivariate Zero Inflated Poisson Lognormal fit with sparse covariance model.
#> ================================================================================
#>  nb_param    loglik       BIC       AIC       ICL n_edges      EBIC pen_loglik
#>        35 -1320.365 -1388.472 -1355.365 -2396.159       0 -1388.472  -1320.365
#>  density
#>        0
#> ================================================================================
#> * Useful fields
#>     $model_par, $var_par, $optim_par, $nb_param
#>     $loglik, $BIC, $ICL, $loglik_vec, $criteria
#> * Useful S3 methods
#>     print(), coef(), sigma(), fitted()
plot(myPLN)
#> Warning: no non-missing arguments to max; returning -Inf
#> Warning: vertex attribute size contains NAs. Replacing with default value 15
#> Warning: vertex attribute label.cex contains NAs. Replacing with default value 1

# }
```
