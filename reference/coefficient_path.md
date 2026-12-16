# Extract the regularization path of a PLNnetwork fit

Extract the regularization path of a PLNnetwork fit

## Usage

``` r
coefficient_path(Robject, precision = TRUE, corr = TRUE)
```

## Arguments

- Robject:

  an object with class
  [`Networkfamily`](https://pln-team.github.io/PLNmodels/reference/Networkfamily.md),
  i.e. an output from
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)

- precision:

  a logical, should the coefficients of the precision matrix Omega or
  the covariance matrix Sigma be sent back. Default is `TRUE`.

- corr:

  a logical, should the correlation (partial in case `precision = TRUE`)
  be sent back. Default is `TRUE`.

## Value

Sends back a tibble/data.frame.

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
head(coefficient_path(fits))
#>   Node1 Node2 Coeff   Penalty    Edge
#> 1   Aga   Che     0 0.5246001 Aga|Che
#> 2   Ath   Che     0 0.5246001 Ath|Che
#> 3   Cea   Che     0 0.5246001 Cea|Che
#> 4   Ced   Che     0 0.5246001 Ced|Che
#> 5   All   Che     0 0.5246001 All|Che
#> 6   Che   Hyc     0 0.5246001 Che|Hyc
```
