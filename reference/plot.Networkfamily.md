# Display various outputs (goodness-of-fit criteria, robustness, diagnostic) associated with a collection of network fits (either [`PLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfamily.md) or [`ZIPLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetworkfamily.md))

Display various outputs (goodness-of-fit criteria, robustness,
diagnostic) associated with a collection of network fits (either
[`PLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfamily.md)
or
[`ZIPLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetworkfamily.md))

## Usage

``` r
# S3 method for class 'Networkfamily'
plot(
  x,
  type = c("criteria", "stability", "diagnostic"),
  criteria = c("loglik", "pen_loglik", "BIC", "EBIC"),
  reverse = FALSE,
  log.x = TRUE,
  stability = 0.9,
  ...
)

# S3 method for class 'PLNnetworkfamily'
plot(
  x,
  type = c("criteria", "stability", "diagnostic"),
  criteria = c("loglik", "pen_loglik", "BIC", "EBIC"),
  reverse = FALSE,
  log.x = TRUE,
  stability = 0.9,
  ...
)

# S3 method for class 'ZIPLNnetworkfamily'
plot(
  x,
  type = c("criteria", "stability", "diagnostic"),
  criteria = c("loglik", "pen_loglik", "BIC", "EBIC"),
  reverse = FALSE,
  log.x = TRUE,
  stability = 0.9,
  ...
)
```

## Arguments

- x:

  an R6 object with class
  [`PLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfamily.md)
  or
  [`ZIPLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetworkfamily.md)

- type:

  a character, either "criteria", "stability" or "diagnostic" for the
  type of plot. "criteria" circles the fits stopped by `maxit_out`
  before convergence. "diagnostic" shows the criterion maximized by each
  fit (minus the penalized bound) along the iterations of the
  alternating optimization, the iterations where a new species is
  bounded by the latent floor in red.

- criteria:

  Vector of criteria to plot, to be selected among "loglik"
  (log-likelihood), "BIC", "ICL", "R_squared", "EBIC" and "pen_loglik"
  (penalized log-likelihood). Default is c("loglik", "pen_loglik",
  "BIC", "EBIC"). Only used when `type = "criteria"`.

- reverse:

  A logical indicating whether to plot the value of the criteria in the
  "natural" direction (loglik - 0.5 penalty) or in the "reverse"
  direction (-2 loglik + penalty). Default to FALSE, i.e use the natural
  direction, on the same scale as the log-likelihood.

- log.x:

  logical: should the x-axis be represented in log-scale? Default is
  `TRUE`.

- stability:

  scalar: the targeted level of stability in stability plot. Default is
  .9.

- ...:

  additional parameters for S3 compatibility. Not used

## Value

Produces either a diagnostic plot (with `type = 'diagnostic'`), a
stability plot (with `type = 'stability'`) or the evolution of the
criteria of the different models considered (with `type = 'criteria'`,
the default).

## Details

The BIC and ICL criteria have the form 'loglik - 1/2 \* penalty' so that
they are on the same scale as the model log-likelihood. You can change
this direction and use the alternate form '-2\*loglik + penalty', as
some authors do, by setting `reverse = TRUE`.

## Functions

- `plot(PLNnetworkfamily)`: Display various outputs associated with a
  collection of network fits

- `plot(ZIPLNnetworkfamily)`: Display various outputs associated with a
  collection of network fits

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
if (FALSE) { # \dontrun{
plot(fits)
} # }
```
