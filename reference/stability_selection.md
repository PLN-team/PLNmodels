# Compute the stability path by stability selection

This function computes the StARS stability criteria over a path of
penalties. If a path has already been computed, the functions stops with
a message unless `force = TRUE` has been specified.

## Usage

``` r
stability_selection(
  Robject,
  subsamples = NULL,
  control = PLNnetwork_param(),
  force = FALSE
)
```

## Arguments

- Robject:

  an object with class
  [`PLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfamily.md)
  or
  [`ZIPLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetworkfamily.md),
  i.e. an output from
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
  or
  [`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md)

- subsamples:

  a list of vectors describing the subsamples. The number of vectors (or
  list length) determines th number of subsamples used in the stability
  selection. Automatically set to 20 subsamples with size `10*sqrt(n)`
  if `n >= 144` and `0.8*n` otherwise following Liu et al. (2010)
  recommendations.

- control:

  a list controlling the main optimization process in each call to
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
  or
  [`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md).
  See
  [`PLN_param()`](https://pln-team.github.io/PLNmodels/reference/PLN_param.md)
  or
  [`ZIPLN_param()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN_param.md)
  for details.

- force:

  force computation of the stability path, even if a previous one has
  been detected.

## Value

the list of subsamples. The estimated probabilities of selection of the
edges are stored in the fields `stability_path` of the initial Robject
with class
[`Networkfamily`](https://pln-team.github.io/PLNmodels/reference/Networkfamily.md)

## Details

The subsamples are fitted in parallel with
[`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html): set
the number of workers with `options(mc.cores = )` (Unix-like systems
only), preferably with a single BLAS thread (see the vignette "PLN").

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
if (FALSE) { # \dontrun{
## the subsamples are fitted in parallel on 2 workers, with a single BLAS thread
RhpcBLASctl::blas_set_num_threads(1)
options(mc.cores = 2)
n <- nrow(trichoptera)
subs <- replicate(10, sample.int(n, size = n/2), simplify = FALSE)
stability_selection(fits, subsamples = subs)
options(mc.cores = 1)
} # }
```
