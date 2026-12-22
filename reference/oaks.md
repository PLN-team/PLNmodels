# Oaks amplicon data set

This data set gives the abundance of 114 taxa (66 bacterial OTU, 48
fungal OTUs) in 116 samples. For each sample, 11 additional covariates
are known.

## Usage

``` r
oaks
```

## Format

A data frame with 13 variables:

- Abundance: A 114 taxa by 116 samples count matrix

- Offset: A 114 taxa by 116 samples offset matrix

- Sample: Unique sample id

- tree: Tree status with respect to the pathogen (susceptible,
  intermediate or resistant)

- branch: Unique branch id in each tree (4 branches were sampled in each
  tree, with 10 leaves per branch)

- leafNO: Unique leaf id in each tree (40 leaves were sampled in each
  tree)

- distTObase: Distance of the sampled leaf to the base of the branch

- distTOtrunk: Distance of the sampled leaf to the base of the tree
  trunk

- distTOground: Distance of the sampled leaf to the base of the ground

- pmInfection: Powdery mildew infection, proportion of the upper leaf
  area displaying mildew symptoms

- orientation: Orientation of the branch (South-West SW or North-East
  NE)

- readsTOTfun: Total number of ITS1 reads for that leaf

- readsTOTbac: Total number of 16S reads for that leaf

## Source

Data from B. Jakuschkin and coauthors.

## References

Jakuschkin, B., Fievet, V., Schwaller, L. et al. Deciphering the
Pathobiome: Intra- and Interkingdom Interactions Involving the Pathogen
Erysiphe alphitoides . Microb Ecol 72, 870–880 (2016).
[doi:10.1007/s00248-016-0777-x](https://doi.org/10.1007/s00248-016-0777-x)

## See also

[`prepare_data()`](https://pln-team.github.io/PLNmodels/reference/prepare_data.md)

## Examples

``` r
data(oaks)
# \donttest{
oaks_networks <- PLNnetwork(formula = Abundance ~ 1 + offset(log(Offset)), data = oaks)
#> 
#>  Initialization...
#>  Adjusting 30 PLN with sparse inverse covariance estimation
#>  Joint optimization alternating gradient descent and graphical-lasso
#>  sparsifying penalty = 0.8342616 
    sparsifying penalty = 0.7705831 
    sparsifying penalty = 0.7117652 
    sparsifying penalty = 0.6574367 
    sparsifying penalty = 0.6072552 
    sparsifying penalty = 0.5609039 
    sparsifying penalty = 0.5180906 
    sparsifying penalty = 0.4785452 
    sparsifying penalty = 0.4420182 
    sparsifying penalty = 0.4082794 
    sparsifying penalty = 0.3771157 
    sparsifying penalty = 0.3483308 
    sparsifying penalty = 0.321743 
    sparsifying penalty = 0.2971847 
    sparsifying penalty = 0.2745008 
    sparsifying penalty = 0.2535484 
    sparsifying penalty = 0.2341953 
    sparsifying penalty = 0.2163193 
    sparsifying penalty = 0.1998079 
    sparsifying penalty = 0.1845567 
    sparsifying penalty = 0.1704697 
    sparsifying penalty = 0.1574578 
    sparsifying penalty = 0.1454392 
    sparsifying penalty = 0.134338 
    sparsifying penalty = 0.1240841 
    sparsifying penalty = 0.1146128 
    sparsifying penalty = 0.1058645 
    sparsifying penalty = 0.09778399 
    sparsifying penalty = 0.09032022 
    sparsifying penalty = 0.08342616 

#>  Post-treatments
#>  DONE!
#> Warning: ! 19 species are degenerate, in 25 of the 30 models: "f_OTU_46", "f_OTU_1011",
#>   "f_OTU_32", "f_OTU_579", "f_OTU_1090", "E_alphitoides", "b_OTU_662",
#>   "f_OTU_68", "f_OTU_662", "b_OTU_182", "b_OTU_1045", "b_OTU_109",
#>   "b_OTU_1093", "b_OTU_548", "f_OTU_4", "f_OTU_30", "f_OTU_65", "f_OTU_1656",
#>   and "b_OTU_39".
#> ℹ Their zeros are fitted by latent means going to minus infinity: their latent
#>   variance exceeds 100, or is held by the latent floor (see `latent_floor` in
#>   `PLNnetwork_param()`).
#> ℹ This happens to species that are often absent but abundant when present,
#>   notably those absent from a whole group of samples: adding the covariate that
#>   explains the absences helps for these (see `structural_zeros()`).
#> ℹ See the fields degenerate_species and floored_species of a fit, and
#>   `options(PLNmodels.latent_variance_threshold = )` to change the threshold.
# }
```
