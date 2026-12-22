# Extracts model coefficients from objects returned by [`PLNLDA()`](https://pln-team.github.io/PLNmodels/reference/PLNLDA.md)

The method for objects returned by
[`PLNLDA()`](https://pln-team.github.io/PLNmodels/reference/PLNLDA.md)
only returns coefficients associated to the \$\$\Theta\$\$ part of the
model (see the PLNLDA vignette for mathematical details).

## Usage

``` r
# S3 method for class 'PLNLDAfit'
coef(object, ...)
```

## Arguments

- object:

  an R6 object with class PLNLDAfit

- ...:

  additional parameters for S3 compatibility. Not used

## Value

Either NULL or a matrix of coefficients extracted from the PLNLDAfit
model.

## Examples

``` r
data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
myPLNLDA <- PLNLDA(Abundance ~ Wind, grouping = Group, data = trichoptera)
#> 
#>  Performing discriminant Analysis...
#>  DONE!
coef(myPLNLDA)
#>            Wind
#> Che -0.10378317
#> Hyc  3.55429744
#> Hym  0.06690960
#> Hys -0.38406293
#> Psy  0.33825046
#> Aga  0.24217653
#> Glo  0.13534889
#> Ath  0.05768827
#> Cea  0.56604253
#> Ced  0.13317496
#> Set  0.38695901
#> All  0.10874338
#> Han  0.16618399
#> Hfo  0.38750091
#> Hsp  0.31535026
#> Hve  0.15983774
#> Sta  0.26054110
```
