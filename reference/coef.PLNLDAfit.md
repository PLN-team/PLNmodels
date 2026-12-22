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
#> Che -0.10377116
#> Hyc  3.55410240
#> Hym  0.06690959
#> Hys -0.38405010
#> Psy  0.33825046
#> Aga  0.24217576
#> Glo  0.13534900
#> Ath  0.05768822
#> Cea  0.56605910
#> Ced  0.13317494
#> Set  0.38695906
#> All  0.10874367
#> Han  0.16618394
#> Hfo  0.38750029
#> Hsp  0.31535012
#> Hve  0.15983844
#> Sta  0.26054133
```
