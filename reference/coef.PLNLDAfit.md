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
#> Che -0.10371867
#> Hyc  3.55324421
#> Hym  0.06690940
#> Hys -0.38399311
#> Psy  0.33825045
#> Aga  0.24217516
#> Glo  0.13534857
#> Ath  0.05768823
#> Cea  0.56613431
#> Ced  0.13317491
#> Set  0.38695845
#> All  0.10874325
#> Han  0.16618222
#> Hfo  0.38749808
#> Hsp  0.31534866
#> Hve  0.15983778
#> Sta  0.26054120
```
