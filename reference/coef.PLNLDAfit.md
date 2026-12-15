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
#> Che -0.10552665
#> Hyc  0.64046350
#> Hym  0.06691016
#> Hys -0.36171230
#> Psy  0.33825071
#> Aga  0.24217836
#> Glo  0.13526294
#> Ath  0.05759726
#> Cea  0.47032509
#> Ced  0.13317190
#> Set  0.38686944
#> All  0.10874022
#> Han  0.16615070
#> Hfo  0.38754275
#> Hsp  0.31539793
#> Hve  0.15965611
#> Sta  0.26053899
```
