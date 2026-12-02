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
#> Che -0.10556832
#> Hyc  0.64095864
#> Hym  0.06691017
#> Hys -0.36183311
#> Psy  0.33825085
#> Aga  0.24217843
#> Glo  0.13526503
#> Ath  0.05759853
#> Cea  0.47056442
#> Ced  0.13317197
#> Set  0.38687140
#> All  0.10874109
#> Han  0.16615245
#> Hfo  0.38754570
#> Hsp  0.31539817
#> Hve  0.15965876
#> Sta  0.26053912
```
