# Extract model coefficients

Extracts model coefficients from objects returned by
[`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md) and its
variants

## Usage

``` r
# S3 method for class 'PLNmixturefit'
coef(object, type = c("main", "means", "covariance", "mixture"), ...)
```

## Arguments

- object:

  an R6 object with class
  [`PLNmixturefit`](https://pln-team.github.io/PLNmodels/reference/PLNmixturefit.md)

- type:

  type of parameter that should be extracted. Either "main" (default)
  for \$\$\Theta\$\$, "means" for \$\$\mu\$\$, "mixture" for \$\$\pi\$\$
  or "covariance" for \$\$\Sigma\$\$

- ...:

  additional parameters for S3 compatibility. Not used

## Value

A matrix of coefficients extracted from the PLNfit model.

## See also

[`sigma.PLNmixturefit()`](https://pln-team.github.io/PLNmodels/reference/sigma.PLNmixturefit.md)

## Examples

``` r
data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
myPLN <- PLNmixture(Abundance ~ 1 + offset(log(Offset)),
           data = trichoptera, control = PLNmixture_param(smoothing = "none"))  %>% getBestModel()
#> 
#>  Initialization...
#> 
#>  Adjusting 5 PLN mixture models (2 starts) 
#>  number of cluster = 1 
    number of cluster = 2 
    number of cluster = 3 
    number of cluster = 4 
    number of cluster = 5 
    number of cluster = 1 
    number of cluster = 2 
    number of cluster = 3 
    number of cluster = 4 
    number of cluster = 5 

#>  Post-treatments
#>  DONE!
coef(myPLN) ## Theta - empty here
#>      [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10] [,11] [,12] [,13] [,14]
#>      [,15] [,16] [,17]
coef(myPLN, type = "mixture") ## pi
#> [1] 0.8166411 0.1833589
coef(myPLN, type = "means") ## mu
#>      Intercept Intercept.1
#> Che -7.1618858 -20.1661902
#> Hyc -8.3341274  -7.7107244
#> Hym -2.6804249  -4.8711107
#> Hys -6.5847380  -8.4252967
#> Psy -0.5083692  -0.9250807
#> Aga -3.7185793  -6.9671013
#> Glo -6.4249533  -6.3417417
#> Ath -5.8071588  -7.2361892
#> Cea -7.5737020  -7.1384180
#> Ced -3.5434796  -4.5482950
#> Set -4.4590795  -3.3371839
#> All -4.3616993  -7.7461464
#> Han -4.2379122  -3.3917884
#> Hfo -6.6675075  -3.6419487
#> Hsp -4.9187336  -1.6973664
#> Hve -6.3460275  -8.0667472
#> Sta -2.7483525  -3.5664146
coef(myPLN, type = "covariance") ## Sigma
#> [[1]]
#> 17 x 17 sparse Matrix of class "dgCMatrix"
#>   [[ suppressing 17 column names ‘Che’, ‘Hyc’, ‘Hym’ ... ]]
#>                                                                          
#> Che 0.7185062 .         .         .         .         .         .        
#> Hyc .         0.7185062 .         .         .         .         .        
#> Hym .         .         0.7185062 .         .         .         .        
#> Hys .         .         .         0.7185062 .         .         .        
#> Psy .         .         .         .         0.7185062 .         .        
#> Aga .         .         .         .         .         0.7185062 .        
#> Glo .         .         .         .         .         .         0.7185062
#> Ath .         .         .         .         .         .         .        
#> Cea .         .         .         .         .         .         .        
#> Ced .         .         .         .         .         .         .        
#> Set .         .         .         .         .         .         .        
#> All .         .         .         .         .         .         .        
#> Han .         .         .         .         .         .         .        
#> Hfo .         .         .         .         .         .         .        
#> Hsp .         .         .         .         .         .         .        
#> Hve .         .         .         .         .         .         .        
#> Sta .         .         .         .         .         .         .        
#>                                                                          
#> Che .         .         .         .         .         .         .        
#> Hyc .         .         .         .         .         .         .        
#> Hym .         .         .         .         .         .         .        
#> Hys .         .         .         .         .         .         .        
#> Psy .         .         .         .         .         .         .        
#> Aga .         .         .         .         .         .         .        
#> Glo .         .         .         .         .         .         .        
#> Ath 0.7185062 .         .         .         .         .         .        
#> Cea .         0.7185062 .         .         .         .         .        
#> Ced .         .         0.7185062 .         .         .         .        
#> Set .         .         .         0.7185062 .         .         .        
#> All .         .         .         .         0.7185062 .         .        
#> Han .         .         .         .         .         0.7185062 .        
#> Hfo .         .         .         .         .         .         0.7185062
#> Hsp .         .         .         .         .         .         .        
#> Hve .         .         .         .         .         .         .        
#> Sta .         .         .         .         .         .         .        
#>                                  
#> Che .         .         .        
#> Hyc .         .         .        
#> Hym .         .         .        
#> Hys .         .         .        
#> Psy .         .         .        
#> Aga .         .         .        
#> Glo .         .         .        
#> Ath .         .         .        
#> Cea .         .         .        
#> Ced .         .         .        
#> Set .         .         .        
#> All .         .         .        
#> Han .         .         .        
#> Hfo .         .         .        
#> Hsp 0.7185062 .         .        
#> Hve .         0.7185062 .        
#> Sta .         .         0.7185062
#> 
#> [[2]]
#> 17 x 17 sparse Matrix of class "dgCMatrix"
#>   [[ suppressing 17 column names ‘Che’, ‘Hyc’, ‘Hym’ ... ]]
#>                                                                          
#> Che 0.9637028 .         .         .         .         .         .        
#> Hyc .         0.9637028 .         .         .         .         .        
#> Hym .         .         0.9637028 .         .         .         .        
#> Hys .         .         .         0.9637028 .         .         .        
#> Psy .         .         .         .         0.9637028 .         .        
#> Aga .         .         .         .         .         0.9637028 .        
#> Glo .         .         .         .         .         .         0.9637028
#> Ath .         .         .         .         .         .         .        
#> Cea .         .         .         .         .         .         .        
#> Ced .         .         .         .         .         .         .        
#> Set .         .         .         .         .         .         .        
#> All .         .         .         .         .         .         .        
#> Han .         .         .         .         .         .         .        
#> Hfo .         .         .         .         .         .         .        
#> Hsp .         .         .         .         .         .         .        
#> Hve .         .         .         .         .         .         .        
#> Sta .         .         .         .         .         .         .        
#>                                                                          
#> Che .         .         .         .         .         .         .        
#> Hyc .         .         .         .         .         .         .        
#> Hym .         .         .         .         .         .         .        
#> Hys .         .         .         .         .         .         .        
#> Psy .         .         .         .         .         .         .        
#> Aga .         .         .         .         .         .         .        
#> Glo .         .         .         .         .         .         .        
#> Ath 0.9637028 .         .         .         .         .         .        
#> Cea .         0.9637028 .         .         .         .         .        
#> Ced .         .         0.9637028 .         .         .         .        
#> Set .         .         .         0.9637028 .         .         .        
#> All .         .         .         .         0.9637028 .         .        
#> Han .         .         .         .         .         0.9637028 .        
#> Hfo .         .         .         .         .         .         0.9637028
#> Hsp .         .         .         .         .         .         .        
#> Hve .         .         .         .         .         .         .        
#> Sta .         .         .         .         .         .         .        
#>                                  
#> Che .         .         .        
#> Hyc .         .         .        
#> Hym .         .         .        
#> Hys .         .         .        
#> Psy .         .         .        
#> Aga .         .         .        
#> Glo .         .         .        
#> Ath .         .         .        
#> Cea .         .         .        
#> Ced .         .         .        
#> Set .         .         .        
#> All .         .         .        
#> Han .         .         .        
#> Hfo .         .         .        
#> Hsp 0.9637028 .         .        
#> Hve .         0.9637028 .        
#> Sta .         .         0.9637028
#> 
```
