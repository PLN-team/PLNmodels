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
#>  Adjusting 5 PLN mixture models.
#>  number of cluster = 1 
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
#> [1] 0.16326531 0.28571429 0.24489796 0.26530612 0.04081633
coef(myPLN, type = "means") ## mu
#>      Intercept Intercept.1 Intercept.2 Intercept.3 Intercept.4
#> Che  -5.655087 -11.7528200 -13.1004185  -5.8542046 -14.3699035
#> Hyc  -5.695126 -11.7528200 -13.1004185  -6.5566425  -8.4919750
#> Hym  -3.711413  -2.1603280  -3.4794919  -2.5288003  -6.2037509
#> Hys  -5.643416  -6.0573108 -13.1004185  -5.4263186 -14.3699035
#> Psy  -1.062592  -0.6780933  -0.2309041  -0.5229023  -0.2098309
#> Aga  -5.651824  -3.5667729  -3.5581354  -3.5810350  -7.3737267
#> Glo  -5.651824 -11.7528200 -13.1004185  -4.7396068  -6.5242088
#> Ath  -4.929931  -6.0695134  -7.0523278  -4.7254990  -7.8059434
#> Cea  -5.655087 -11.7528200 -13.1004185  -6.5421509  -6.8768031
#> Ced  -3.349547  -3.3214762  -4.8700286  -2.8477435  -5.6485826
#> Set  -3.176206  -4.5886363  -5.6723322  -3.0021659  -3.6126674
#> All  -5.662230  -3.7867424  -4.3362367  -4.7438783  -8.5427325
#> Han  -2.205004  -2.9931630  -4.9562903  -6.5321694  -4.6786117
#> Hfo  -3.646500  -6.7851146 -13.1004185  -5.1741784  -3.5992006
#> Hsp  -1.623172  -5.4093734  -5.0596056  -3.9886788  -2.4357999
#> Hve -10.221537  -6.0937313  -7.6834045  -5.1676474  -7.8059434
#> Sta  -2.364982  -2.2931426  -3.0363369  -2.7314530  -5.7671128
coef(myPLN, type = "covariance") ## Sigma
#> [[1]]
#> 17 x 17 sparse Matrix of class "dgCMatrix"
#>   [[ suppressing 17 column names ‘Che’, ‘Hyc’, ‘Hym’ ... ]]
#>                                                                          
#> Che 0.2029259 .         .         .         .         .         .        
#> Hyc .         0.2029259 .         .         .         .         .        
#> Hym .         .         0.2029259 .         .         .         .        
#> Hys .         .         .         0.2029259 .         .         .        
#> Psy .         .         .         .         0.2029259 .         .        
#> Aga .         .         .         .         .         0.2029259 .        
#> Glo .         .         .         .         .         .         0.2029259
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
#> Ath 0.2029259 .         .         .         .         .         .        
#> Cea .         0.2029259 .         .         .         .         .        
#> Ced .         .         0.2029259 .         .         .         .        
#> Set .         .         .         0.2029259 .         .         .        
#> All .         .         .         .         0.2029259 .         .        
#> Han .         .         .         .         .         0.2029259 .        
#> Hfo .         .         .         .         .         .         0.2029259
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
#> Hsp 0.2029259 .         .        
#> Hve .         0.2029259 .        
#> Sta .         .         0.2029259
#> 
#> [[2]]
#> 17 x 17 sparse Matrix of class "dgCMatrix"
#>   [[ suppressing 17 column names ‘Che’, ‘Hyc’, ‘Hym’ ... ]]
#>                                                                          
#> Che 0.4606366 .         .         .         .         .         .        
#> Hyc .         0.4606366 .         .         .         .         .        
#> Hym .         .         0.4606366 .         .         .         .        
#> Hys .         .         .         0.4606366 .         .         .        
#> Psy .         .         .         .         0.4606366 .         .        
#> Aga .         .         .         .         .         0.4606366 .        
#> Glo .         .         .         .         .         .         0.4606366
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
#> Ath 0.4606366 .         .         .         .         .         .        
#> Cea .         0.4606366 .         .         .         .         .        
#> Ced .         .         0.4606366 .         .         .         .        
#> Set .         .         .         0.4606366 .         .         .        
#> All .         .         .         .         0.4606366 .         .        
#> Han .         .         .         .         .         0.4606366 .        
#> Hfo .         .         .         .         .         .         0.4606366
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
#> Hsp 0.4606366 .         .        
#> Hve .         0.4606366 .        
#> Sta .         .         0.4606366
#> 
#> [[3]]
#> 17 x 17 sparse Matrix of class "dgCMatrix"
#>   [[ suppressing 17 column names ‘Che’, ‘Hyc’, ‘Hym’ ... ]]
#>                                                                          
#> Che 0.5146845 .         .         .         .         .         .        
#> Hyc .         0.5146845 .         .         .         .         .        
#> Hym .         .         0.5146845 .         .         .         .        
#> Hys .         .         .         0.5146845 .         .         .        
#> Psy .         .         .         .         0.5146845 .         .        
#> Aga .         .         .         .         .         0.5146845 .        
#> Glo .         .         .         .         .         .         0.5146845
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
#> Ath 0.5146845 .         .         .         .         .         .        
#> Cea .         0.5146845 .         .         .         .         .        
#> Ced .         .         0.5146845 .         .         .         .        
#> Set .         .         .         0.5146845 .         .         .        
#> All .         .         .         .         0.5146845 .         .        
#> Han .         .         .         .         .         0.5146845 .        
#> Hfo .         .         .         .         .         .         0.5146845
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
#> Hsp 0.5146845 .         .        
#> Hve .         0.5146845 .        
#> Sta .         .         0.5146845
#> 
#> [[4]]
#> 17 x 17 sparse Matrix of class "dgCMatrix"
#>   [[ suppressing 17 column names ‘Che’, ‘Hyc’, ‘Hym’ ... ]]
#>                                                                          
#> Che 0.1205023 .         .         .         .         .         .        
#> Hyc .         0.1205023 .         .         .         .         .        
#> Hym .         .         0.1205023 .         .         .         .        
#> Hys .         .         .         0.1205023 .         .         .        
#> Psy .         .         .         .         0.1205023 .         .        
#> Aga .         .         .         .         .         0.1205023 .        
#> Glo .         .         .         .         .         .         0.1205023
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
#> Ath 0.1205023 .         .         .         .         .         .        
#> Cea .         0.1205023 .         .         .         .         .        
#> Ced .         .         0.1205023 .         .         .         .        
#> Set .         .         .         0.1205023 .         .         .        
#> All .         .         .         .         0.1205023 .         .        
#> Han .         .         .         .         .         0.1205023 .        
#> Hfo .         .         .         .         .         .         0.1205023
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
#> Hsp 0.1205023 .         .        
#> Hve .         0.1205023 .        
#> Sta .         .         0.1205023
#> 
#> [[5]]
#> 17 x 17 sparse Matrix of class "dgCMatrix"
#>   [[ suppressing 17 column names ‘Che’, ‘Hyc’, ‘Hym’ ... ]]
#>                                                                          
#> Che 0.2044653 .         .         .         .         .         .        
#> Hyc .         0.2044653 .         .         .         .         .        
#> Hym .         .         0.2044653 .         .         .         .        
#> Hys .         .         .         0.2044653 .         .         .        
#> Psy .         .         .         .         0.2044653 .         .        
#> Aga .         .         .         .         .         0.2044653 .        
#> Glo .         .         .         .         .         .         0.2044653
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
#> Ath 0.2044653 .         .         .         .         .         .        
#> Cea .         0.2044653 .         .         .         .         .        
#> Ced .         .         0.2044653 .         .         .         .        
#> Set .         .         .         0.2044653 .         .         .        
#> All .         .         .         .         0.2044653 .         .        
#> Han .         .         .         .         .         0.2044653 .        
#> Hfo .         .         .         .         .         .         0.2044653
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
#> Hsp 0.2044653 .         .        
#> Hve .         0.2044653 .        
#> Sta .         .         0.2044653
#> 
```
