# Extract variance-covariance of residuals 'Sigma'

Extract the variance-covariance matrix of the residuals, usually noted
\$\$\Sigma\$\$ in PLN models. This captures the correlation between the
species in the latent space. or PLNmixture, it is a weighted mean of the
variance-covariance matrices of each component.

## Usage

``` r
# S3 method for class 'PLNmixturefit'
sigma(object, ...)
```

## Arguments

- object:

  an R6 object with class
  [`PLNmixturefit`](https://pln-team.github.io/PLNmodels/reference/PLNmixturefit.md)

- ...:

  additional parameters for S3 compatibility. Not used

## Value

A semi definite positive matrix of size p, assuming there are p species
in the model.

## See also

[`coef.PLNmixturefit()`](https://pln-team.github.io/PLNmodels/reference/coef.PLNmixturefit.md)
for other ways to access \$\$\Sigma\$\$.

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
sigma(myPLN) ## Sigma
#> [[1]]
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
#> [[2]]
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
#> [[3]]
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
#> [[4]]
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
#> [[5]]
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
```
