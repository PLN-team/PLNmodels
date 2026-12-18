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
sigma(myPLN) ## Sigma
#> [[1]]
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
#> [[2]]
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
```
