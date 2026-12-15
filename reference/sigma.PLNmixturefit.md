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
#> Che 0.4802205 .         .         .         .         .         .        
#> Hyc .         0.4802205 .         .         .         .         .        
#> Hym .         .         0.4802205 .         .         .         .        
#> Hys .         .         .         0.4802205 .         .         .        
#> Psy .         .         .         .         0.4802205 .         .        
#> Aga .         .         .         .         .         0.4802205 .        
#> Glo .         .         .         .         .         .         0.4802205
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
#> Ath 0.4802205 .         .         .         .         .         .        
#> Cea .         0.4802205 .         .         .         .         .        
#> Ced .         .         0.4802205 .         .         .         .        
#> Set .         .         .         0.4802205 .         .         .        
#> All .         .         .         .         0.4802205 .         .        
#> Han .         .         .         .         .         0.4802205 .        
#> Hfo .         .         .         .         .         .         0.4802205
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
#> Hsp 0.4802205 .         .        
#> Hve .         0.4802205 .        
#> Sta .         .         0.4802205
#> 
#> [[2]]
#> 17 x 17 sparse Matrix of class "dgCMatrix"
#>   [[ suppressing 17 column names ‘Che’, ‘Hyc’, ‘Hym’ ... ]]
#>                                                                          
#> Che 0.2044909 .         .         .         .         .         .        
#> Hyc .         0.2044909 .         .         .         .         .        
#> Hym .         .         0.2044909 .         .         .         .        
#> Hys .         .         .         0.2044909 .         .         .        
#> Psy .         .         .         .         0.2044909 .         .        
#> Aga .         .         .         .         .         0.2044909 .        
#> Glo .         .         .         .         .         .         0.2044909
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
#> Ath 0.2044909 .         .         .         .         .         .        
#> Cea .         0.2044909 .         .         .         .         .        
#> Ced .         .         0.2044909 .         .         .         .        
#> Set .         .         .         0.2044909 .         .         .        
#> All .         .         .         .         0.2044909 .         .        
#> Han .         .         .         .         .         0.2044909 .        
#> Hfo .         .         .         .         .         .         0.2044909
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
#> Hsp 0.2044909 .         .        
#> Hve .         0.2044909 .        
#> Sta .         .         0.2044909
#> 
#> [[3]]
#> 17 x 17 sparse Matrix of class "dgCMatrix"
#>   [[ suppressing 17 column names ‘Che’, ‘Hyc’, ‘Hym’ ... ]]
#>                                                                          
#> Che 0.4683601 .         .         .         .         .         .        
#> Hyc .         0.4683601 .         .         .         .         .        
#> Hym .         .         0.4683601 .         .         .         .        
#> Hys .         .         .         0.4683601 .         .         .        
#> Psy .         .         .         .         0.4683601 .         .        
#> Aga .         .         .         .         .         0.4683601 .        
#> Glo .         .         .         .         .         .         0.4683601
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
#> Ath 0.4683601 .         .         .         .         .         .        
#> Cea .         0.4683601 .         .         .         .         .        
#> Ced .         .         0.4683601 .         .         .         .        
#> Set .         .         .         0.4683601 .         .         .        
#> All .         .         .         .         0.4683601 .         .        
#> Han .         .         .         .         .         0.4683601 .        
#> Hfo .         .         .         .         .         .         0.4683601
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
#> Hsp 0.4683601 .         .        
#> Hve .         0.4683601 .        
#> Sta .         .         0.4683601
#> 
#> [[4]]
#> 17 x 17 sparse Matrix of class "dgCMatrix"
#>   [[ suppressing 17 column names ‘Che’, ‘Hyc’, ‘Hym’ ... ]]
#>                                                                          
#> Che 0.2029952 .         .         .         .         .         .        
#> Hyc .         0.2029952 .         .         .         .         .        
#> Hym .         .         0.2029952 .         .         .         .        
#> Hys .         .         .         0.2029952 .         .         .        
#> Psy .         .         .         .         0.2029952 .         .        
#> Aga .         .         .         .         .         0.2029952 .        
#> Glo .         .         .         .         .         .         0.2029952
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
#> Ath 0.2029952 .         .         .         .         .         .        
#> Cea .         0.2029952 .         .         .         .         .        
#> Ced .         .         0.2029952 .         .         .         .        
#> Set .         .         .         0.2029952 .         .         .        
#> All .         .         .         .         0.2029952 .         .        
#> Han .         .         .         .         .         0.2029952 .        
#> Hfo .         .         .         .         .         .         0.2029952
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
#> Hsp 0.2029952 .         .        
#> Hve .         0.2029952 .        
#> Sta .         .         0.2029952
#> 
#> [[5]]
#> 17 x 17 sparse Matrix of class "dgCMatrix"
#>   [[ suppressing 17 column names ‘Che’, ‘Hyc’, ‘Hym’ ... ]]
#>                                                                      
#> Che 0.05056865 .          .          .          .          .         
#> Hyc .          0.05056865 .          .          .          .         
#> Hym .          .          0.05056865 .          .          .         
#> Hys .          .          .          0.05056865 .          .         
#> Psy .          .          .          .          0.05056865 .         
#> Aga .          .          .          .          .          0.05056865
#> Glo .          .          .          .          .          .         
#> Ath .          .          .          .          .          .         
#> Cea .          .          .          .          .          .         
#> Ced .          .          .          .          .          .         
#> Set .          .          .          .          .          .         
#> All .          .          .          .          .          .         
#> Han .          .          .          .          .          .         
#> Hfo .          .          .          .          .          .         
#> Hsp .          .          .          .          .          .         
#> Hve .          .          .          .          .          .         
#> Sta .          .          .          .          .          .         
#>                                                                      
#> Che .          .          .          .          .          .         
#> Hyc .          .          .          .          .          .         
#> Hym .          .          .          .          .          .         
#> Hys .          .          .          .          .          .         
#> Psy .          .          .          .          .          .         
#> Aga .          .          .          .          .          .         
#> Glo 0.05056865 .          .          .          .          .         
#> Ath .          0.05056865 .          .          .          .         
#> Cea .          .          0.05056865 .          .          .         
#> Ced .          .          .          0.05056865 .          .         
#> Set .          .          .          .          0.05056865 .         
#> All .          .          .          .          .          0.05056865
#> Han .          .          .          .          .          .         
#> Hfo .          .          .          .          .          .         
#> Hsp .          .          .          .          .          .         
#> Hve .          .          .          .          .          .         
#> Sta .          .          .          .          .          .         
#>                                                           
#> Che .          .          .          .          .         
#> Hyc .          .          .          .          .         
#> Hym .          .          .          .          .         
#> Hys .          .          .          .          .         
#> Psy .          .          .          .          .         
#> Aga .          .          .          .          .         
#> Glo .          .          .          .          .         
#> Ath .          .          .          .          .         
#> Cea .          .          .          .          .         
#> Ced .          .          .          .          .         
#> Set .          .          .          .          .         
#> All .          .          .          .          .         
#> Han 0.05056865 .          .          .          .         
#> Hfo .          0.05056865 .          .          .         
#> Hsp .          .          0.05056865 .          .         
#> Hve .          .          .          0.05056865 .         
#> Sta .          .          .          .          0.05056865
#> 
```
