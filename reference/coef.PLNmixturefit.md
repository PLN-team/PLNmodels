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
#> [1] 0.16326487 0.33950178 0.22136134 0.23505568 0.04081633
coef(myPLN, type = "means") ## mu
#>      Intercept Intercept.1 Intercept.2 Intercept.3 Intercept.4
#> Che  -5.655117 -18.8635653 -19.7346081  -5.7827330 -20.2929373
#> Hyc  -5.695170 -18.8635680 -19.7346082  -6.4772865  -8.4919834
#> Hym  -3.711443  -2.0544514  -3.6918095  -2.6554977  -6.2037760
#> Hys  -5.643442  -6.1072412 -19.7346082  -5.3678079 -20.2929373
#> Psy  -1.062597  -0.7096789  -0.2175837  -0.4571496  -0.2098309
#> Aga  -5.651854  -3.6294594  -3.5389315  -3.5173924  -7.3737322
#> Glo  -5.651854 -18.8610475 -19.7346082  -4.6769837  -6.5242122
#> Ath  -4.929951  -6.1037149  -7.0235698  -4.6752944  -7.8059512
#> Cea  -5.655117 -18.8635680 -19.7346082  -6.4717578  -6.8768082
#> Ced  -3.349581  -3.1991316  -4.7409351  -2.9867764  -5.6485840
#> Set  -3.176233  -4.6677559  -5.6070043  -2.8556893  -3.6126682
#> All  -5.662264  -3.8374742  -4.3444396  -4.6923717  -8.5427463
#> Han  -2.205099  -3.0474358  -4.9075551 -16.5461064  -4.6786144
#> Hfo  -3.646516  -6.7548518 -19.7346082  -5.1158643  -3.5992012
#> Hsp  -1.623182  -5.2912327  -5.0376854  -3.9689202  -2.4358002
#> Hve -16.723466  -6.3186608  -7.3478555  -5.0925425  -7.8059512
#> Sta  -2.364994  -2.3344186  -2.9517319  -2.7140729  -5.7671265
coef(myPLN, type = "covariance") ## Sigma
#> [[1]]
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
#> [[2]]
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
#> [[3]]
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
#> [[4]]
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
#> [[5]]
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
```
