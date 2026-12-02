# Calculate Variance-Covariance Matrix for a fitted [`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md) model object

Returns the variance-covariance matrix of the main parameters of a
fitted [`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md)
model object. The main parameters of the model correspond to \$\$B\$\$,
as returned by
[`coef.PLNfit()`](https://pln-team.github.io/PLNmodels/reference/coef.PLNfit.md).
The function can also be used to return the variance-covariance matrix
of the residuals. The latter matrix can also be accessed via
[`sigma.PLNfit()`](https://pln-team.github.io/PLNmodels/reference/sigma.PLNfit.md)

## Usage

``` r
# S3 method for class 'PLNfit'
vcov(object, type = c("main", "covariance"), ...)
```

## Arguments

- object:

  an R6 object with class
  [`PLNfit`](https://pln-team.github.io/PLNmodels/reference/PLNfit.md)

- type:

  type of parameter that should be extracted. Either "main" (default)
  for \$\$B\$\$ or "covariance" for \$\$\Sigma\$\$

- ...:

  additional parameters for S3 compatibility. Not used

## Value

A matrix of variance/covariance extracted from the PLNfit model. If
type="main" and \\B\\ is a matrix of size d \* p, the result is a
block-diagonal matrix with p (number of species) blocks of size d
(number of covariates). if type="main", it is a symmetric matrix of size
p. .

## See also

[`sigma.PLNfit()`](https://pln-team.github.io/PLNmodels/reference/sigma.PLNfit.md),
[`coef.PLNfit()`](https://pln-team.github.io/PLNmodels/reference/coef.PLNfit.md),
[`standard_error.PLNfit()`](https://pln-team.github.io/PLNmodels/reference/standard_error.md)

## Examples

``` r
data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
myPLN <- PLN(Abundance ~ 1 + offset(log(Offset)), data = trichoptera)
#> 
#>  Initialization...
#>  Adjusting a full covariance PLN model with nlopt optimizer
#>  Post-treatments...
#>  DONE!
vcov(myPLN, type = "covariance") ## Sigma
#>              Che          Hyc         Hym         Hys           Psy
#> Che  2.329448658  0.002711557  0.36729283  0.44498616 -1.991895e-02
#> Hyc  0.002711557  1.786164485  0.11854574  0.26832135 -1.422811e-01
#> Hym  0.367292828  0.118545745  1.24587455  0.86523793 -1.169880e-01
#> Hys  0.444986158  0.268321351  0.86523793  2.64703335 -1.441253e-01
#> Psy -0.019918953 -0.142281075 -0.11698797 -0.14412528  7.574167e-02
#> Aga  0.305879968 -0.114607986  0.51662470  0.43093073  2.168663e-04
#> Glo  0.089471915  0.164315905  0.20858626  0.33793001 -4.858705e-02
#> Ath  0.343170179  0.108153405  0.38791172  0.60447736 -4.655050e-02
#> Cea -0.013242300  0.008633214 -0.03214705 -0.02315817  6.987299e-05
#> Ced  0.333943895  0.220761908  0.50888643  0.67879551 -9.736560e-02
#> Set -0.061118691  0.457225761 -0.18932975  0.12928790 -9.122642e-02
#> All  0.273819000 -0.238378251  0.68390741  0.37614278 -5.378324e-03
#> Han -0.173037840  0.611924741  0.19870389  0.12300597 -2.907711e-01
#> Hfo -0.366035435  0.542364300 -0.41638192 -0.20602197 -1.475861e-01
#> Hsp -0.443099492  0.651008852 -0.36085573 -0.20745191 -1.924960e-01
#> Hve  0.298148885 -0.120061140  0.16893946  0.24749179  4.389525e-02
#> Sta  0.357794680  0.258460478  0.47792503  0.61278565 -1.214698e-01
#>               Aga          Glo          Ath           Cea          Ced
#> Che  0.3058799679  0.089471915  0.343170179 -1.324230e-02  0.333943895
#> Hyc -0.1146079855  0.164315905  0.108153405  8.633214e-03  0.220761908
#> Hym  0.5166246992  0.208586258  0.387911720 -3.214705e-02  0.508886433
#> Hys  0.4309307285  0.337930013  0.604477365 -2.315817e-02  0.678795511
#> Psy  0.0002168663 -0.048587049 -0.046550497  6.987299e-05 -0.097365604
#> Aga  1.0971577953 -0.060417031  0.201757368 -3.397819e-02  0.221115662
#> Glo -0.0604170306  1.116459967  0.221526691  3.080376e-03  0.224502149
#> Ath  0.2017573679  0.221526691  1.362285013 -9.169102e-03  0.441079489
#> Cea -0.0339781942  0.003080376 -0.009169102  7.834646e-02 -0.009815097
#> Ced  0.2211156622  0.224502149  0.441079489 -9.815097e-03  0.957537466
#> Set -0.3010556584  0.290122939  0.089913958  2.487570e-02  0.192030520
#> All  0.5904364116 -0.073616898  0.094518135 -3.879445e-02  0.083021170
#> Han -0.1753397432 -0.197948131 -0.206577957  7.921033e-03  0.052357331
#> Hfo -0.8257586807  0.299528084 -0.175385301  4.270760e-02 -0.143764839
#> Hsp -0.7896175094  0.246322929 -0.240000099  3.936591e-02 -0.129204897
#> Hve  0.1873225866  0.089784942  0.242858522 -1.037903e-02  0.206580944
#> Sta  0.4397937138  0.016233894  0.307594962 -1.941868e-02  0.434501556
#>             Set          All          Han        Hfo         Hsp         Hve
#> Che -0.06111869  0.273819000 -0.173037840 -0.3660354 -0.44309949  0.29814888
#> Hyc  0.45722576 -0.238378251  0.611924741  0.5423643  0.65100885 -0.12006114
#> Hym -0.18932975  0.683907414  0.198703888 -0.4163819 -0.36085573  0.16893946
#> Hys  0.12928790  0.376142782  0.123005967 -0.2060220 -0.20745191  0.24749179
#> Psy -0.09122642 -0.005378324 -0.290771137 -0.1475861 -0.19249598  0.04389525
#> Aga -0.30105566  0.590436412 -0.175339743 -0.8257587 -0.78961751  0.18732259
#> Glo  0.29012294 -0.073616898 -0.197948131  0.2995281  0.24632293  0.08978494
#> Ath  0.08991396  0.094518135 -0.206577957 -0.1753853 -0.24000010  0.24285852
#> Cea  0.02487570 -0.038794446  0.007921033  0.0427076  0.03936591 -0.01037903
#> Ced  0.19203052  0.083021170  0.052357331 -0.1437648 -0.12920490  0.20658094
#> Set  1.60284726 -0.684606852 -0.040652707  0.8315189  0.78433896 -0.04255513
#> All -0.68460685  1.800978049  0.023622827 -0.7557851 -0.66919806  0.14969072
#> Han -0.04065271  0.023622827  3.752869648  0.6446063  1.01500323 -0.59949661
#> Hfo  0.83151888 -0.755785104  0.644606344  2.8704608  1.69936937 -0.35116639
#> Hsp  0.78433896 -0.669198061  1.015003230  1.6993694  2.62294967 -0.49061940
#> Hve -0.04255513  0.149690722 -0.599496612 -0.3511664 -0.49061940  1.32620318
#> Sta  0.05535383  0.199957338  0.470218208 -0.2601888 -0.19882241  0.14543755
#>             Sta
#> Che  0.35779468
#> Hyc  0.25846048
#> Hym  0.47792503
#> Hys  0.61278565
#> Psy -0.12146984
#> Aga  0.43979371
#> Glo  0.01623389
#> Ath  0.30759496
#> Cea -0.01941868
#> Ced  0.43450156
#> Set  0.05535383
#> All  0.19995734
#> Han  0.47021821
#> Hfo -0.26018878
#> Hsp -0.19882241
#> Hve  0.14543755
#> Sta  1.03029398
```
