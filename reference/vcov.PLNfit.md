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
vcov(
  object,
  type = c("main", "covariance"),
  estimator = NULL,
  compute = TRUE,
  ...
)
```

## Arguments

- object:

  an R6 object with class
  [`PLNfit`](https://pln-team.github.io/PLNmodels/reference/PLNfit.md)

- type:

  type of parameter that should be extracted. Either "main" (default)
  for \$\$B\$\$ or "covariance" for \$\$\Sigma\$\$

- estimator:

  estimator of the variance of B: `"sandwich"`, `"jackknife"`,
  `"bootstrap"` or `"variational"` (see
  [`standard_error()`](https://pln-team.github.io/PLNmodels/reference/standard_error.md)).
  It is computed now if it was not yet (see
  `PLNfit$compute_variance()`). By default, the first one already
  computed in this order, else the sandwich.

- compute:

  if `FALSE`, an estimator not computed yet gives an error instead of
  being computed.

- ...:

  additional parameters for S3 compatibility. Not used

## Value

A matrix of variance/covariance extracted from the PLNfit model. If
type="main" and \\B\\ is a matrix of size d \* p, the result is a matrix
of size dp indexed by vec(B) (species varying slowest), block-diagonal
for the jackknife and the bootstrap. If type="covariance", it is a
symmetric matrix of size p.

## See also

[`sigma.PLNfit()`](https://pln-team.github.io/PLNmodels/reference/sigma.PLNfit.md),
[`coef.PLNfit()`](https://pln-team.github.io/PLNmodels/reference/coef.PLNfit.md),
[`standard_error.PLNfit()`](https://pln-team.github.io/PLNmodels/reference/standard_error.md),
[`confint.PLNfit()`](https://pln-team.github.io/PLNmodels/reference/confint.PLNfit.md)

## Examples

``` r
data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
myPLN <- PLN(Abundance ~ 1 + offset(log(Offset)), data = trichoptera)
#> 
#>  Initialization...
#>  Adjusting a full covariance PLN model with builtin optimizer
#>  Post-treatments...
#>  DONE!
vcov(myPLN, type = "covariance") ## Sigma
#>              Che          Hyc         Hym         Hys           Psy
#> Che  2.528090244 -0.012995011  0.36337000  0.44676029 -0.0170601044
#> Hyc -0.012995011  1.915458092  0.10469054  0.26211101 -0.1454548889
#> Hym  0.363370002  0.104690545  1.24652095  0.86500244 -0.1169263214
#> Hys  0.446760290  0.262111011  0.86500244  2.65843099 -0.1442841022
#> Psy -0.017060104 -0.145454889 -0.11692632 -0.14428410  0.0757387199
#> Aga  0.309917818 -0.129712728  0.51650706  0.43037172  0.0001408517
#> Glo  0.089148054  0.167341083  0.20810788  0.33843104 -0.0483806687
#> Ath  0.353746692  0.103930877  0.38621222  0.60544382 -0.0462151975
#> Cea -0.007426543  0.003859661 -0.01666465 -0.01286772  0.0003444589
#> Ced  0.338550664  0.218388505  0.50821453  0.67930185 -0.0972191898
#> Set -0.063984165  0.479911816 -0.18931562  0.13058703 -0.0912013516
#> All  0.275080391 -0.264714052  0.68413167  0.37458198 -0.0049714219
#> Han -0.191922092  0.631197798  0.19857132  0.12289461 -0.2908879551
#> Hfo -0.379749415  0.571740989 -0.41649424 -0.20505618 -0.1473311446
#> Hsp -0.464827810  0.683849082 -0.36121500 -0.20681942 -0.1924849795
#> Hve  0.314158901 -0.132440544  0.16475361  0.24487003  0.0454309024
#> Sta  0.362942161  0.256835148  0.47728136  0.61280337 -0.1214866922
#>               Aga          Glo          Ath           Cea          Ced
#> Che  0.3099178184  0.089148054  0.353746692 -0.0074265426  0.338550664
#> Hyc -0.1297127277  0.167341083  0.103930877  0.0038596612  0.218388505
#> Hym  0.5165070632  0.208107885  0.386212224 -0.0166646514  0.508214531
#> Hys  0.4303717249  0.338431037  0.605443816 -0.0128677218  0.679301852
#> Psy  0.0001408517 -0.048380669 -0.046215197  0.0003444589 -0.097219190
#> Aga  1.0972361780 -0.060347003  0.200935856 -0.0168977438  0.221360394
#> Glo -0.0603470032  1.115985155  0.221930696  0.0010063886  0.223992778
#> Ath  0.2009358559  0.221930696  1.370447563 -0.0054935179  0.441372504
#> Cea -0.0168977438  0.001006389 -0.005493518  0.0323944316 -0.006211333
#> Ced  0.2213603945  0.223992778  0.441372504 -0.0062113328  0.957890280
#> Set -0.3006439841  0.289979691  0.090701906  0.0112847377  0.191900040
#> All  0.5906146590 -0.074304086  0.092570465 -0.0187116601  0.082448910
#> Han -0.1747784177 -0.199247167 -0.209172049  0.0030177818  0.052021238
#> Hfo -0.8252855683  0.299118247 -0.175331258  0.0206808597 -0.144737561
#> Hsp -0.7898661382  0.246050022 -0.240978137  0.0191238251 -0.130154459
#> Hve  0.1860668469  0.089806126  0.244329501 -0.0053636284  0.205656026
#> Sta  0.4398371822  0.015728614  0.307050629 -0.0107819856  0.434461985
#>             Set          All          Han         Hfo         Hsp          Hve
#> Che -0.06398417  0.275080391 -0.191922092 -0.37974941 -0.46482781  0.314158901
#> Hyc  0.47991182 -0.264714052  0.631197798  0.57174099  0.68384908 -0.132440544
#> Hym -0.18931562  0.684131673  0.198571324 -0.41649424 -0.36121500  0.164753606
#> Hys  0.13058703  0.374581982  0.122894608 -0.20505618 -0.20681942  0.244870027
#> Psy -0.09120135 -0.004971422 -0.290887955 -0.14733114 -0.19248498  0.045430902
#> Aga -0.30064398  0.590614659 -0.174778418 -0.82528557 -0.78986614  0.186066847
#> Glo  0.28997969 -0.074304086 -0.199247167  0.29911825  0.24605002  0.089806126
#> Ath  0.09070191  0.092570465 -0.209172049 -0.17533126 -0.24097814  0.244329501
#> Cea  0.01128474 -0.018711660  0.003017782  0.02068086  0.01912383 -0.005363628
#> Ced  0.19190004  0.082448910  0.052021238 -0.14473756 -0.13015446  0.205656026
#> Set  1.60082124 -0.686263260 -0.040649347  0.83076231  0.78476916 -0.042861189
#> All -0.68626326  1.804778395  0.022050280 -0.75722042 -0.67208494  0.148287812
#> Han -0.04064935  0.022050280  3.756143320  0.64318714  1.01495215 -0.609515820
#> Hfo  0.83076231 -0.757220424  0.643187136  2.86951884  1.69995702 -0.353329696
#> Hsp  0.78476916 -0.672084941  1.014952152  1.69995702  2.62692945 -0.495773572
#> Hve -0.04286119  0.148287812 -0.609515820 -0.35332970 -0.49577357  1.346554214
#> Sta  0.05557970  0.199099646  0.471135430 -0.26077354 -0.19941423  0.143003977
#>             Sta
#> Che  0.36294216
#> Hyc  0.25683515
#> Hym  0.47728136
#> Hys  0.61280337
#> Psy -0.12148669
#> Aga  0.43983718
#> Glo  0.01572861
#> Ath  0.30705063
#> Cea -0.01078199
#> Ced  0.43446199
#> Set  0.05557970
#> All  0.19909965
#> Han  0.47113543
#> Hfo -0.26077354
#> Hsp -0.19941423
#> Hve  0.14300398
#> Sta  1.03107846
```
