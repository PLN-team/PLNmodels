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
#> Che  2.528102814 -0.012964120  0.36330929  0.44673413 -0.0170623254
#> Hyc -0.012964120  1.915481081  0.10467664  0.26210300 -0.1454571605
#> Hym  0.363309292  0.104676638  1.24654086  0.86505303 -0.1169259605
#> Hys  0.446734129  0.262103004  0.86505303  2.65843300 -0.1442852682
#> Psy -0.017062325 -0.145457160 -0.11692596 -0.14428527  0.0757388569
#> Aga  0.309863217 -0.129720505  0.51655865  0.43043531  0.0001377745
#> Glo  0.089155069  0.167345917  0.20810957  0.33843256 -0.0483820732
#> Ath  0.353727827  0.103945316  0.38619982  0.60544333 -0.0462168408
#> Cea -0.008212725  0.003935453 -0.01832985 -0.01432787  0.0004687366
#> Ced  0.338530993  0.218397296  0.50820590  0.67930120 -0.0972197071
#> Set -0.063919240  0.479928378 -0.18933491  0.13056348 -0.0912040557
#> All  0.275008258 -0.264728428  0.68421189  0.37467558 -0.0049741275
#> Han -0.191905978  0.631217640  0.19853671  0.12287290 -0.2908893491
#> Hfo -0.379639206  0.571763023 -0.41650590 -0.20507323 -0.1473354463
#> Hsp -0.464724719  0.683863962 -0.36121553 -0.20682983 -0.1924884952
#> Hve  0.314137990 -0.132438893  0.16476651  0.24488384  0.0454293695
#> Sta  0.362924348  0.256836856  0.47728754  0.61282498 -0.1214861844
#>               Aga           Glo          Ath           Cea          Ced
#> Che  0.3098632174  0.0891550685  0.353727827 -0.0082127249  0.338530993
#> Hyc -0.1297205050  0.1673459173  0.103945316  0.0039354532  0.218397296
#> Hym  0.5165586506  0.2081095666  0.386199820 -0.0183298487  0.508205902
#> Hys  0.4304353082  0.3384325639  0.605443331 -0.0143278720  0.679301202
#> Psy  0.0001377745 -0.0483820732 -0.046216841  0.0004687366 -0.097219707
#> Aga  1.0971999918 -0.0603409678  0.200928585 -0.0183361573  0.221363951
#> Glo -0.0603409678  1.1159937454  0.221937572  0.0009404136  0.223995550
#> Ath  0.2009285847  0.2219375718  1.370455399 -0.0061664970  0.441369220
#> Cea -0.0183361573  0.0009404136 -0.006166497  0.0343587849 -0.007036513
#> Ced  0.2213639512  0.2239955503  0.441369220 -0.0070365131  0.957885785
#> Set -0.3006623752  0.2899854377  0.090727728  0.0120159226  0.191913661
#> All  0.5906804213 -0.0742939733  0.092563121 -0.0202543117  0.082455025
#> Han -0.1747953815 -0.1992497800 -0.209169416  0.0029508255  0.052022386
#> Hfo -0.8252882543  0.2991288708 -0.175283791  0.0222353747 -0.144699668
#> Hsp -0.7898573187  0.2460594484 -0.240935567  0.0205310886 -0.130124477
#> Hve  0.1860799494  0.0898066774  0.244323552 -0.0058373428  0.205650816
#> Sta  0.4398415581  0.0157313629  0.307050478 -0.0119487550  0.434459255
#>             Set          All          Han         Hfo         Hsp          Hve
#> Che -0.06391924  0.275008258 -0.191905978 -0.37963921 -0.46472472  0.314137990
#> Hyc  0.47992838 -0.264728428  0.631217640  0.57176302  0.68386396 -0.132438893
#> Hym -0.18933491  0.684211892  0.198536715 -0.41650590 -0.36121553  0.164766507
#> Hys  0.13056348  0.374675578  0.122872904 -0.20507323 -0.20682983  0.244883841
#> Psy -0.09120406 -0.004974128 -0.290889349 -0.14733545 -0.19248850  0.045429369
#> Aga -0.30066238  0.590680421 -0.174795381 -0.82528825 -0.78985732  0.186079949
#> Glo  0.28998544 -0.074293973 -0.199249780  0.29912887  0.24605945  0.089806677
#> Ath  0.09072773  0.092563121 -0.209169416 -0.17528379 -0.24093557  0.244323552
#> Cea  0.01201592 -0.020254312  0.002950825  0.02223537  0.02053109 -0.005837343
#> Ced  0.19191366  0.082455025  0.052022386 -0.14469967 -0.13012448  0.205650816
#> Set  1.60082720 -0.686284729 -0.040624357  0.83078234  0.78477522 -0.042862169
#> All -0.68628473  1.804805485  0.022005362 -0.75726426 -0.67210570  0.148306163
#> Han -0.04062436  0.022005362  3.756202072  0.64322591  1.01498360 -0.609513948
#> Hfo  0.83078234 -0.757264256  0.643225907  2.86943896  1.69993042 -0.353323184
#> Hsp  0.78477522 -0.672105701  1.014983595  1.69993042  2.62687608 -0.495763657
#> Hve -0.04286217  0.148306163 -0.609513948 -0.35332318 -0.49576366  1.346523615
#> Sta  0.05558407  0.199122007  0.471128941 -0.26075355 -0.19939946  0.143008269
#>             Sta
#> Che  0.36292435
#> Hyc  0.25683686
#> Hym  0.47728754
#> Hys  0.61282498
#> Psy -0.12148618
#> Aga  0.43984156
#> Glo  0.01573136
#> Ath  0.30705048
#> Cea -0.01194875
#> Ced  0.43445926
#> Set  0.05558407
#> All  0.19912201
#> Han  0.47112894
#> Hfo -0.26075355
#> Hsp -0.19939946
#> Hve  0.14300827
#> Sta  1.03105825
```
