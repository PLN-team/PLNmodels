# PLN RNG

Random generation for the PLN model with latent mean equal to mu, latent
covariance matrix equal to Sigma and average depths (sum of counts in a
sample) equal to depths

## Usage

``` r
rPLN(
  n = 10,
  mu = rep(0, ncol(Sigma)),
  Sigma = diag(1, 5, 5),
  depths = rep(10000, n)
)
```

## Arguments

- n:

  the sample size

- mu:

  vectors of means of the latent variable

- Sigma:

  covariance matrix of the latent variable

- depths:

  Numeric vector of target depths. The first is recycled if there are
  not `n` values

## Value

a n \* p count matrix, with row-sums close to depths, with an attribute
"offsets" corresponding to the true generated offsets (in log-scale).

## Details

The default value for mu and Sigma assume equal abundances and no
correlation between the different species.

## Examples

``` r
## 10 samples of 5 species with equal abundances, no covariance and target depths of 10,000
rPLN()
#>       Y1   Y2   Y3   Y4    Y5
#> S1  1700 1542 2535  548  3344
#> S2   372  132 6828 2038   386
#> S3  1610 2427 2919  111  6110
#> S4   116  218 1821  606  1096
#> S5  3766 1996  422  796   569
#> S6  4108 1253 1128 9545   605
#> S7   763  537 1101  409  2604
#> S8  1312  550  825  502 10900
#> S9  1974 1607 1915  654   634
#> S10  265 1229 2787 2616   808
#> attr(,"offsets")
#>           [,1]     [,2]     [,3]     [,4]     [,5]
#>  [1,] 7.100902 7.100902 7.100902 7.100902 7.100902
#>  [2,] 7.100902 7.100902 7.100902 7.100902 7.100902
#>  [3,] 7.100902 7.100902 7.100902 7.100902 7.100902
#>  [4,] 7.100902 7.100902 7.100902 7.100902 7.100902
#>  [5,] 7.100902 7.100902 7.100902 7.100902 7.100902
#>  [6,] 7.100902 7.100902 7.100902 7.100902 7.100902
#>  [7,] 7.100902 7.100902 7.100902 7.100902 7.100902
#>  [8,] 7.100902 7.100902 7.100902 7.100902 7.100902
#>  [9,] 7.100902 7.100902 7.100902 7.100902 7.100902
#> [10,] 7.100902 7.100902 7.100902 7.100902 7.100902
## 2 samples of 10 highly correlated species with target depths 1,000 and 100,000
## very different abundances
mu <- rep(c(1, -1), each = 5)
Sigma <- matrix(0.8, 10, 10); diag(Sigma) <- 1
rPLN(n=2, mu = mu, Sigma = Sigma, depths = c(1e3, 1e5))
#>      Y1   Y2   Y3   Y4   Y5  Y6  Y7   Y8  Y9 Y10
#> S1   75   50   41  104  130   5   7    9  12   6
#> S2 3144 5667 2960 6025 9945 854 970 2982 621 405
#> attr(,"offsets")
#>          [,1]     [,2]     [,3]     [,4]     [,5]     [,6]     [,7]     [,8]
#> [1,] 3.671389 3.671389 3.671389 3.671389 3.671389 3.671389 3.671389 3.671389
#> [2,] 8.276560 8.276560 8.276560 8.276560 8.276560 8.276560 8.276560 8.276560
#>          [,9]    [,10]
#> [1,] 3.671389 3.671389
#> [2,] 8.276560 8.276560
```
