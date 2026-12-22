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
#>       Y1   Y2   Y3   Y4   Y5
#> S1   314 2656 3220 2829 2942
#> S2  4501  340 1090 1420  834
#> S3   162 1258 1249 1160 7643
#> S4  1146  799  341  218 3402
#> S5  1773  443 8082  443  269
#> S6   785 1904 1088 1111   82
#> S7  1692 1466 1033  343 1159
#> S8   270 1492 2468 1141  464
#> S9  1158 2152 1890 1748 2531
#> S10 1245  909  243  740 7232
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
#>      Y1   Y2   Y3   Y4   Y5   Y6  Y7  Y8  Y9 Y10
#> S1  133  100  109  141  200    8  12   9   8  16
#> S2 4348 8801 6296 2893 5246 1274 477 912 660 476
#> attr(,"offsets")
#>          [,1]     [,2]     [,3]     [,4]     [,5]     [,6]     [,7]     [,8]
#> [1,] 3.671389 3.671389 3.671389 3.671389 3.671389 3.671389 3.671389 3.671389
#> [2,] 8.276560 8.276560 8.276560 8.276560 8.276560 8.276560 8.276560 8.276560
#>          [,9]    [,10]
#> [1,] 3.671389 3.671389
#> [2,] 8.276560 8.276560
```
