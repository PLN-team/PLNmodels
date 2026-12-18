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
#>       Y1    Y2   Y3   Y4   Y5
#> S1  9499   595  991 1260 5193
#> S2   394  2738  274  964  307
#> S3   476 10986 1786  909 1666
#> S4   662   629 5194  169 1403
#> S5  2624   762  735  873  337
#> S6  2305   568 3215  710 1900
#> S7  6881  2107  395 1634 1975
#> S8  2864   145 6068  862 1770
#> S9  1873   594 1055 2029 2493
#> S10  430   830  560  386 1593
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
#>       Y1   Y2   Y3   Y4    Y5   Y6  Y7  Y8   Y9 Y10
#> S1   348  211  498  410   286   65  27  17   40  34
#> S2 12018 6509 5731 7125 12720 1358 678 899 1182 806
#> attr(,"offsets")
#>          [,1]     [,2]     [,3]     [,4]     [,5]     [,6]     [,7]     [,8]
#> [1,] 3.671389 3.671389 3.671389 3.671389 3.671389 3.671389 3.671389 3.671389
#> [2,] 8.276560 8.276560 8.276560 8.276560 8.276560 8.276560 8.276560 8.276560
#>          [,9]    [,10]
#> [1,] 3.671389 3.671389
#> [2,] 8.276560 8.276560
```
