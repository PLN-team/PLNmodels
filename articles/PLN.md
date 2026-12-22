# Analyzing multivariate count data with the Poisson log-normal model

## Preliminaries

This vignette illustrates the use of the `PLN` function and the methods
accompanying the R6 class `PLNfit`.

From the statistical point of view, the function `PLN` adjusts a
multivariate Poisson lognormal model to a table of counts, possibly
after correcting for effects of offsets and covariates. `PLN` is the
building block for all the multivariate models found in the `PLNmodels`
package: having a basic understanding of both the mathematical
background and the associated set of `R` functions is a good place to
start.

### Requirements

The packages required for the analysis are **PLNmodels** plus some
others for data manipulation and representation:

``` r

library(PLNmodels)
library(ggplot2)
library(corrplot)
```

### Computing resources

[`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md) fits a
single model, sequentially. Several functions fit many independent
models and dispatch them with
[`parallel::mclapply`](https://rdrr.io/r/parallel/mclapply.html):
[`PLNPCA()`](https://pln-team.github.io/PLNmodels/reference/PLNPCA.md)
(one model per rank),
[`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md)
(one per number of clusters),
[`stability_selection()`](https://pln-team.github.io/PLNmodels/reference/stability_selection.md)
(one network path per subsample), and the jackknife and bootstrap
estimators of the variance (see
[`standard_error()`](https://pln-team.github.io/PLNmodels/reference/standard_error.md)).
Set the number of workers with the `mc.cores` option. `mclapply` relies
on forking: it is only effective on Unix-like systems, and ignored on
Windows.

The linear algebra goes through BLAS, which may be multithreaded
(OpenBLAS, MKL, Accelerate). At the sizes typical of count tables (tens
to a few hundreds of species), BLAS threads bring little, and they
compete with the workers of `mclapply`. We recommend a single BLAS
thread, set at the top of the script, for instance with the package
**RhpcBLASctl**:

``` r

RhpcBLASctl::blas_set_num_threads(1) # one thread for the linear algebra
options(mc.cores = 4)                # four workers for the independent fits
```

A benchmark is given in [the article on
optimization](https://pln-team.github.io/PLNmodels/articles/optimization.html#sec-parallel).

### Data set

We illustrate our point with the trichoptera data set, a full
description of which can be found in [the corresponding
vignette](https://pln-team.github.io/PLNmodels/articles/Trichoptera.md).
Data preparation is also detailed in [the specific
vignette](https://pln-team.github.io/PLNmodels/articles/Import_data.md).

``` r

data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
```

The `trichoptera` data frame stores a matrix of counts
(`trichoptera$Abundance`), a matrix of offsets (`trichoptera$Offset`)
and some vectors of covariates (`trichoptera$Wind`,
`trichoptera$Temperature`, etc.)

### Mathematical background

The multivariate Poisson lognormal model (in short PLN, see Aitchison
and Ho ([1989](#ref-AiH89))) relates some $`p`$-dimensional observation
vectors $`\mathbf{Y}_i`$ to some $`p`$-dimensional vectors of Gaussian
latent variables $`\mathbf{Z}_i`$ as follows

``` math
\begin{equation}
  \begin{array}{rcl}
  \text{latent space } &   \mathbf{Z}_i \sim \mathcal{N}({\boldsymbol\mu},\boldsymbol\Sigma), \\
  \text{observation space } &  Y_{ij} | Z_{ij} \quad \text{indep.} &   \mathbf{Y}_i | \mathbf{Z}_i\sim\mathcal{P}\left(\exp\{\mathbf{Z}_i\}\right).
  \end{array}
\end{equation}
```

The parameter $`{\boldsymbol\mu}`$ corresponds to the main effects and
the latent covariance matrix $`\boldsymbol\Sigma`$ describes the
underlying residual structure of dependence between the $`p`$ variables.
The following figure provides insights about the role played by the
different layers

![PLN: geometrical view](PLN_files/figure-html/geometricalInsight-1.png)

PLN: geometrical view

#### Covariates and offsets

This model generalizes naturally to a formulation closer to a
multivariate generalized linear model, where the main effect is due to a
linear combination of $`d`$ covariates $`\mathbf{x}_i`$ (including a
vector of intercepts). We also let the possibility to add some offsets
for the $`p`$ variables in in each sample, that is $`\mathbf{o}_i`$.
Hence, the previous model generalizes to

\$\$\begin{equation} \mathbf{Y}\_i \| \mathbf{Z}\_i \sim
\mathcal{P}\left(\exp\\\mathbf{Z}\_i\\\right), \qquad \mathbf{Z}\_i \sim
\mathcal{N}({\mathbf{o}\_i +
\mathbf{x}\_i^\top\mathbf{B}},\boldsymbol\Sigma), \\ \end{equation}\$\$
where $`\mathbf{B}`$ is a $`d\times p`$ matrix of regression parameters.
When all individuals $`i=1,\dots,n`$ are stacked together, the data
matrices available to feed the model are

- the $`n\times p`$ matrix of counts $`\mathbf{Y}`$
- the $`n\times d`$ matrix of design $`\mathbf{X}`$
- the $`n\times p`$ matrix of offsets $`\mathbf{O}`$

Inference in PLN then focuses on the regression parameters
$`\mathbf{B}`$ and on the covariance matrix $`\boldsymbol\Sigma`$.

#### Optimization by Variational inference

Technically speaking, we adopt in **PLNmodels** a variational strategy
to approximate the log-likelihood function and optimize the consecutive
variational surrogate of the log-likelihood with the package’s own
Newton-type optimizer, written in C++ (`backend = "builtin"`, the
default). The CCSA algorithm of Svanberg ([2002](#ref-Svan02))
implemented in the C++ library ([Johnson 2011](#ref-nlopt)), which we
link to the package, is also available (`PLN_param(backend = "nlopt")`).
Technical details can be found in the [article on
optimization](https://pln-team.github.io/PLNmodels/articles/optimization.html).

## Analysis of trichoptera data with a PLN model

The standard PLN model described above is adjusted with the function
`PLN`. We now review its usage on a the trichoptera data set.

### A PLN model with latent main effects

#### Adjusting a fit

In order to become familiar with the function `PLN` and its outputs, let
us first fit a simple PLN model with just an intercept for each species:

``` r

myPLN <- PLN(Abundance ~ 1, trichoptera)
```

    ## 
    ##  Initialization...
    ##  Adjusting a full covariance PLN model with builtin optimizer
    ##  Post-treatments...
    ##  DONE!

Note the use of the `formula` object to specify the model: the vector
$`\boldsymbol\mu`$ of main effects in the mathematical formulation (one
per column species) is specified in the call with the term `~ 1` in the
right-hand-side of the formula. `Abundance` is a variable in the data
frame `trichoptera` corresponding to a matrix of 17 columns and the
*response* in the model, occurring on the left-hand-side of the formula.

#### The `PLNfit` object

`myPLN` is an `R6` object with class `PLNfit`, which comes with a couple
of methods, as recalled when printing/showing such an object in the `R`
console:

``` r

myPLN
```

    ## A multivariate Poisson Lognormal fit with full covariance model.
    ## ==================================================================
    ##  nb_param    loglik       BIC       AIC       ICL
    ##       170 -1129.544 -1460.349 -1299.544 -2309.065
    ## ==================================================================
    ## * Useful fields
    ##     $model_par, $latent, $latent_pos, $var_par, $optim_par
    ##     $loglik, $BIC, $ICL, $loglik_vec, $nb_param, $criteria
    ## * Useful S3 methods
    ##     print(), coef(), sigma(), vcov(), fitted()
    ##     predict(), predict_cond(), standard_error()

See also
[`?PLNfit`](https://pln-team.github.io/PLNmodels/reference/PLNfit.md)
for more comprehensive information.

#### Field access

Accessing public fields of a `PLNfit` object can be done just like with
a traditional list, *e.g.*,

``` r

c(myPLN$loglik, myPLN$BIC, myPLN$ICL)
```

    ## [1] -1129.544 -1460.349 -2309.065

``` r

myPLN$criteria
```

    ##   nb_param    loglik       BIC       AIC       ICL
    ## 1      170 -1129.544 -1460.349 -1299.544 -2309.065

#### GLM-like interface

We provide a set of S3-methods for `PLNfit` that mimic the standard
(G)LM-like interface of `R::stats`, which we present now.

One can access the fitted value of the counts (`Abundance` –
$`\hat{\mathbf{Y}}`$) and check that the algorithm basically learned
correctly from the data[^1]:

``` r

data.frame(
  fitted   = as.vector(fitted(myPLN)),
  observed = as.vector(trichoptera$Abundance)
) %>% 
  ggplot(aes(x = observed, y = fitted)) + 
    geom_point(size = .5, alpha =.25 ) + 
    scale_x_log10() + 
    scale_y_log10() + 
    theme_bw() + annotation_logticks()
```

![fitted value vs. observation](PLN_files/figure-html/fitted-1.png)

fitted value vs. observation

The regression coefficients $`\mathbf{B}`$ are given by
[`coef()`](https://rdrr.io/r/stats/coef.html), and the residual
covariance matrix $`\boldsymbol\Sigma`$ by
[`sigma()`](https://rdrr.io/r/stats/sigma.html); their uncertainty is
the subject of [a section
below](#uncertainty-on-the-regression-coefficients).

The residual correlation matrix better displays as an image matrix:

``` r

myPLN %>% sigma() %>% cov2cor() %>% corrplot()
```

![](PLN_files/figure-html/plot%20covariance-1.png)

#### Observation weights

It is also possible to use observation weights like in standard (G)LMs:

``` r

myPLN_weighted <-
  PLN(
    Abundance ~ 1,
    data    = trichoptera,
    weights = runif(nrow(trichoptera)),
    control = PLN_param(trace = 0)
  )
data.frame(
  unweighted = as.vector(fitted(myPLN)),
  weighted   = as.vector(fitted(myPLN_weighted))
) %>%
  ggplot(aes(x = unweighted, y = weighted)) +
    geom_point(size = .5, alpha =.25 ) +
    scale_x_log10() +
    scale_y_log10() +
    theme_bw() + annotation_logticks()
```

![](PLN_files/figure-html/weighted-1.png)

#### Missing counts

Counts may be missing (`NA`), which happens, for instance, when some
measurements failed. They are assumed missing at random and left out of
the likelihood, while the latent vector of each sample stays complete:
the expected values of the missing counts then follow from the
covariance between species and from the observed counts of the sample.
Here, we hide a few counts of the most abundant species and compare
their expected values with the actual ones:

``` r

trichoptera_NA <- trichoptera
hidden <- cbind(1:10, match("Psy", colnames(trichoptera$Abundance)))
trichoptera_NA$Abundance[hidden] <- NA
myPLN_NA <- PLN(Abundance ~ 1, data = trichoptera_NA, control = PLN_param(trace = 0))
data.frame(
  observed = trichoptera$Abundance[hidden],
  expected = fitted(myPLN_NA)[hidden]
)
```

    ##    observed  expected
    ## 1        17 17.370671
    ## 2         8  3.121395
    ## 3        32  4.452623
    ## 4       176 27.663412
    ## 5        69 12.666970
    ## 6        14  3.955899
    ## 7         4  4.555795
    ## 8        29  6.514492
    ## 9         8  2.694317
    ## 10        2  2.081004

The log-likelihood and the criteria then only count the observed counts.
All the models of the package handle missing counts, except
[`PLNPCA()`](https://pln-team.github.io/PLNmodels/reference/PLNPCA.md),
with the backends `"builtin"` and `"nlopt"`.

### Accounting for covariates and offsets

For ecological count data, it is generally a good advice to include the
sampling effort via an offset term whenever available, otherwise samples
are not necessarily comparable:

``` r

myPLN_offsets <- 
  PLN(Abundance ~ 1 + offset(log(Offset)), 
      data = trichoptera, control = PLN_param(trace = 0))
```

Note that we use the function `offset` with a log-transform of the total
counts[^2] since it acts in the latent layer of the model. Obviously the
model with offsets is better since the log-likelihood is higher with the
same number of parameters[^3]:

``` r

rbind(
  myPLN$criteria,
  myPLN_offsets$criteria
) %>% knitr::kable()
```

| nb_param |    loglik |       BIC |       AIC |       ICL |
|---------:|----------:|----------:|----------:|----------:|
|      170 | -1129.544 | -1460.349 | -1299.544 | -2309.065 |
|      170 | -1051.668 | -1382.473 | -1221.668 | -2200.630 |

Let us try to correct for the wind effect in our model:

``` r

myPLN_wind <- PLN(Abundance ~ 1 + Wind + offset(log(Offset)), data = trichoptera)
```

    ## 
    ##  Initialization...
    ##  Adjusting a full covariance PLN model with builtin optimizer
    ##  Post-treatments...
    ##  DONE!

When we compare the models, the gain is clear in terms of
log-likelihood. However, the BIC chooses not to include this variable:

``` r

rbind(
  myPLN_offsets$criteria,
  myPLN_wind$criteria
) %>% knitr::kable()
```

| nb_param |    loglik |       BIC |       AIC |       ICL |
|---------:|----------:|----------:|----------:|----------:|
|      170 | -1051.668 | -1382.473 | -1221.668 | -2200.630 |
|      187 | -1027.787 | -1391.673 | -1214.787 | -2046.769 |

### Uncertainty on the regression coefficients

[`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md)
computes no variance of the estimated coefficients by default. A
variance estimator is computed the first time it is requested, by
[`standard_error()`](https://pln-team.github.io/PLNmodels/reference/standard_error.md),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`confint()`](https://rdrr.io/r/stats/confint.html) or the tests below,
then kept in the fit. Four estimators are available:

- `"sandwich"` (the default): the asymptotic variance of the variational
  estimator, an M-estimator ([Westling and McCormick
  2019](#ref-westling2019beyond); [Batardière et al.
  2024](#ref-PLNsandwich)). It is computed exactly, and is cheap with a
  diagonal or spherical covariance;
- `"jackknife"`: the model is refitted $`n`$ times, leaving out one
  sample each time, each fit starting from the full one;
- `"bootstrap"`: the model is refitted on resampled data (100 times by
  default, see `$compute_variance()`);
- `"variational"`: the inverse of the variational Fisher information. It
  severely underestimates the variance and is deprecated.

Let us compare the first two on the effect of the wind:

``` r

se_sandwich  <- standard_error(myPLN_wind)
se_jackknife <- standard_error(myPLN_wind, type = "jackknife")
data.frame(
  estimate  = coef(myPLN_wind)["Wind", ],
  sandwich  = se_sandwich["Wind", ],
  jackknife = se_jackknife["Wind", ],
  n_nonzero = colSums(trichoptera$Abundance > 0)
) %>% knitr::kable(digits = 3)
```

|     | estimate | sandwich | jackknife | n_nonzero |
|:----|---------:|---------:|----------:|----------:|
| Che |   -0.490 |    0.110 |     0.161 |         3 |
| Hyc |   -0.038 |    0.111 |     0.185 |         3 |
| Hym |   -0.228 |    0.069 |     0.074 |        43 |
| Hys |   -0.574 |    0.142 |     0.163 |         6 |
| Psy |    0.035 |    0.011 |     0.011 |        49 |
| Aga |   -0.024 |    0.076 |     0.083 |        25 |
| Glo |   -0.249 |    0.106 |     0.144 |         8 |
| Ath |   -0.300 |    0.120 |     0.167 |        11 |
| Cea |    0.043 |    0.173 |     0.296 |         4 |
| Ced |   -0.165 |    0.063 |     0.077 |        33 |
| Set |    0.037 |    0.076 |     0.084 |        20 |
| All |   -0.184 |    0.075 |     0.082 |        21 |
| Han |   -0.035 |    0.121 |     0.141 |        16 |
| Hfo |   -0.102 |    0.142 |     0.179 |        10 |
| Hsp |   -0.006 |    0.107 |     0.120 |        20 |
| Hve |   -0.231 |    0.096 |     0.138 |         7 |
| Sta |   -0.082 |    0.070 |     0.075 |        36 |

The sandwich relies on asymptotics in the number of samples $`n`$; when
the number of species $`p`$ is not small compared to $`n`$, as here
($`p = 17`$, $`n = 49`$), it underestimates the variance, and the
jackknife should be preferred. Species observed in a handful of samples
(`n_nonzero`) have unreliable standard errors whatever the estimator.

Wald confidence intervals are given by
[`confint()`](https://rdrr.io/r/stats/confint.html), with the estimator
of our choice:

``` r

confint(myPLN_wind, parm = c("Hym_Wind", "Ced_Wind"), estimator = "jackknife")
```

    ##               2.5 %      97.5 %
    ## Hym_Wind -0.3717213 -0.08344023
    ## Ced_Wind -0.3154347 -0.01415468

[`test_coefficients()`](https://pln-team.github.io/PLNmodels/reference/test_coefficients.md)
gives, for each coefficient, its Wald test, with p-values adjusted for
multiple testing (Benjamini-Hochberg by default).
[`test_covariates()`](https://pln-team.github.io/PLNmodels/reference/test_coefficients.md)
tests, for each covariate, that its effect is null for all species at
once, by combining the tests of the species (Simes’ procedure by
default); species observed in fewer than 10 samples are left out of this
test (argument `min_nonzero`):

``` r

tests <- test_coefficients(myPLN_wind, estimator = "jackknife")
head(tests[tests$covariate == "Wind", ])
```

    ##          species covariate    estimate  std.error  statistic n_nonzero
    ## Che_Wind     Che      Wind -0.49022321 0.16124845 -3.0401731         3
    ## Hyc_Wind     Hyc      Wind -0.03779914 0.18539936 -0.2038796         3
    ## Hym_Wind     Hym      Wind -0.22758077 0.07354244 -3.0945501        43
    ## Hys_Wind     Hys      Wind -0.57445164 0.16269428 -3.5308656         6
    ## Psy_Wind     Psy      Wind  0.03534450 0.01136119  3.1109852        49
    ## Aga_Wind     Aga      Wind -0.02414552 0.08251408 -0.2926230        25
    ##               p.value   p.adjusted
    ## Che_Wind 0.0023644224 0.0038281124
    ## Hyc_Wind 0.8384475967 0.8908505714
    ## Hym_Wind 0.0019711163 0.0033508978
    ## Hys_Wind 0.0004142021 0.0007823817
    ## Psy_Wind 0.0018646427 0.0033367290
    ## Aga_Wind 0.7698103075 0.8724516818

``` r

test_covariates(myPLN_wind, estimator = "jackknife")
```

    ##     covariate      p.value method n_species
    ## 1 (Intercept) 3.413599e-62  simes        11
    ## 2        Wind 1.084114e-02  simes        11

### Covariance models (full, diagonal, spherical)

It is possible to change a bit the parametrization used for modeling the
residual covariance matrix $`\boldsymbol\Sigma`$, and thus reduce the
total number of parameters used in the model. By default, the residual
covariance is fully parameterized (hence $`p \times (p+1)/2`$
parameters). However, we can chose to only model the variances of the
species and not the covariances, by means of a diagonal matrix
$`\boldsymbol\Sigma_D`$ with only $`p`$ parameters. In an extreme
situation, we may also chose a single variance parameter for the whole
matrix $`\boldsymbol\Sigma = \sigma \mathbf{I}_p`$. This can be tuned in
`PLN` with the `control` argument, a list controlling various aspects of
the underlying optimization process:

``` r

myPLN_spherical <-
  PLN(
    Abundance ~ 1 + offset(log(Offset)),
    data = trichoptera, control = PLN_param(covariance = "spherical", trace = 0)
  )
```

``` r

myPLN_diagonal <-
  PLN(
    Abundance ~ 1 + offset(log(Offset)),
    data = trichoptera, control = PLN_param(covariance = "diagonal", trace = 0)
  )
```

Note that, by default, the model chosen is `covariance = "full"`, so
that the two following calls are equivalents:

``` r

myPLN_default <-
  PLN(Abundance ~ 1, data = trichoptera, )
```

    ## 
    ##  Initialization...
    ##  Adjusting a full covariance PLN model with builtin optimizer
    ##  Post-treatments...
    ##  DONE!

``` r

myPLN_full <-
  PLN(Abundance ~ 1, data = trichoptera, control = PLN_param(covariance = "full"))
```

    ## 
    ##  Initialization...
    ##  Adjusting a full covariance PLN model with builtin optimizer
    ##  Post-treatments...
    ##  DONE!

Different covariance models can then be compared with the usual
criteria: it seems that the gain brought by passing from a diagonal
matrix to a fully parameterized covariance is not worth having so many
additional parameters:

``` r

rbind(
  myPLN_offsets$criteria,
  myPLN_diagonal$criteria,
  myPLN_spherical$criteria
) %>%
  as.data.frame(row.names = c("full", "diagonal", "spherical")) %>%
  knitr::kable()
```

|           | nb_param |    loglik |       BIC |       AIC |       ICL |
|:----------|---------:|----------:|----------:|----------:|----------:|
| full      |      170 | -1051.668 | -1382.473 | -1221.668 | -2200.630 |
| diagonal  |       34 | -1109.408 | -1175.569 | -1143.408 | -1968.451 |
| spherical |       18 | -1158.438 | -1193.465 | -1176.438 | -2154.689 |

A final model that we can try is the diagonal one with the wind as a
covariate, which gives a slight improvement.

``` r

myPLN_final <-
  PLN(
    Abundance ~ 1 + Wind + offset(log(Offset)),
    data    = trichoptera, control = PLN_param(covariance = "diagonal", trace = 0)
  )
rbind(
  myPLN_wind$criteria,
  myPLN_diagonal$criteria,
  myPLN_final$criteria
) %>% knitr::kable()
```

| nb_param |    loglik |       BIC |       AIC |       ICL |
|---------:|----------:|----------:|----------:|----------:|
|      187 | -1027.787 | -1391.673 | -1214.787 | -2046.769 |
|       34 | -1109.408 | -1175.569 | -1143.408 | -1968.451 |
|       51 | -1072.791 | -1172.033 | -1123.791 | -1582.574 |

## References

Aitchison, J., and C. H. Ho. 1989. “The Multivariate Poisson-Log Normal
Distribution.” *Biometrika* 76 (4): 643–53.

Batardière, B., J. Chiquet, and M. Mariadassou. 2024. “Evaluating
Parameter Uncertainty in the Poisson Lognormal Model with Corrected
Variational Estimators.” *arXiv Preprint arXiv:2411.08524*.

Johnson, Steven G. 2011. *The NLopt Nonlinear-Optimization Package*.
<https://nlopt.readthedocs.io/en/latest/>.

Svanberg, Krister. 2002. “A Class of Globally Convergent Optimization
Methods Based on Conservative Convex Separable Approximations.” *SIAM
Journal on Optimization* 12 (2): 555–73.

Westling, T., and T. H. McCormick. 2019. “Beyond Prediction: A Framework
for Inference with Variational Approximations in Mixture Models.”
*Journal of Computational and Graphical Statistics* 28 (4): 778–89.

[^1]: We use a log-log scale in our plot in order not to give an
    excessive importance to the higher counts in the fit

[^2]: Note that if the offset is not computed on the same scale as the
    count, you might need a different transformation than the log. To
    ensure that the offset are on the count-scale, you can use the
    `scale = "count"` argument in
    [`prepare_data()`](https://pln-team.github.io/PLNmodels/reference/prepare_data.md),
    see also the [corresponding
    vignette](https://pln-team.github.io/PLNmodels/articles/Import_data.md).

[^3]: In **PLNmodels** the R-squared is a pseudo-R-squared that can only
    be trusted between model where the same offsets term was used
