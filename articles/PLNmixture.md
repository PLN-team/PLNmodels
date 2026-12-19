# Clustering of multivariate count data with PLN-mixture

## Preliminaries

This vignette illustrates the standard use of the `PLNmixture` function
and the methods accompanying the R6 Classes `PLNmixturefamily` and
`PLNmixturefit`.

### Requirements

The packages required for the analysis are **PLNmodels** plus some
others for data manipulation and representation:

``` r

library(PLNmodels)
library(factoextra)
```

The main function `PLNmixture` relies on
[`parallel::mclapply`](https://rdrr.io/r/parallel/mclapply.html) to
perform parallel computing: set the number of workers with the
`mc.cores` option (forking-based, so only effective on Unix-like
systems; ignored on Windows), and keep the linear algebra (BLAS) on a
single thread, so that its threads do not compete with the workers (see
[the article on
optimization](https://pln-team.github.io/PLNmodels/articles/optimization.html#sec-parallel)
for a benchmark):

``` r

RhpcBLASctl::blas_set_num_threads(1)
options(mc.cores = 2)
```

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

PLN-mixture for multivariate count data is a variant of the Poisson
Lognormal model of Aitchison and Ho ([1989](#ref-AiH89)) (see [the PLN
vignette](https://pln-team.github.io/PLNmodels/articles/PLN.md) as a
reminder) which can be viewed as a PLN model with an additional mixture
layer in the model: the latent observations found in the first layer are
assumed to be drawn from a mixture of $`K`$ multivariate Gaussian
components. Each component $`k`$ has a prior probability
$`p(i \in k) = \pi_k`$ such that $`\sum_k \pi_k = 1`$. We denote by
$`C_i\in \{1,\dots,K\}`$ the multinomial variable
$`\mathcal{M}(1,\boldsymbol{\pi} = (\pi_1,\dots,\pi_K))`$ describing the
component to which observation $`i`$ belongs to. Introducing this
additional layer, our PLN mixture model is as follows

``` math
\begin{array}{rcl}
\text{layer 2 (clustering)} & \mathbf{C}\_i \sim \mathcal{M}(1,\boldsymbol{\pi}) \\
\text{layer 1 (Gaussian)} & \mathbf{Z}\_i | \, \mathbf{C}\_i = k
\sim \mathcal{N}({\boldsymbol\mu}^{(k)},
{\boldsymbol\Sigma}^{(k)}), \\ 
\text{observation space } & Y_{ij} \| Z_{ij} \quad \text{indep.} & \mathbf{Y}_i |
\mathbf{Z}_i\sim\mathcal{P}\left(\exp\{\mathbf{Z}_i\}\right).
\end{array}
```

#### Covariates and offsets

Just like PLN, PLN-mixture generalizes to a formulation where the main
effect is due to a linear combination of $`d`$ covariates
$`\mathbf{x}_i`$ and to a vector $`\mathbf{o}_i`$ of $`p`$ offsets in
sample $`i`$ in each mixture component. The latent layer then reads

``` math
\mathbf{Z}_i | \mathbf{C}_i = k \, \sim
\mathcal{N}({\mathbf{o}_i +
\mathbf{x}_i^{\top}{\mathbf{B}} + \boldsymbol\mu}^{(k)},{\boldsymbol\Sigma}^{(k)}),
```

where $`{\mathbf{B}}`$ is a $`d\times p`$ matrix of regression
parameters common to all the mixture components.

#### Parametrization of the covariance of the mixture models

When using parametric mixture models like Gaussian mixture models, it is
generally not recommended to have covariances matrices
$`{\boldsymbol\Sigma}^{(k)}`$ with no special restriction, especially
when dealing with a large number of variables. Indeed, the total number
of parameters to estimate in such unrestricted model can become
prohibitive.

To reduce the computational burden and avoid over-fitting the data, the
covariance matrices can be constrained in two ways: by their form
(spherical, diagonal or full), and by what the components have in common
(nothing, a matrix shared by all of them, or a matrix shared up to a
scale factor). The `covariance` argument of
[`PLNmixture_param()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture_param.md)
accepts the following models, with the number of parameters of the $`K`$
covariance matrices:

| `covariance` | $`\Sigma_k`$ | parameters | `mclust` |
|----|----|----|----|
| `"spherical"` | $`\sigma_k^2 I`$ | $`K`$ | `VII` |
| `"diagonal"` | $`\mathrm{diag}(d_k)`$ | $`K p`$ | `VVI` |
| `"full"` | $`\Sigma_k`$ | $`K p (p + 1) / 2`$ | `VVV` |
| `"spherical_shared"` | $`\sigma^2 I`$ | $`1`$ | `EII` |
| `"diagonal_shared"` | $`\mathrm{diag}(d)`$ | $`p`$ | `EEI` |
| `"full_shared"` | $`\Sigma`$ | $`p (p + 1) / 2`$ | `EEE` |
| `"diagonal_proportional"` (default) | $`\lambda_k \, \mathrm{diag}(d)`$ | $`p + K - 1`$ | `VEI` |
| `"full_proportional"` | $`\lambda_k \Sigma`$ | $`p (p + 1) / 2 + K - 1`$ | `VEE` |

The `mclust` column gives the corresponding Gaussian mixture models of
the `mclust` `R` package ([Fraley and Raftery 1999](#ref-fraley1999)).
The diagonal structures assume that, given the group membership of a
site, all variable abundances are independent: all observed covariations
are then caused by the group structure. The spherical structures further
assume that all species have the same variability.

The default, `"diagonal_proportional"`, gives each species its own
variance, common to the components up to a scale factor $`\lambda_k`$
per component. It includes the spherical model of earlier versions
($`d`$ proportional to $`(1, \dots, 1)`$). Species often have latent
variances of very different orders of magnitude: a spherical covariance
then splits the samples into spurious clusters, while a diagonal
covariance per component, at the cost of $`2p`$ parameters per cluster,
tends to select too few clusters. Constrained forms of the covariance
matrices also enable PLN-mixture to provide a clustering even when the
number of sites $`n`$ remains of the same order, or smaller, than the
number of species $`p`$. A full shared covariance matrix can absorb the
differences between the group means when $`p`$ is large, and then favors
a single cluster: keep it for a small number of species.

Covariance structures can be compared with the BIC, as the number of
clusters (see below).

A species absent from all the samples of a cluster has no finite group
mean there: without constraint, its mean drifts towards $`-\infty`$
along the iterations. The group means are therefore shrunk towards a
common mean $`\xi`$ (estimated) by a ridge penalty,
$`-\frac{\kappa}{2} \sum_k (\mu_k - \xi)^\top \Sigma_k^{-1} (\mu_k - \xi)`$.
The weight $`\kappa = 0.01`$ (default, `config_optim = list(ridge = )`
in
[`PLNmixture_param()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture_param.md))
leaves the other means virtually unchanged. The species concerned are
listed by `$absent_species`.

#### Optimization by Variational inference

Just like with all models fitted in PLNmodels, we adopt a variational
strategy to approximate the log-likelihood function and optimize the
consecutive variational surrogate of the log-likelihood. In this case,
it is not too difficult to show that PLN-mixture can be obtained by
optimizing a collection of weighted standard PLN models. When the
covariance matrices are tied across the components (shared or
proportional), the components are fitted at fixed covariance, and the
tied matrices are updated in closed form at each iteration of the EM
algorithm of the mixture, from the residual covariances of the
components weighted by the posterior probabilities.

## Analysis of trichoptera data with a PLN-mixture model

In the package, the PLN-mixture model is adjusted with the function
`PLNmixture`, which we review in this section. This function adjusts the
model for a series of value of $`k`$ and provides a collection of
objects `PLNmixturefit` stored in an object with class
`PLNmixturefamily`.

The class `PLNmixturefit` contains a collection of components
constituting the mixture, each of whom inherits from the class `PLNfit`,
so we strongly recommend the reader to be comfortable with `PLN` and
`PLNfit` before using `PLNmixture` (see [the PLN
vignette](https://pln-team.github.io/PLNmodels/articles/PLN.md)).

### A mixture model with a latent main effects for the Trichoptera data set

#### Adjusting a collection of fits

We fit a collection of models with 1 to 4 clusters as follows. By
default, the collection is fitted from two starts, then smoothed along
the number of clusters by splitting and merging components; for each
number of clusters, the model with the best bound is kept (see
[`?PLNmixture_param`](https://pln-team.github.io/PLNmodels/reference/PLNmixture_param.md)):

``` r

mixture_models <- PLNmixture(
  Abundance ~ 1 + offset(log(Offset)),
  data  = trichoptera,
  clusters = 1:4
)
```

    ## 
    ##  Initialization...
    ## 
    ##  Adjusting 4 PLN mixture models (2 starts) 
    ##  number of cluster = 1   number of cluster = 2   number of cluster = 3   number of cluster = 4   number of cluster = 1   number of cluster = 2   number of cluster = 3   number of cluster = 4 
    ## 
    ##  Smoothing PLN mixture models.
    ##    Going backward +++                                                                                                       Going forward +++                                                                                                       Going backward +                                                                                                       Going forward                                                                                                        Going backward +++                                                                                                       Going forward +++                                                                                                       Going backward +                                                                                                       Going forward                                                                                                     
    ##  Post-treatments
    ##  DONE!

Note the use of the `formula` object to specify the model, similar to
the one used in the function `PLN`.

#### Structure of `PLNmixturefamily`

The `mixture_models` variable is an `R6` object with class
`PLNmixturefamily`, which comes with a couple of methods. The most basic
is the `show/print` method, which outputs a brief summary of the
estimation process:

``` r

mixture_models
```

    ## --------------------------------------------------------
    ## COLLECTION OF 4 POISSON LOGNORMAL MODELS
    ## --------------------------------------------------------
    ##  Task: Mixture Model 
    ## ========================================================
    ##  - Number of clusters considered: from 1 to 4 
    ##  - Best model (regarding BIC): cluster = 2 
    ##  - Best model (regarding ICL): cluster = 2

One can also easily access the successive values of the criteria in the
collection

``` r

mixture_models$criteria %>% knitr::kable()
```

| param | nb_param |     loglik |       BIC |       ICL |
|------:|---------:|-----------:|----------:|----------:|
|     1 |       34 | -1109.6981 | -1175.859 | -1175.859 |
|     2 |       53 | -1057.3984 | -1160.532 | -1160.532 |
|     3 |       72 | -1021.1079 | -1161.213 | -1161.982 |
|     4 |       91 |  -999.2296 | -1176.307 | -1180.274 |

A quick diagnostic of the optimization process is available via the
`convergence` field:

``` r

mixture_models$convergence  %>% knitr::kable()
```

|       | param | nb_param | objective | convergence  | outer_iterations |
|:------|------:|:---------|:----------|:-------------|:-----------------|
| out   |     1 | 34       | 1109.698  | 1.02651e-06  | 199              |
| elt   |     2 | 53       | 1058.081  | 9.876114e-07 | 109              |
| elt.1 |     3 | 72       | 1022.898  | 9.97458e-07  | 135              |
| elt.2 |     4 | 91       | 1001.628  | 9.985833e-07 | 158              |

A visual representation of the optimization can be obtained be
representing the objective function

``` r

mixture_models$plot_objective()
```

![](PLNmixture_files/figure-html/objective-1.png)

Comprehensive information about `PLNmixturefamily` is available via
[`?PLNmixturefamily`](https://pln-team.github.io/PLNmodels/reference/PLNmixturefamily.md).

#### Model selection

The `plot` method of `PLNmixturefamily` displays evolution of the
criteria mentioned above, and is a good starting point for model
selection:

``` r

plot(mixture_models)
```

![](PLNmixture_files/figure-html/plot%20nocov-1.png)

Note that we use the original definition of the BIC/ICL criterion
($`\texttt{loglik} - \frac{1}{2}\texttt{pen}`$), which is on the same
scale as the log-likelihood. A [popular
alternative](https://en.wikipedia.org/wiki/Bayesian_information_criterion)
consists in using $`-2\texttt{loglik} + \texttt{pen}`$ instead. You can
do so by specifying `reverse = TRUE`:

``` r

plot(mixture_models, reverse = TRUE)
```

![](PLNmixture_files/figure-html/plot%20nocov-reverse-1.png)

From those plots, we can see that the best model in terms of BIC is
obtained for a number of clusters of 2. We may extract the corresponding
model with the method
[`getBestModel()`](https://pln-team.github.io/PLNmodels/reference/getBestModel.md).
A model with a specific number of clusters can also be extracted with
the
[`getModel()`](https://pln-team.github.io/PLNmodels/reference/getModel.md)
method:

``` r

myMix_BIC <- getBestModel(mixture_models, "BIC")
myMix_2   <- getModel(mixture_models, 2)
```

The structure of the covariance matrices can be chosen in the same way,
by the best BIC of each collection:

``` r

structures <- c("spherical", "diagonal_shared", "diagonal_proportional")
sapply(structures, function(covariance) {
  models <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = trichoptera, clusters = 1:4,
                       control = PLNmixture_param(covariance = covariance, trace = 0))
  c(BIC = max(models$criteria$BIC), clusters = models$clusters[which.max(models$criteria$BIC)])
}) %>% knitr::kable(digits = 1)
```

|          | spherical | diagonal_shared | diagonal_proportional |
|:---------|----------:|----------------:|----------------------:|
| BIC      |   -1176.2 |           -1161 |               -1160.5 |
| clusters |       2.0 |               2 |                   2.0 |

#### Structure of `PLNmixturefit`

Object `myMix_BIC` is an `R6Class` object with class `PLNmixturefit`
which in turns has a couple of methods. A good place to start is the
`show/print` method:

``` r

myMix_BIC
```

    ## Poisson Lognormal mixture model with 2 components and proportional diagonal covariances.
    ## * Useful fields
    ##     $posteriorProb, $memberships, $mixtureParam, $group_means
    ##     $model_par, $latent, $latent_pos, $optim_par
    ##     $loglik, $BIC, $ICL, $loglik_vec, $nb_param, $criteria
    ##     $component[[i]] (a PLNfit with associated methods and fields)
    ## * Useful S3 methods
    ##     print(), coef(), sigma(), fitted(), predict() 
    ## * 2 species absent from at least one cluster, where their group means are set by the ridge penalty: see $absent_species

#### Specific fields

The user can easily access several fields of the `PLNmixturefit` object
using active binding or `S3` methods:

- the vector of group memberships:

``` r

myMix_BIC$memberships
```

    ##  [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 1 1 1 1 1 1 1
    ## [39] 1 1 1 1 1 1 1 1 1 1 1

- the group proportions:

``` r

myMix_BIC$mixtureParam
```

    ## [1] 0.95918367 0.04081633

- the posterior probabilities (often close to the boundaries
  $`\{0,1\}`$):

``` r

myMix_BIC$posteriorProb %>% head() %>% knitr::kable(digits = 3)
```

|     |     |
|----:|----:|
|   1 |   0 |
|   1 |   0 |
|   1 |   0 |
|   1 |   0 |
|   1 |   0 |
|   1 |   0 |

- a list of $`K`$$`p \times p`$ covariance matrices
  $`\hat{\boldsymbol{\Sigma}}`$ (here diagonal, common to the components
  up to a scale factor):

``` r

sigma(myMix_BIC) %>% purrr::map(as.matrix) %>% purrr::map(diag)
```

    ## [[1]]
    ##        Che        Hyc        Hym        Hys        Psy        Aga        Glo 
    ## 1.16571435 0.86379467 0.73657593 1.13684863 0.06986683 0.30786912 0.98792713 
    ##        Ath        Cea        Ced        Set        All        Han        Hfo 
    ## 0.94044612 0.67762796 0.70471002 1.77754265 0.86419705 4.57696639 2.30372392 
    ##        Hsp        Hve        Sta 
    ## 3.50678694 0.90579628 0.48955344 
    ## 
    ## [[2]]
    ##         Che         Hyc         Hym         Hys         Psy         Aga 
    ## 0.152373276 0.112908641 0.096279579 0.148600170 0.009132459 0.040242300 
    ##         Glo         Ath         Cea         Ced         Set         All 
    ## 0.129134288 0.122927933 0.088574351 0.092114311 0.232346798 0.112961237 
    ##         Han         Hfo         Hsp         Hve         Sta 
    ## 0.598266088 0.301125195 0.458380404 0.118398770 0.063990687

- the regression coefficient matrix and other model of parameters
  (results not shown here, redundant with other fields)

``` r

coef(myMix_BIC, 'main')       # equivalent to myMix_BIC$model_par$Theta
coef(myMix_BIC, 'mixture')    # equivalent to myMix_BIC$model_par$Pi, myMix_BIC$mixtureParam
coef(myMix_BIC, 'means')      # equivalent to myMix_BIC$model_par$Mu, myMix_BIC$group_means
coef(myMix_BIC, 'covariance') # equivalent to myMix_BIC$model_par$Sigma, sigma(myMix_BIC)
```

- the $`p \times K`$ matrix of group means $`\mathbf{M}`$

``` r

myMix_BIC$group_means %>% head() %>% knitr::kable(digits = 2)
```

|     | Intercept | Intercept.1 |
|:----|----------:|------------:|
| Che |     -7.45 |      -11.89 |
| Hyc |     -7.77 |       -8.46 |
| Hym |     -2.79 |       -6.08 |
| Hys |     -6.62 |      -11.73 |
| Psy |     -0.53 |       -0.21 |
| Aga |     -3.66 |       -7.30 |

In turn, each component of a `PLNmixturefit` is a `PLNfit` object (see
the corresponding
[vignette](https://pln-team.github.io/PLNmodels/articles/PLN.md))

``` r

myMix_BIC$components[[1]]
```

    ## A multivariate Poisson Lognormal fit with fixed covariance model.
    ## ==================================================================
    ##  nb_param   loglik      BIC      AIC      ICL
    ##        17 -957.192 -990.272 -974.192 -1887.64
    ## ==================================================================
    ## * Useful fields
    ##     $model_par, $latent, $latent_pos, $var_par, $optim_par
    ##     $loglik, $BIC, $ICL, $loglik_vec, $nb_param, $criteria
    ## * Useful S3 methods
    ##     print(), coef(), sigma(), vcov(), fitted()
    ##     predict(), predict_cond(), standard_error()

The `PLNmixturefit` class also benefits from two important methods:
`plot` and `predict`.

#### `plot` method

We can visualize the clustered latent position by performing a PCA on
the latent layer:

``` r

plot(myMix_BIC, "pca")
```

![](PLNmixture_files/figure-html/plot%20clustering-1.png)

We can also plot the data matrix with samples reordered by clusters to
check whether it exhibits strong pattern or not. The limits between
clusters are highlighted by grey lines.

``` r

plot(myMix_BIC, "matrix")
```

![](PLNmixture_files/figure-html/plot%20reordered%20data-1.png)

#### `predict` method

For PLNmixture, the goal of `predict` is to predict the membership based
on observed newly *species counts*.

By default, the `predict` use the argument `type = "posterior"` to
output the matrix of posterior probabilities $`\hat{\pi}_k`$

``` r

predicted.class <- predict(myMix_BIC, newdata = trichoptera)
## equivalent to 
## predicted.class <- predict(myMIX_BIC, newdata = trichoptera,  type = "posterior")
predicted.class %>% head() %>% knitr::kable(digits = 2)
```

|     |     |
|----:|----:|
|   1 |   0 |
|   1 |   0 |
|   1 |   0 |
|   1 |   0 |
|   1 |   0 |
|   1 |   0 |

Setting `type = "response"`, we can predict the most likely cluster
$`\hat{k} = \arg\max_{k = 1\dots K} \{ \hat{\pi_k}\}`$ instead:

``` r

predicted.class <- predict(myMix_BIC, newdata = trichoptera, 
                           prior = myMix_BIC$posteriorProb,  type = "response")
predicted.class
```

    ##  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 
    ##  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1 
    ## 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 43 44 45 46 47 48 49 
    ##  1  1  1  2  2  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  1 
    ## Levels: 1 2

We can assess that the predictions are quite similar to the real group
(*this is not a proper validation of the method as we used data set for
both model fitting and prediction and are thus at risk of overfitting*).

Finally, we can get the coordinates of the new data on the same graph at
the original ones with `type = "position"`. This is done by averaging
the latent positions $`\hat{\mathbf{Z}}_i + \boldsymbol{\mu}_k`$ (found
when the sample is assumed to come from group $`k`$) and weighting them
with the $`\hat{\pi}_k`$. Some samples, have compositions that put them
very far from their group mean.

``` r

predicted.position <- predict(myMix_BIC, newdata = trichoptera, 
                              prior = myMix_BIC$posteriorProb, type = "position")
prcomp(predicted.position) %>% 
  factoextra::fviz_pca_ind(col.ind = predicted.class)
```

![](PLNmixture_files/figure-html/predicted_position-1.png)

When you are done, do not forget to get back to the default (sequential)
behavior.

``` r

options(mc.cores = 1)
```

## References

Aitchison, J., and C. H. Ho. 1989. “The Multivariate Poisson-Log Normal
Distribution.” *Biometrika* 76 (4): 643–53.

Fraley, Chris, and Adrian E. Raftery. 1999. “MCLUST: Software for
Model-Based Cluster Analysis.” *Journal of Classification* 16 (2):
297–306. <https://doi.org/10.1007/s003579900058>.
