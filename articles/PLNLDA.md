# Supervized classification of multivariate count table with the Poisson discriminant Analysis

## Preliminaries

This vignette illustrates the standard use of the `PLNLDA` function and
the methods accompanying the R6 Classes `PLNLDA` and `PLNLDAfit`.

### Requirements

The packages required for the analysis are **PLNmodels** plus some
others for data manipulation and representation:

``` r

library(PLNmodels)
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
`trichoptera$Temperature`, etc.) In the following, we’re particularly
interested in the `trichoptera$Group` **discrete** covariate which
corresponds to disjoint time spans during which the catching took place.
The correspondence between group label and time spans is:

| Label | Number.of.Consecutive.Nights |  Date   |
|:-----:|:----------------------------:|:-------:|
|   1   |              12              | June 59 |
|   2   |              5               | June 59 |
|   3   |              5               | June 59 |
|   4   |              4               | June 59 |
|   5   |              4               | July 59 |
|   6   |              1               | June 59 |
|   7   |              3               | June 60 |
|   8   |              4               | June 60 |
|   9   |              5               | June 60 |
|  10   |              4               | June 60 |
|  11   |              1               | June 60 |
|  12   |              1               | July 60 |

### Mathematical background

In the vein of Fisher ([1936](#ref-Fi36)) and Rao ([1948](#ref-Rao48)),
we introduce a multi-class LDA model for multivariate count data which
is a variant of the Poisson Lognormal model of Aitchison and Ho
([1989](#ref-AiH89)) (see [the PLN
vignette](https://pln-team.github.io/PLNmodels/articles/PLN.md) as a
reminder). Indeed, it can viewed as a PLN model with a discrete group
structure in the latent Gaussian space.

This PLN-LDA model can be written in a hierarchical framework where a
sample of $`p`$-dimensional observation vectors $`\mathbf{Y}_i`$ is
related to some $`p`$-dimensional vectors of latent variables
$`\mathbf{Z}_i`$ and a discrete structure with $`K`$ groups in the
following way:
``` math
\begin{equation} 
  \begin{array}{rcl}
    \text{group structure }   & \mathbf{\mu}_i = \mu_{g_i} & g_i \in \{1, \dots, K\}  \\
    \text{latent space }   & \mathbf{Z}_i \quad \text{indep.} & \mathbf{Z}_i \sim \mathcal{N}({\boldsymbol\mu}_i, \boldsymbol{\Sigma})  & \\
    \text{observation space } & Y_{ij} | Z_{ij} \quad \text{indep.} & Y_{ij} | Z_{ij} \sim \mathcal{P}\left(\exp\{Z_{ij}\}\right)
  \end{array}
\end{equation}
```
where $`g_i`$ denotes the group sample $`i`$ belongs to.

The different parameters $`{\boldsymbol\mu}_k \in\mathbb{R}^p`$
corresponds to the group-specific main effects and the variance matrix
$`\boldsymbol{\Sigma}`$ is shared among groups. An equivalent way of
writing this model is the following:
``` math
\begin{equation} 
  \begin{array}{rcl}
  \text{latent space } &   \mathbf{Z}_i \sim \mathcal{N}({\boldsymbol\mu}_i,\boldsymbol\Sigma) & \boldsymbol{\mu}_i = \mathbf{g}_i^\top \mathbf{M} \\
  \text{observation space } &  Y_{ij} | Z_{ij} \quad \text{indep.} & Y_{ij} | Z_{ij} \sim \mathcal{P}\left(\exp\{Z_{ij}\}\right),
  \end{array}
\end{equation}
```
where, with a slight abuse of notation, $`\mathbf{g}_i`$ is a
group-indicator vector of length $`K`$
($`g_{ik} = 1 \Leftrightarrow g_i = k`$) and
$`\mathbf{M} = [\boldsymbol{\mu}_1^\top, \dots, \boldsymbol{\mu}_K^\top]^\top`$
is a $`K \times p`$ matrix collecting the group-specific main effects.

#### Covariates and offsets

Just like PLN, PLN-LDA generalizes to a formulation close to a
multivariate generalized linear model where the main effect is due to a
linear combination of the discrete group structure, $`d`$ covariates
$`\mathbf{x}_i`$ and a vector $`\mathbf{o}_i`$ of $`p`$ offsets in
sample $`i`$. The latent layer then reads
``` math
\begin{equation} 
  \mathbf{Z}_i \sim \mathcal{N}({\mathbf{o}_i + \mathbf{g}_i^\top \mathbf{M} + \mathbf{x}_i^\top\mathbf{B}},\boldsymbol\Sigma)
\end{equation}
```
where $`\mathbf{B}`$ is a $`d\times p`$ matrix of regression parameters.

#### Prediction

Given:

- a new observation $`\mathbf{Y}`$ with associated offset $`\mathbf{o}`$
  and covariates $`\mathbf{x}`$
- a model with estimated parameters $`\hat{\boldsymbol{\Sigma}}`$,
  $`\hat{\mathbf{B}}`$, $`\hat{\mathbf{M}}`$ and group counts
  $`(n_1, \dots, n_K)`$

We can predict the observation’s group using Bayes rule as follows: for
$`k \in {1, \dots, K}`$, compute
``` math
\begin{equation}
\begin{aligned}
f_k(\mathbf{Y}) & = p(\mathbf{Y} | \mathbf{g} = k, \mathbf{o}, \mathbf{x}, \hat{\mathbf{B}}, \hat{\boldsymbol{\Sigma}}) \\
                & = \boldsymbol{\Phi}_{PLN}(\mathbf{Y}; \mathbf{o} + \boldsymbol{\mu}_k + \mathbf{x}^\top \hat{\mathbf{B}}, \hat{\boldsymbol{\Sigma}}) \\
p_k             & = \frac{n_k}{\sum_{k' = 1}^K n_{k'}}    
\end{aligned}
\end{equation}
```
where
$`\boldsymbol{\Phi}_{PLN}(\bullet; \boldsymbol{\mu}, \boldsymbol{\Sigma})`$
is the density function of a PLN distribution with parameters
$`(\boldsymbol{\mu}, \boldsymbol{\Sigma})`$. $`f_k(\mathbf{Y})`$ and
$`p_k`$ are respectively plug-in estimates of (i) the probability of
observing counts $`\mathbf{Y}`$ in a sample from group $`k`$ and (ii)
the probability that a sample originates from group $`k`$.

The posterior probability $`\hat{\pi}_k(\mathbf{Y})`$ that observation
$`\mathbf{Y}`$ belongs to group $`k`$ and most likely group
$`\hat{k}(\mathbf{Y})`$ can thus be defined as
``` math
\begin{equation}
\begin{aligned}
\hat{\pi}_k(\mathbf{Y}) & = \frac{p_k f_k(\mathbf{Y})}{\sum_{k' = 1}^K p_{k'} f_{k'}(\mathbf{Y})} \\
\hat{k}(\mathbf{Y})     & = \underset{k \in \{1, \dots, K\}}{\arg\max} \hat{\pi}_k(\mathbf{Y})
\end{aligned}
\end{equation}
```

#### Optimization by Variational inference

Classification and prediction are the main objectives in (PLN-)LDA. To
reach this goal, we first need to estimate the model parameters.
Inference in PLN-LDA focuses on the group-specific main effects
$`\mathbf{M}`$, the regression parameters $`\mathbf{B}`$ and the
covariance matrix $`\boldsymbol\Sigma`$. Technically speaking, we can
treat $`\mathbf{g}_i`$ as a discrete covariate and estimate
$`[\mathbf{M}, \mathbf{B}]`$ using the same strategy as for the standard
**PLN** model. Briefly, we adopt a variational strategy to approximate
the log-likelihood function and optimize the consecutive variational
surrogate of the log-likelihood with a gradient-ascent-based approach.
To this end, we rely on the CCSA algorithm of Svanberg
([2002](#ref-Svan02)) implemented in the C++ library ([Johnson
2011](#ref-nlopt)), which we link to the package.

## Analysis of trichoptera data with a PLN-LDA model

In the package, the PLN-LDA model is adjusted with the function
`PLNLDA`, which we review in this section. This function adjusts the
model and stores it in a object of class `PLNLDAfit` which inherits from
the class `PLNfit`, so we strongly recommend the reader to be somehow
comfortable with `PLN` and `PLNfit` before using `PLNLDA` (see [the PLN
vignette](https://pln-team.github.io/PLNmodels/articles/PLN.md)).

### A model with main effects and no covariates

We start by adjusting the above model to the Trichoptera data set. We
use `Group`, the catching time spans, as a discrete structure and use
log as an offset to capture differences in sampling luck.

The model can be fitted with the function `PLNLDA` as follows:

``` r

myLDA_nocov <- PLNLDA(Abundance ~ 0 + offset(log(Offset)),
                      grouping = Group, 
                      data = trichoptera)
```

    ## 
    ##  Performing discriminant Analysis...
    ##  DONE!

Note that `PLNLDA` uses the standard `formula` interface, like every
other model in the **PLNmodels** package.

#### Structure of `PLNLDAfit`

The `myLDA_nocov` variable is an `R6` object with class `PLNLDAfit`,
which comes with a couple of methods. The most basic is the `show/print`
method, which sends a brief summary of the estimation process and
available methods:

``` r

myLDA_nocov
```

    ## Linear Discriminant Analysis for Poisson Lognormal distribution
    ## ==================================================================
    ##  nb_param   loglik       BIC       AIC      ICL
    ##       357 -800.855 -1495.545 -1157.855 -556.218
    ## ==================================================================
    ## * Useful fields
    ##     $model_par, $latent, $latent_pos, $var_par, $optim_par
    ##     $loglik, $BIC, $ICL, $loglik_vec, $nb_param, $criteria
    ## * Useful S3 methods
    ##     print(), coef(), sigma(), vcov(), fitted()
    ##     predict(), predict_cond(), standard_error()
    ## * Additional fields for LDA
    ##     $percent_var, $corr_map, $scores, $group_means
    ## * Additional S3 methods for LDA
    ##     plot.PLNLDAfit(), predict.PLNLDAfit()

Comprehensive information about `PLNLDAfit` is available via
[`?PLNLDAfit`](https://pln-team.github.io/PLNmodels/reference/PLNLDAfit.md).

#### Specific fields

The user can easily access several fields of the `PLNLDAfit` object
using `S3` methods, the most interesting ones are

- the $`p \times p`$ covariance matrix $`\hat{\boldsymbol{\Sigma}}`$:

``` r

sigma(myLDA_nocov) %>% corrplot::corrplot(is.corr = FALSE)
```

![](PLNLDA_files/figure-html/vcov-1.png)

- the regression coefficient matrix $`\hat{\mathbf{B}}`$ (in this case
  `NULL` as there are no covariates)

``` r

coef(myLDA_nocov)
```

    ## NULL

- the $`p \times K`$ matrix of group means $`\mathbf{M}`$

``` r

myLDA_nocov$group_means %>% head() %>% knitr::kable(digits = 2)
```

| grouping1 | grouping2 | grouping3 | grouping4 | grouping5 | grouping6 | grouping7 | grouping8 | grouping9 | grouping10 | grouping11 | grouping12 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| -9.50 | -6.82 | -10.01 | -9.06 | -11.88 | -13.99 | -11.18 | -10.04 | -9.89 | -5.60 | -3.44 | -10.44 |
| -9.03 | -10.66 | -5.64 | -8.61 | -7.42 | -13.54 | -10.73 | -9.59 | -9.44 | -9.72 | -8.98 | -4.46 |
| -2.38 | -3.96 | -2.36 | -2.92 | -6.53 | -5.55 | -2.69 | -2.03 | -2.70 | -2.65 | -11.47 | -3.85 |
| -10.70 | -12.33 | -5.67 | -4.50 | -13.08 | -15.17 | -12.36 | -5.49 | -5.56 | -4.91 | -10.61 | -11.63 |
| -0.28 | -0.26 | -0.62 | -1.09 | -0.60 | -0.11 | -0.66 | -0.80 | -0.39 | -0.45 | -0.61 | -1.16 |
| -3.99 | -3.32 | -2.93 | -4.47 | -6.72 | -8.00 | -2.84 | -3.06 | -5.54 | -3.99 | -7.69 | -8.71 |

The `PLNLDAfit` class also benefits from two important methods: `plot`
and `predict`.

#### `plot` method

The `plot` methods provides easy to interpret graphics which reveals
here that the groups are well separated:

``` r

plot(myLDA_nocov)
```

![](PLNLDA_files/figure-html/plot_model-1.png)

By default, `plot` shows the first 3 axis of the LDA when there are 4 or
more groups and uses special representations for the edge cases of 3 or
less groups.

`ggplot2`-savvy users who want to make their own representations can
extracts the $`n \times (K-1)`$ matrix of sample scores from the
`PLNLDAfit` object …

``` r

myLDA_nocov$scores %>% head %>% knitr::kable(digits = 2)
```

| LD1 | LD2 | LD3 | LD4 | LD5 | LD6 | LD7 | LD8 | LD9 | LD10 | LD11 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 243256.6 | -411407.5 | -28222.37 | 36574.82 | 2133.22 | 926.12 | 35.12 | 213.17 | -116.95 | -30.12 | 10.08 |
| 247511.9 | -410343.9 | -28219.76 | 37075.19 | 2033.27 | 939.81 | 49.08 | 212.17 | -119.78 | -28.64 | 10.08 |
| 285344.6 | -400792.4 | -28183.28 | 41367.90 | 1178.99 | 1108.40 | 190.91 | 223.45 | -155.16 | -23.86 | 8.72 |
| 328507.8 | -389867.7 | -28130.04 | 46249.28 | 216.16 | 1308.84 | 359.60 | 244.41 | -195.16 | -21.13 | 6.96 |
| 303746.9 | -396121.0 | -28156.49 | 43447.40 | 774.81 | 1196.70 | 266.25 | 234.95 | -172.34 | -23.44 | 7.82 |
| 272010.5 | -404148.1 | -28190.95 | 39852.28 | 1484.46 | 1052.03 | 143.77 | 222.58 | -142.57 | -26.57 | 9.10 |

…or the $`p \times (K-1)`$ matrix of correlations between scores and
(latent) variables

``` r

myLDA_nocov$corr_map %>% head %>% knitr::kable(digits = 2)
```

|     |   LD1 |   LD2 |   LD3 |   LD4 |   LD5 |   LD6 |   LD7 |   LD8 |   LD9 |  LD10 |  LD11 |
|:----|------:|------:|------:|------:|------:|------:|------:|------:|------:|------:|------:|
| Che | -0.40 | -0.07 |  0.34 | -0.14 | -0.48 | -0.08 | -0.04 | -0.72 | -0.68 | -0.31 | -0.41 |
| Hyc |  0.35 |  0.38 | -0.06 |  0.01 |  0.27 |  0.41 |  0.87 |  0.26 |  0.13 |  0.07 | -0.44 |
| Hym | -0.23 | -0.25 |  0.22 |  0.51 |  0.43 | -0.53 |  0.03 | -0.30 |  0.45 |  0.23 |  0.25 |
| Hys | -0.37 |  0.26 | -0.04 | -0.10 |  0.26 | -0.48 |  0.16 | -0.54 |  0.38 |  0.48 | -0.34 |
| Psy | -0.23 | -0.40 |  0.16 |  0.11 | -0.43 | -0.09 | -0.21 |  0.27 | -0.41 | -0.75 | -0.12 |
| Aga | -0.26 | -0.20 |  0.42 |  0.82 |  0.22 | -0.15 | -0.02 | -0.50 |  0.12 | -0.01 |  0.05 |

#### `predict` method

The `predict` method has a slightly different behavior than its siblings
in other models of the **PLNmodels**. The goal of `predict` is to
predict the discrete class based on observed *species counts* (rather
than predicting counts from known covariates).

By default, the `predict` use the argument `type = "posterior"` to
output the matrix of log-posterior probabilities $`\log(\hat{\pi})_k`$

``` r

predicted.class <- predict(myLDA_nocov, newdata = trichoptera)
## equivalent to 
## predicted.class <- predict(myLDA_nocov, newdata = trichoptera,  type = "posterior")
predicted.class %>% head() %>% knitr::kable(digits = 2)
```

| 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| -17.54 | -28.33 | -28.95 | -25.50 | -40.32 | -32.84 | -25.92 | -33.64 | -30.02 | -20.60 | -80.41 | -45.50 |
| -9.68 | -17.04 | -30.68 | -21.34 | -43.36 | -27.33 | -14.69 | -15.60 | -15.21 | -14.70 | -57.00 | -40.39 |
| -12.97 | -22.59 | -56.72 | -40.21 | -62.21 | -30.79 | -22.60 | -32.23 | -26.30 | -23.01 | -67.72 | -68.65 |
| -18.65 | -31.27 | -78.95 | -118.85 | -100.80 | -54.05 | -42.44 | -61.95 | -49.22 | -45.32 | -122.12 | -123.16 |
| -13.92 | -20.02 | -38.28 | -61.61 | -58.14 | -38.19 | -27.00 | -34.25 | -27.20 | -26.01 | -82.61 | -69.68 |
| -9.26 | -13.48 | -22.61 | -24.46 | -33.71 | -23.74 | -14.62 | -15.97 | -15.32 | -14.33 | -45.61 | -38.14 |

You can also show them in the standard (and human-friendly) $`[0, 1]`$
scale with `scale = "prob"` to get the matrix $`\hat{\pi}_k`$

``` r

predicted.class <- predict(myLDA_nocov, newdata = trichoptera, scale = "prob")
predicted.class %>% head() %>% knitr::kable(digits = 3)
```

|     1 |     2 |   3 |   4 |   5 |   6 |     7 |     8 |     9 |    10 |  11 |  12 |
|------:|------:|----:|----:|----:|----:|------:|------:|------:|------:|----:|----:|
| 0.955 | 0.000 |   0 |   0 |   0 |   0 | 0.000 | 0.000 | 0.000 | 0.044 |   0 |   0 |
| 0.980 | 0.001 |   0 |   0 |   0 |   0 | 0.007 | 0.003 | 0.004 | 0.006 |   0 |   0 |
| 1.000 | 0.000 |   0 |   0 |   0 |   0 | 0.000 | 0.000 | 0.000 | 0.000 |   0 |   0 |
| 1.000 | 0.000 |   0 |   0 |   0 |   0 | 0.000 | 0.000 | 0.000 | 0.000 |   0 |   0 |
| 0.998 | 0.002 |   0 |   0 |   0 |   0 | 0.000 | 0.000 | 0.000 | 0.000 |   0 |   0 |
| 0.972 | 0.014 |   0 |   0 |   0 |   0 | 0.005 | 0.001 | 0.002 | 0.006 |   0 |   0 |

Setting `type = "response"`, we can predict the most likely group
$`\hat{k}`$ instead:

``` r

predicted.class <- predict(myLDA_nocov, newdata = trichoptera,  type = "response")
predicted.class
```

    ##  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 
    ##  1  1  1  1  1  1  9  2  1  1  1  1  2  3  2  2  2  3  3  3  9  3  4  1  4  4 
    ## 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 43 44 45 46 47 48 49 
    ## 12  5  4  5  6  7  7  7  8  8  8  8  8  1  9  9  9 10 10 10 10 11 12 
    ## Levels: 1 2 3 4 5 6 7 8 9 10 11 12

We can assess that the predictions are quite similar to the real group
(*this is not a proper validation of the method as we used data set for
both model fitting and prediction and are thus at risk of overfitting*).

``` r

table(predicted.class, trichoptera$Group, dnn = c("predicted", "true"))
```

    ##          true
    ## predicted  1  2  3  4  5  6  7  8  9 10 11 12
    ##        1  10  0  0  1  0  0  0  0  1  0  0  0
    ##        2   1  4  0  0  0  0  0  0  0  0  0  0
    ##        3   0  1  4  0  0  0  0  0  0  0  0  0
    ##        4   0  0  0  3  1  0  0  0  0  0  0  0
    ##        5   0  0  0  0  2  0  0  0  0  0  0  0
    ##        6   0  0  0  0  0  1  0  0  0  0  0  0
    ##        7   0  0  0  0  0  0  3  0  0  0  0  0
    ##        8   0  0  0  0  0  0  0  4  1  0  0  0
    ##        9   1  0  1  0  0  0  0  0  3  0  0  0
    ##        10  0  0  0  0  0  0  0  0  0  4  0  0
    ##        11  0  0  0  0  0  0  0  0  0  0  1  0
    ##        12  0  0  0  0  1  0  0  0  0  0  0  1

Finally, we can get the coordinates of the new data on the same graph at
the original ones with `type = "scores"`. This is done by averaging the
latent positions $`\hat{\mathbf{Z}}_i + \boldsymbol{\mu}_k`$ (found when
the sample is assumed to come from group $`k`$) and weighting them with
the $`\hat{\pi}_k`$. Some samples, have compositions that put them very
far from their group mean.

``` r

library(ggplot2)
predicted.scores <- predict(myLDA_nocov, newdata = trichoptera,  type = "scores")
colnames(predicted.scores) <- paste0("Axis.", 1:ncol(predicted.scores))
predicted.scores <- as.data.frame(predicted.scores)
predicted.scores$group <- trichoptera$Group
plot(myLDA_nocov, map = "individual", nb_axes = 2, plot = FALSE) + 
  geom_point(data = predicted.scores, 
             aes(x = Axis.1, y = Axis.2, color = group, label = NULL))
```

![](PLNLDA_files/figure-html/predicted_scores-1.png)

### A model with latent main effects and meteorological covariates

It is possible to correct for other covariates before finding the LDA
axes that best separate well the groups. In our case ,we’re going to use
`Wind` as a covariate and illustrate the main differences with before :

``` r

myLDA_cov <- PLNLDA(Abundance ~ Wind + 0 + offset(log(Offset)), 
                    grouping = Group, 
                    data = trichoptera)
```

    ## 
    ##  Performing discriminant Analysis...
    ##  DONE!

#### Specific fields

All fields of our new `PLNLDA` fit can be accessed as before with
similar results. The only important difference is the result of `coef`:
since we included a covariate in the model, `coef` now returns a
1-column matrix for $`\hat{\mathbf{B}}`$ instead of `NULL`

``` r

coef(myLDA_cov) %>% head %>% knitr::kable()
```

|     |       Wind |
|:----|-----------:|
| Che | -0.3304050 |
| Hyc |  0.2324077 |
| Hym | -0.1926881 |
| Hys | -0.4476809 |
| Psy |  0.0363921 |
| Aga | -0.0609789 |

The group-specific main effects can still be accessed with
`$group_means`

``` r

myLDA_cov$group_means %>% head %>% knitr::kable(digits = 2)
```

| grouping1 | grouping2 | grouping3 | grouping4 | grouping5 | grouping6 | grouping7 | grouping8 | grouping9 | grouping10 | grouping11 | grouping12 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| -12.21 | -15.50 | -16.43 | -12.37 | -17.89 | -34.23 | -21.60 | -19.22 | -13.75 | -5.46 | 1.77 | -17.89 |
| -11.52 | -24.88 | -7.74 | -9.87 | -14.52 | -35.54 | -21.11 | -17.94 | -10.73 | -11.56 | -6.23 | -5.46 |
| -2.81 | -8.63 | -3.80 | -4.06 | -11.82 | -13.13 | -5.34 | -3.74 | -3.67 | -3.64 | -19.03 | -6.85 |
| -13.68 | -22.76 | -9.30 | -5.61 | -17.84 | -31.44 | -21.32 | -11.08 | -7.63 | -6.33 | -12.42 | -18.36 |
| -0.09 | -0.85 | -0.94 | -1.71 | -0.87 | -0.85 | -1.18 | -1.41 | -0.13 | -0.31 | -0.38 | -2.07 |
| -4.51 | -7.79 | -3.95 | -5.73 | -11.37 | -19.93 | -5.45 | -5.61 | -7.64 | -4.48 | -9.98 | -15.60 |

#### `plot` method

Once again, the `plot` method is very useful to get a quick look at the
results.

``` r

plot(myLDA_cov)
```

![](PLNLDA_files/figure-html/plot_model_cov-1.png)

#### `predict` method

We can again predict the most likely group for each sample :

``` r

predicted.class_cov <- predict(myLDA_cov, newdata = trichoptera, type = "response")
```

and check that we recover the correct class in most cases (again, we
used the same data set for model fitting and group prediction only for
ease of exposition):

``` r

table(predicted.class_cov, trichoptera$Group, dnn = c("predicted", "true"))
```

    ##          true
    ## predicted  1  2  3  4  5  6  7  8  9 10 11 12
    ##        1  11  0  0  1  0  0  0  0  1  0  0  0
    ##        2   1  4  0  0  0  0  0  0  0  0  0  0
    ##        3   0  1  4  0  0  0  0  0  0  0  0  0
    ##        4   0  0  0  3  1  0  0  0  0  0  0  0
    ##        5   0  0  0  0  2  0  0  0  0  0  0  0
    ##        6   0  0  0  0  0  1  0  0  0  0  0  0
    ##        7   0  0  0  0  0  0  3  0  0  0  0  0
    ##        8   0  0  0  0  0  0  0  4  1  0  0  0
    ##        9   0  0  1  0  0  0  0  0  3  0  0  0
    ##        10  0  0  0  0  0  0  0  0  0  4  0  0
    ##        11  0  0  0  0  0  0  0  0  0  0  1  0
    ##        12  0  0  0  0  1  0  0  0  0  0  0  1

## References

Aitchison, J., and C. H. Ho. 1989. “The Multivariate Poisson-Log Normal
Distribution.” *Biometrika* 76 (4): 643–53.

Fisher, R. A. 1936. “The Use of Multiple Measurements in Taxonomic
Problems.” *Annals of Eugenics* 7 (2): 179–88.

Johnson, Steven G. 2011. *The NLopt Nonlinear-Optimization Package*.
<https://nlopt.readthedocs.io/en/latest/>.

Rao, C. Radhakrishna. 1948. “The Utilization of Multiple Measurements in
Problems of Biological Classification.” *Journal of the Royal
Statistical Society. Series B (Methodological)* 10 (2): 159–203.

Svanberg, Krister. 2002. “A Class of Globally Convergent Optimization
Methods Based on Conservative Convex Separable Approximations.” *SIAM
Journal on Optimization* 12 (2): 555–73.
