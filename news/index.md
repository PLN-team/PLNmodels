# Changelog

## PLNmodels 1.4.0

Most fits change in this version: better optimizers by default, network
penalties on the correlation scale, missing counts, and new tools for
the uncertainty of the regression coefficients. Each breaking change
says how to get the former behavior back.

### Breaking changes

#### Network models: `PLNnetwork()`, `ZIPLNnetwork()`, sparse `ZIPLN()`

Penalty paths, criteria and selected networks differ from version 1.3.2.
In simulations, networks are recovered much better.

- **The penalty applies on the correlation scale**
  (`penalty_scale = "correlation"`, the graphical Lasso on residual
  correlations of Rothman, Bickel, Levina and Zhu, 2008). On the
  covariance scale, species with a large latent variance turned into
  artificial hubs. Penalties now lie between 0 and 1, a penalty of 1
  giving the empty network; explicit penalties above 1 are taken on the
  covariance scale and converted, with a warning.
- **Penalty paths start from the empty network**: the diagonal of the
  precision matrix is no longer penalized (`penalize_diagonal = FALSE`),
  and
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
  starts from a diagonal model (`inception_cov = "diagonal"`).
- **Degenerate species are kept in check** (`latent_floor = 1e-3`, see
  below).
- Each fit maximizes a fixed penalized criterion, `$pen_loglik`, whose
  values change
  ([\#203](https://github.com/pln-team/PLNmodels/issues/203)):
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
  is about twice as fast.
- **Smoother criteria along the penalty path.** The alternating loop
  runs up to `maxit_out = 200` turns (20 in
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md),
  50 in
  [`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md)).
  Once the latent variance of a species has exceeded 5, the scale of its
  penalty never decreases along the path (`scale_ratchet`,
  `ratchet_threshold` in `config_optim`), and a fit during which this
  variance jumps is made again with the scale raised (`scale_refit`); in
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md),
  the latent floor applies from a latent variance of 30
  (`floor_threshold`). Species often absent but abundant when present no
  longer turn into artificial hubs at some penalties, nor alternate
  between a hub and an isolated node from one penalty to the next.

To get the former behavior back:

``` r

PLNnetwork_param(penalty_scale = "covariance", latent_floor = NULL,
                 penalize_diagonal = TRUE, inception_cov = "full")
```

(likewise in
[`ZIPLNnetwork_param()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork_param.md)
and
[`ZIPLN_param()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN_param.md),
without `inception_cov`). Fits are then close to those of 1.3.2, not
identical.

#### Optimization of `PLN()`, `PLNLDA()`, `PLNmixture()` and `PLNnetwork()`

- **[`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md)
  uses the `"builtin"` backend by default** (Newton; it used `"nlopt"`),
  with an accelerated EM loop and a preconditioned VE step. Fits reach a
  better bound in the same time or faster, markedly so on large data
  sets. The same optimizer serves
  [`PLNLDA()`](https://pln-team.github.io/PLNmodels/reference/PLNLDA.md),
  the components of
  [`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md)
  and
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md).
  To get the former behavior back: `PLN_param(backend = "nlopt")`, or,
  with the builtin backend,
  `config_optim = list(accelerate = FALSE, coarse = FALSE, objective_constant = FALSE, ftol_in = 1e-8, ftol_em = 1e-8, maxit_em = 200)`.
- **The outer loops of
  [`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md)
  and
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
  have their own controls**, `ftol_out` and `maxit_out`: the mixture
  components and the starting model of
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
  are now fitted to convergence.
  [`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md)
  is faster and better.
- `maxit_ve` now has an effect in
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md).

#### `ZIPLN()` and `ZIPLNnetwork()`

Fits are better and differ from version 1.3.2; they may take up to twice
as long.

- **Two starting points** (`init = "best"`): the former one and one
  fitted on the positive counts; the best is kept. This matters with
  abundant species and true zero inflation, where the former starting
  point underestimated the zero inflation. `init = "lm"` gives the
  former behavior.
- **A faster and more accurate optimizer** (builtin backend):
  accelerated outer loop, truncated Newton VE step.
  `config_optim = list(accelerate = FALSE, maxit_out = 200, cg_max = 1, ftol_in = 1e-8, coarse = FALSE)`
  gives the former one.
- **An invalid `zi` is an error**, even when the formula has a
  zero-inflation part (`Y ~ X | X0`), where `zi` is ignored, with a
  message if set
  ([\#204](https://github.com/pln-team/PLNmodels/issues/204)).

#### `PLNPCA()`

- **[`PLNPCA()`](https://pln-team.github.io/PLNmodels/reference/PLNPCA.md)
  uses the `"builtin"` backend by default** (a profiled trust-region
  Newton; it used `"nlopt"`), now preconditioned by species blocks, and
  safeguarded against a bug that could stop it far from the optimum. It
  usually reaches a higher bound than `"nlopt"`, faster on small and
  moderate data. To get the former behavior back:
  `PLNPCA_param(backend = "nlopt")`. Code that uses
  `PLNPCA_param()$config_optim` as a configuration of the `"nlopt"`
  backend must now ask for it explicitly, with
  `PLNPCA_param(backend = "nlopt")$config_optim`.

#### `PLNmixture()`

Fits, criteria and selected numbers of clusters differ from version
1.3.2.

- **Tied covariance matrices, and a new default**
  (`covariance = "diagonal_proportional"`, it was `"spherical"`): the
  components may share one covariance matrix (`"spherical_shared"`,
  `"diagonal_shared"`, `"full_shared"`) or have proportional ones
  (`"diagonal_proportional"`, `"full_proportional"`), as in mclust. The
  spherical model split species of very different latent variances into
  spurious clusters. `covariance = "spherical"` gives the former model;
  an unknown covariance model is now an error.
- **Ridge penalty on the group means** (`ridge = 0.01` in
  `config_optim`): the mean of a species absent from a cluster is
  finite, instead of drifting towards minus infinity and slowing the fit
  down. `$pen_loglik` is the penalized bound, `$absent_species` lists
  these species; `ridge = 0` gives the former estimates.
- **The ICL is the classical one**, the BIC minus the entropy of the
  clustering. Since version 0.11.4
  ([\#71](https://github.com/pln-team/PLNmodels/issues/71)), it also
  subtracted the entropy of the Gaussian latent layer, and selected the
  largest number of clusters considered, as did
  [`getBestModel()`](https://pln-team.github.io/PLNmodels/reference/getBestModel.md),
  which uses it by default. The method `$getBestModel()` of the
  collection now also uses the ICL by default (it used the BIC).
- **Better and faster exploration of the number of clusters**: two
  starts (`init_cl = c("kmeans", "chain")`; `"kmeans"` gives the former
  single start), each smoothed by repeated passes of splits and merges
  (`it_smooth = 2`) that keep the components left unchanged and only fit
  the most promising candidates (`max_candidates = 5`); the models kept
  are polished at the end. Bounds are better, and depend less on the
  random seed.
- **Faster fits with covariates or tied covariances**, reaching better
  bounds. Fits no longer depend on the coding of factors (contrasts or
  not).
- [`PLNmixture_param()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture_param.md)
  no longer has an `inception` argument, which failed with covariates.

#### `prepare_data()`

- [`prepare_data()`](https://pln-team.github.io/PLNmodels/reference/prepare_data.md)
  keeps the missing counts (`NA`), with a message, instead of replacing
  them with 0 (an `NA` was then taken as an observed zero).

### Missing counts

- **Missing counts** (`NA`, assumed missing at random) in
  [`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md),
  every covariance model,
  [`PLNLDA()`](https://pln-team.github.io/PLNmodels/reference/PLNLDA.md),
  [`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md),
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md),
  [`ZIPLN()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN.md)
  and
  [`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md),
  backends `"builtin"` and `"nlopt"`. They are left out of the
  likelihood, and
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) gives their
  expected values. In the zero-inflated models, a missing count is not a
  zero: it is also left out of the estimation of the zero inflation. The
  variance estimators, the tests and the criteria only count the
  observed counts.
  [`PLNPCA()`](https://pln-team.github.io/PLNmodels/reference/PLNPCA.md)
  and the `"torch"` backend stop with an informative error. Fits without
  missing counts are unchanged.
- [`compute_offset()`](https://pln-team.github.io/PLNmodels/reference/compute_offset.md)
  and
  [`prepare_data()`](https://pln-team.github.io/PLNmodels/reference/prepare_data.md)
  compute the offsets on the observed counts. With missing counts, TSS
  estimates the total count of a sample by maximum likelihood (it
  reduces to the row sums otherwise), so that a sample missing an
  abundant species is not given a smaller offset; GMPR, RLE, CSS and TMM
  compare the samples on the species they share; Wrench stops with an
  error.
- New sections in the vignettes on
  [`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md) and
  on data importation.

### Uncertainty of the regression coefficients

- **New [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`test_coefficients()`](https://pln-team.github.io/PLNmodels/reference/test_coefficients.md)
  and
  [`test_covariates()`](https://pln-team.github.io/PLNmodels/reference/test_coefficients.md)**:
  Wald confidence intervals and tests for the entries of `B`, and, for
  each covariate, a test of its effect on all species at once (Simes
  combination by default; species observed in fewer than 10 samples are
  left out).
- **The sandwich estimator is now exact** (default of
  [`standard_error()`](https://pln-team.github.io/PLNmodels/reference/standard_error.md)):
  the former one underestimated the variance of the intercepts on low
  counts. When the number of species is not small compared to the number
  of samples, prefer the jackknife, now much faster.
- Variances are computed on demand, at the first request, then kept in
  the fit; [`vcov()`](https://rdrr.io/r/stats/vcov.html) and the
  functions above take an `estimator` argument.
- `variational_var = TRUE` is deprecated: it severely underestimates the
  variance.
- New section in the vignette on
  [`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md).

### Degenerate species and structural zeros

- A species often absent but abundant when present can have its latent
  means sent to minus infinity and its latent variance blow up; in a
  network it becomes a hub. Fits now warn about such species
  (`$degenerate_species`), and network fits bound their latent means
  (`latent_floor`; bounded species in `$floored_species`). A bounded
  species is only reported if the bound still holds some of its latent
  means at the end of the fit.
- **New
  [`structural_zeros()`](https://pln-team.github.io/PLNmodels/reference/structural_zeros.md)**
  lists the species absent from all the samples of a level of a factor
  covariate while present elsewhere;
  [`prepare_data()`](https://pln-team.github.io/PLNmodels/reference/prepare_data.md)
  reports them.
- The builtin optimizer accepts a ridge penalty on the regression
  coefficients (`ridge_kappa`, `ridge_xi` in `config_optim`, see
  [`PLN_param()`](https://pln-team.github.io/PLNmodels/reference/PLN_param.md)),
  which keeps finite the coefficients of a species absent from a level
  of a factor.
  [`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md)
  uses it on its group means.
- New sections in the vignettes on
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
  and on data importation.

### Other improvements

- [`graphical_lasso()`](https://pln-team.github.io/PLNmodels/reference/graphical_lasso.md)
  converges on covariances whose variances span orders of magnitude, and
  always returns a positive definite matrix
  ([\#180](https://github.com/pln-team/PLNmodels/issues/180),
  [\#184](https://github.com/pln-team/PLNmodels/issues/184)).
- A failure along the penalty path no longer stops
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md):
  the fit concerned is marked as failed and skipped by
  [`getBestModel()`](https://pln-team.github.io/PLNmodels/reference/getBestModel.md).
- Network fits stopped by `maxit_out` before convergence are flagged
  (`$optim_par$converged`), reported by a warning, and circled in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). The
  diagnostic plot (`plot(type = "diagnostic")`) shows the criterion
  actually maximized, the penalized bound, instead of the bound, and
  marks in red the iterations where a new species is bounded by the
  latent floor.
- Parallel computing is documented: the functions that dispatch
  independent fits with
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html)
  ([`PLNPCA()`](https://pln-team.github.io/PLNmodels/reference/PLNPCA.md),
  [`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md),
  [`stability_selection()`](https://pln-team.github.io/PLNmodels/reference/stability_selection.md),
  jackknife and bootstrap), and the recommended setting, a single BLAS
  thread with `options(mc.cores = )`, benchmarked in the article on
  optimization. **RhpcBLASctl** is suggested.
- Faster fits with the same results:
  [`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md) with
  a full covariance,
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md),
  [`PLNPCA()`](https://pln-team.github.io/PLNmodels/reference/PLNPCA.md)
  and
  [`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md)
  are faster, and
  [`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md)
  now gains from parallel workers (`options(mc.cores = )`). The
  approximate R² of a single fit is only computed when `$R_squared` is
  accessed. Saved
  [`ZIPLN()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN.md)
  fits are lighter. The PCA displays of a `PLNPCAfit` may flip the signs
  of the axes.

### Bug fixes

- On Windows, `options(mc.cores = n)` with `n > 1` made the parallel
  functions stop: it is now ignored, as documented, and the fits run
  sequentially.
- [`ZIPLN()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN.md)
  could settle far from the optimum on data with many zeros
  ([\#186](https://github.com/pln-team/PLNmodels/issues/186)), and took
  any increase of the objective for convergence
  ([\#185](https://github.com/pln-team/PLNmodels/issues/185)); it
  accepts a formula stored in a variable
  ([\#187](https://github.com/pln-team/PLNmodels/issues/187)). It failed
  (“Not a matrix”) with a single covariate in the zero-inflation
  component, e.g. `Abundance ~ 1 | 1`.
- Offsets are robust to sparse and empty counts
  ([\#188](https://github.com/pln-team/PLNmodels/issues/188)).
- The variance-covariance matrix of the jackknife was about `n` times
  too small; the jackknife and the bootstrap failed with a fixed or
  `"genpop"` covariance.
- The variational variance of the off-diagonal entries of `Omega` was
  wrong.
- [`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md)
  failed when given its initial clusterings (`init_cl`).
- [`predict()`](https://rdrr.io/r/stats/predict.html) of a
  `PLNmixturefit` ignored the effect of the covariates when there was
  only one, and stopped its iterations on a wrong criterion.
  [`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md)
  failed with a formula stored in a variable, e.g. inside a function.
- [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`predict_cond()`](https://pln-team.github.io/PLNmodels/reference/predict_cond.md)
  failed with responses when the formula had an offset.
- [`PLNLDA()`](https://pln-team.github.io/PLNmodels/reference/PLNLDA.md)
  with covariates: the group means counted the covariate effects twice.
  The LDA scores counted the group effects twice.
- [`PLNLDA()`](https://pln-team.github.io/PLNmodels/reference/PLNLDA.md):
  the discriminant axes were not those of an LDA
  ([\#231](https://github.com/pln-team/PLNmodels/issues/231)). The
  scores and the plots change, not the predicted groups. As in
  [`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html), `$percent_var`
  is now the proportion of trace. `$setVisualization()` loses its
  `scale.unit` argument.
- [`predict()`](https://rdrr.io/r/stats/predict.html) of a `ZIPLNfit`
  with responses ignored the offsets. The new samples now get the zero
  inflation of the model, and more samples than in the training set can
  be predicted without responses.
- [`stability_selection()`](https://pln-team.github.io/PLNmodels/reference/stability_selection.md)
  ignored its `control` argument for
  [`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md);
  [`ZIPLN_param()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN_param.md)
  did not stop on a fixed covariance without `Omega` or a sparse one
  without penalty.
- `getBestModel(crit = "StARS")` and `plot_stars()` could select
  different networks, and failed when no network reached the target
  stability. [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
  a `PLNLDAfit` ignored `axes`, and showed no criteria.
- The starting point of the weighted fits squared the weights.
- [`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md)
  loses its `weights` argument, and
  [`ZIPLN_param()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN_param.md)
  and
  [`ZIPLNnetwork_param()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork_param.md)
  their `config_post` argument: the zero-inflated models handle neither
  observation weights nor post-treatments, and these arguments had no
  effect on the fit.
- [`ZIPLN()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN.md)
  and
  [`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md)
  now reject a `control` given as a plain list, like the other models.
  Errors in parallel workers (jackknife, bootstrap, stability selection)
  are now raised instead of being silently returned.
- The one-axis correlation circle of
  [`PLNPCA()`](https://pln-team.github.io/PLNmodels/reference/PLNPCA.md)
  no longer draws random numbers.
- [`stability_selection()`](https://pln-team.github.io/PLNmodels/reference/stability_selection.md)
  now refits the subsamples with the settings of the collection.
- `$project()` of a `PLNPCAfit` failed with the `"builtin"` backend.
- A copy of a sparse `ZIPLNfit` or of a `ZIPLNfit` with fixed covariance
  (e.g. from
  [`getModel()`](https://pln-team.github.io/PLNmodels/reference/getModel.md))
  still used the M step of the original: optimizing the copy changed the
  original. The same held for the copies of fits with the `"torch"`
  backend.

## PLNmodels 1.3.2

CRAN release: 2026-09-23

### Internal graphical Lasso, replacing glassoFast

- [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
  and
  [`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md)
  now use an internal graphical Lasso, a C++ port of the GLASSOFAST
  algorithm (Sustik and Calderhead, 2012) shared with the
  **normalblockr** package, instead of calling
  [`glassoFast::glassoFast()`](https://rdrr.io/pkg/glassoFast/man/glassoFast.html).
  **glassoFast** is no longer a dependency (it moves to `Suggests`, for
  tests only).
- The motivation is robustness: glassoFast’s Fortran routine could loop
  forever on a nearly collapsed covariance matrix (entries of order
  1e-8, as a rank-deficient residual covariance produces), in compiled
  code that no R-level timeout could stop. The new solver always
  terminates (non-finite input and zero-variance coordinates are
  rejected, the inner coordinate descent is bounded), reports
  non-convergence instead of hanging, and can be interrupted from R, by
  the user or by
  [`setTimeLimit()`](https://rdrr.io/r/base/setTimeLimit.html)/`R.utils::withTimeout()`,
  which then raise their usual error.
- On ordinary input, results are those of glassoFast up to machine
  precision: identical supports along penalty paths and relative
  differences below 1e-15 on the precision matrix, for scalar as well as
  weighted penalties with an unpenalized diagonal;
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
  and
  [`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md)
  fits with the default `"builtin"` backend are unchanged
  (log-likelihoods within 1e-11). Fits with `backend = "nlopt"` can
  differ slightly along the path: that backend is sensitive to
  perturbations at the level of the last floating-point digit. Speed is
  the same or slightly better.
- The solver is exported as
  `graphical_lasso(S, rho, thr, maxit, w_init, wi_init)`, returning `w`,
  `wi`, `niter`, `converged`, `status` and `delta`, with the same
  defaults as glassoFast and an optional warm start.
- **It stops when it is cycling rather than converging.** On an
  ill-conditioned covariance (ie rank-deficient, as
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
  produces when p ~ n) the sweeps settle into a small limit cycle: the
  convergence criterion stops decreasing and oscillates just above its
  threshold forever. glassoFast spends its whole 10000-sweep budget on
  these and reports success regardless. The cycle is now detected after
  1000 sweeps without progress (tunable through `stall_patience`), and
  reported as `status = "stalled"`.
- Non-convergence of the graphical Lasso is recorded in the fits’
  monitoring (`$optim_par$glasso_nonconverged` and
  `$optim_par$glasso_stalled`, counted along the alternating
  optimization). A warning is now raised only for the numerical failures
  (`"degenerate"`, `"inner_failure"`, `"max_iter"`), not for a stalled
  solve, which says something about the problem (too weak a penalty for
  a nearly rank-deficient covariance) rather than about the solution.
- Behaviour change in a degenerate case: when the covariance matrix has
  no off-diagonal mass, the (diagonal) precision matrix is now the
  correct `1 / (S_ii + rho_ii)`, where glassoFast returned
  `1 / max(rho_ii, 1.1e-16)`.

### Model selection and display of networks

- **The EBIC of `PLNnetworkfit` and `ZIPLNfit_sparse` is now the one of
  Foygel and Drton (2010)**, `BIC - 2 gamma |E| log(p)`, which was
  designed for the graphical Lasso, instead of the Stirling
  approximation of Chen and Chen (2008)’s original criterion that was
  used so far. The tuning parameter is exposed as `$ebic_gamma` (default
  `0.5`, `0` gives back the BIC), on a single fit or on a whole
  collection. EBIC values change, and so may the model selected by
  `getBestModel("EBIC")`.
- The `$density` of a network is now `|E| / (p (p - 1) / 2)`: it divided
  the edge count by `p^2` rather than by the number of possible edges,
  and was thus understated by a factor `(p - 1) / p`.
- In the `igraph` output of
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on a network
  fit, the opacity of an edge is now proportional to the strength of its
  partial correlation, as its width already was. Dense networks are no
  longer a solid blob of colour. The opacity of the weakest edge is the
  new `edge.alpha` argument (default `0.2`, set it to `1` to restore
  uniformly opaque edges).

### Bug fixes

- **[`PLNPCA()`](https://pln-team.github.io/PLNmodels/reference/PLNPCA.md)’s
  variational bound carried a spurious `p / 2` per observation**, the
  entropy constant of the full-covariance models: a rank-`q` model’s
  variational distribution is over the `q`-dimensional scores, and its
  `q / 2` constant was already in the Kullback-Leibler term. `loglik`,
  `BIC` and `ICL` of every `PLNPCAfit` therefore decrease by
  `n * p / 2`. Rank selection is unchanged (the term does not depend on
  the rank), but a
  [`PLNPCA()`](https://pln-team.github.io/PLNmodels/reference/PLNPCA.md)
  fit is now comparable with a
  [`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md) one,
  or with any other model. Reported by Nguyen Quang Huy (Actuarial
  Science Laboratory, National Economics University, Vietnam).

- **[`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
  and
  [`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md)
  no longer fail outright when one model along the penalty path cannot
  be fitted**: the collection is truncated with a warning instead, and
  [`stability_selection()`](https://pln-team.github.io/PLNmodels/reference/stability_selection.md)
  treats a model with no estimated network as fully unstable. A second
  line of defense on top of the solver above (thanks
  [@rfriedman22](https://github.com/rfriedman22),
  [\#176](https://github.com/pln-team/PLNmodels/issues/176)).

## PLNmodels 1.3.1

CRAN release: 2026-08-29

### Bug fix

- [`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md)
  fitted its inception with the regularization path’s truncated
  optimizer which is appropriate for models that are warm-started from
  one another, but the inception starts from scratch and was given the
  same budget. The inception is now fitted with an untruncated
  optimizer, as `PLNnetworkfamily`.

## PLNmodels 1.3.0

CRAN release: 2026-07-27

### New backends and optimizers

- **New built-in Newton optimizer** (`backend = "builtin"`) for PLN,
  ZIPLN and PLNnetwork: envelope-theorem Newton steps with strong Wolfe
  line search, no dependency on NLOPT. Substantially faster and more
  accurate than nlopt on large datasets with full covariance.

- **PLNPCA’s `"builtin"` backend rewritten as a profiled trust-region
  Newton**: the variational block `(M, S)` is profiled out with a
  per-observation Newton VE-step, and the loadings `(B, C)` are
  optimised with a saddle-aware trust-region Newton on the resulting
  objective (analytic Schur-complement Hessian-vector products,
  Jacobi-preconditioned Steihaug-CG) — replacing the previous spectral
  projected-gradient `"builtin"`. It reliably reaches a higher
  variational bound than `"nlopt"` at comparable-to-better speed; tuning
  keys `cg_maxit`, `maxit_out`, `ftol_out`, `gtol`, `delta0` in
  `config_optim` (see
  [`?PLNPCA_param`](https://pln-team.github.io/PLNmodels/reference/PLNPCA_param.md)).
  `"nlopt"` remains the default for `PLNPCA`.

- **Backend defaults revisited package-wide**, based on extensive
  benchmarking: PLN and PLNPCA keep `"nlopt"` (PLN now consistently
  faster thanks to `profiled = TRUE`, see below); PLNnetwork and
  ZIPLNnetwork now default to `"builtin"`, which finds a better optimum
  at a modest speed cost; ZIPLN keeps its `"builtin"` default. All
  backends remain configurable via the `backend` argument; see the
  corresponding `*_param()` documentation for the trade-offs. The
  `torch` backend is now clearly marked **experimental** everywhere.

- **Quality and speed improvements**: `config_optim$profiled = TRUE` is
  now the default for full-covariance nlopt fits (faster, slightly
  better loglik); ZIPLN’s variational step now optimises `(M, ψ, R)`
  jointly via Newton instead of sequentially; PLNPCA shares a single SVD
  initialisation across ranks and can warm-start from a pre-fitted
  `PLNfit` for large ranks (`inception`/`init_method`, see
  [`?PLNPCA_param`](https://pln-team.github.io/PLNmodels/reference/PLNPCA_param.md));
  ZIPLN’s starting point no longer relies on `pscl::zeroinfl` (now an
  internal LM + binomial GLM routine), which is both much faster and a
  better starting point — `pscl` is no longer a dependency.

- **Fixed a critical nlopt convergence bug** affecting PLN/PLNPCA:
  ill-conditioned covariate scaling could trigger the XTOL stopping
  criterion after very few iterations, well before convergence. The
  built-in backend was never affected; nlopt is now also fixed via
  better parameter scaling.

### Internal refactoring (C++)

- **Shared covariance abstraction**: the optimization machinery for
  PLN’s covariance structures (full, diagonal, spherical, fixed) is now
  expressed once via a small set of C++ traits (`CovTraitsBase` in
  `covariance_pln.h`) instead of being duplicated per structure. PLNPCA
  and ZIPLN’s variational step now reuse the same machinery instead of
  separate hand-rolled implementations, removing a substantial amount of
  duplicated code and fixing minor inefficiencies along the way
  (e.g. ZIPLN’s VE-step used to treat the precision matrix as dense even
  for diagonal/spherical covariance, at unnecessary `O(np^2)` cost).
- **Consistent C++ naming**: exported optimizer functions across PLN,
  PLNPCA and ZIPLN now follow the same `{backend}_optimize_{structure}`
  convention.

### Other changes

- **Uniform covariate normalization**: a `normalize_covariates()` helper
  (zero mean, unit variance per column) is now applied consistently in
  all [`optimize()`](https://rdrr.io/r/stats/optimize.html) methods
  (PLN, PLNPCA, PLNnetwork, ZIPLN). This makes the nlopt XTOL criterion
  scale-invariant and stabilises the torch backend.

- **Parallelism backend**: `future.apply::future_lapply` is replaced by
  [`parallel::mclapply`](https://rdrr.io/r/parallel/mclapply.html)
  throughout (stability selection for PLNnetwork / ZIPLNnetwork). Use
  `options(mc.cores = N)` to set the number of cores.

- **Bug fixes**: PLNnetwork/ZIPLNnetwork’s inception (warm-start) model
  didn’t inherit `ftol_em`/`maxit_em` from the user’s `config_optim`,
  silently falling back to defaults and producing a wrong penalty grid;
  the PLNPCA rank-model objective used `A − Y` where it should use
  `A − Y ⊙ Z`; various ZIPLN prediction/initialization fixes
  ([\#146](https://github.com/pln-team/PLNmodels/issues/146),
  [\#149](https://github.com/pln-team/PLNmodels/issues/149),
  [\#150](https://github.com/pln-team/PLNmodels/issues/150),
  [\#152](https://github.com/pln-team/PLNmodels/issues/152)).

- microcosm data now included
  ([\#153](https://github.com/pln-team/PLNmodels/issues/153),
  [\#154](https://github.com/pln-team/PLNmodels/issues/154)); AIC added
  for PLN and ZIPLN classes
  ([\#151](https://github.com/pln-team/PLNmodels/issues/151)); other
  fixes ([\#155](https://github.com/pln-team/PLNmodels/issues/155)).

- **CRAN check fixes** (no user-visible effect): removed an unused
  `-fopenmp` compilation flag in `src/Makevars` that was inadvertently
  turning on Armadillo’s internal OpenMP parallelisation and inflating
  the CPU/elapsed time ratio of several examples; fixed a GCC
  `-Wmismatched-new-delete` false positive in `src/packing.cpp`’s
  internal test helper by restructuring the code (no
  diagnostic-suppressing pragma involved).

## PLNmodels 1.2.2 (2025-03-21)

CRAN release: 2025-03-21

- fix for [\#143](https://github.com/pln-team/PLNmodels/issues/143)
  (remove LBFGS_NOCEDAL variant from the possible algorithms)

## PLNmodels 1.2.1 (2025-03-10)

CRAN release: 2025-03-10

- fix NOTES in CRAN due to missing packages in (PR
  [\#142](https://github.com/pln-team/PLNmodels/issues/142))
- Now requires R \>= 4.1.0 because package code uses the pipe \|\> (PR
  [\#142](https://github.com/pln-team/PLNmodels/issues/142))
- fix sandwich variance estimation (PR
  [\#140](https://github.com/pln-team/PLNmodels/issues/140))
- fix use of native pipe to ensure compatibility with R 3.6 (merge PR
  [\#125](https://github.com/pln-team/PLNmodels/issues/125), fix
  [\#124](https://github.com/pln-team/PLNmodels/issues/124))

## PLNmodels 1.2.0 (2024-03-05)

CRAN release: 2024-03-05

- new feature: ZIPLN (PLN with zero inflation) for standard PLN and PLN
  Network
  - ZIPLN() and ZIPLNfit-class to allow for zero-inflation in the
    standard PLN model (merge PR
    [\#116](https://github.com/pln-team/PLNmodels/issues/116))
  - ZIPLNnetwork() and ZIPLNfit_sparse-class to allow for zero-inflation
    in the PLNnetwork model (merge PR
    [\#118](https://github.com/pln-team/PLNmodels/issues/118))
  - Code factorization between PLNnetwork and ZIPLNnetwork (and
    associated classes)
- fix inconsistency between fitted and predict (merge PR
  [\#115](https://github.com/pln-team/PLNmodels/issues/115))

## PLNmodels 1.1.0 (2024-01-08)

CRAN release: 2024-01-08

- Update documentation of PLN\*\_param() functions to include torch
  optimization parameters
- Add (somehow) explicit error message when torch convergence fails
- Change initialization in `variance_jackknife()` and
  `variance_bootstrap()` to prevent estimation recycling, results from
  those functions are now comparable to doing jackknife / bootstrap “by
  hand”.
- Merge PR [\#110](https://github.com/pln-team/PLNmodels/issues/110)
  from Cole Trapnell to add:
  - bootstrap estimation of the variance of model parameter
  - improved interface for model initialization / optimisation
    parameters, which are now passed on to jackknife / bootstrap
    post-treatments
  - better support of GPU when using torch backend
- Change behavior of [`predict()`](https://rdrr.io/r/stats/predict.html)
  function for PLNfit model to (i) return fitted values if newdata is
  missing or (ii) perform one VE step to improve fit if responses are
  provided (fix issue
  [\#114](https://github.com/pln-team/PLNmodels/issues/114))

## PLNmodels 1.0.4 (2023-08-24)

CRAN release: 2023-08-24

- changed initial value in optim for variational variance (1 -\> 0.1) in
  VE-step of PLN and PLNPCA
- fix sign in objective of VE_step for PLN with full covariance Issue
  [\#100](https://github.com/pln-team/PLNmodels/issues/100)
- add a `scale` argument compute_offset() to force the offsets (RLE,
  CSS, GMPR, Wrench) to be on the same scale as the counts, like TSS.
- add a new “TMM” for compute_offset()
- fix nb_param for PLNLDA, which caused wrong BIC/ICL and erratic model
  selection
- fix minor issues
  [\#102](https://github.com/pln-team/PLNmodels/issues/102),
  [\#103](https://github.com/pln-team/PLNmodels/issues/103) plus some
  others
- fix package file documentation as suggested in
  <https://github.com/r-lib/roxygen2/issues/1491>

## PLNmodels 1.0.3 (2023-07-06)

CRAN release: 2023-07-01

- higher tolerance on a single test (among 700) that fails on the ‘noLD’
  additional architecture on CRAN (tests without long double)

## PLNmodels 1.0.2 (2023-06-21)

CRAN release: 2023-06-21

- changed initial value in optim for variational variance (1 -\> 0.1),
  which caused failure in some cases
- fix bug when using inception in PLNnetwork()
- starting handling of missing data
- slightly faster (factorized) initialization for PCA

## PLNmodels 1.0.1 (2023-02-12)

CRAN release: 2023-02-12

- fix in the use of future_lapply which used to make post-Treatments in
  PLNPCA last for ever with multicore in v1.0.0…
- prevent use of bootstrap/jackknife when not appropriate
- fix bug in PLNmixture() when the sequence of cluster numbers
  (`clusters`) is not of the form `1:K_max`
- use bibentry to replace citEntry in CITATION

## PLNmodels 1.0.0

CRAN release: 2023-01-06

### Breaking changes

- interface for controlling the fits now use list generated by dedicated
  functions
  - PLN_param() for PLN
  - PLNLDA_param() for PLNLDA
  - PLNnetwork_param() for PLNnetwork
  - PLNPCA_param() for PLNPCA
  - PLNmixture_param() for PLNmixture The use of ‘control = list()’ is
    deprecated: the code stop and send an error.
- The regression coefficients are now denoted by B, not Theta, such as B
  = t(Theta). We keep on sending back Theta as a field of
  myPLN$`model_par`$Theta, but this will soon be deprecated

### New features

- added Barents fish data set
- support for PLN when (inverse) covariance is known/fixed
- estimator of the variance of the model parameters
  - integration of sandwich estimator of the variance-covariance of
    Theta when Sigma is fixed
  - variational estimation of the variance-covariance based on
    variational approximation of the Fisher information
  - jackknife estimation of the variance of Theta and Sigma
  - bootstrap estimation of the variance of Theta and Sigma
- handle list of penalty weights in PLNnetwork
- first support for torch optimizers (for PLN and PLNLDA)

### Bug fixes

- fix in objective functions of ve_step of standard PLN models
- fix in objective functions of main of standard PLN models

## PLNmodels 0.11.7

CRAN release: 2022-08-25

- fix expression of ELBO in VEstep, related to
  [\#91](https://github.com/pln-team/PLNmodels/issues/91)
- typos and regeneration of documentation( HTML5)
- added an S3 method predict_cond to perform conditional predictions
- fix [\#89](https://github.com/pln-team/PLNmodels/issues/89) bug by
  forcing an intercept in
  [`PLNLDA()`](https://pln-team.github.io/PLNmodels/reference/PLNLDA.md)
  and changing `extract_model()` to conform with
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html)

## PLNmodels 0.11.6

CRAN release: 2022-02-01

- fix wrong use of all.equal
- fix linking problem in new version of nloptr (\>=2.0.0)

## PLNmodels 0.11.5

CRAN release: 2022-01-20

- fixing [\#79](https://github.com/pln-team/PLNmodels/issues/79) by
  using the same variational distribution to approximate the spherical
  case as in the fully parametrized and diagonal cases
- faster examples and build for vignettes
- additional R6 method `$VEStep()` for PLN-PCA, dealing with low rank
  matrices
- additional R6 method `$project()` for PLN-PCA, used to project newdata
  into PCA space
- use future_lapply in PLNmixture_family
- remove a NOTE due to a DESeq2 link and a failure on solaris on CRAN
  machines
- some bug fixes

## PLNmodels 0.11.4

CRAN release: 2021-03-16

- use future_lapply in PLNPCA, PLNmixture and stability_selection (plan
  must be set by the user)
- bug fix in prediction for PLN-LDA
- bug fix in gradients of PLN-network and PLN-spherical
- suppressing method `$latent_pos()` which is equivalent to active
  binding `$latent`
- finalizing integration of PLNmixture (in particular faster smoothing)
- added an argument ‘reverse’ to the plot methods for criteria, so that
  users can get their “usual” BIC definition (-2 loglik)

## PLNmodels 0.11.3

- support for covariates in PLNmixture (spherical, diagonal, full)
- more support for PLNmixture (S3/R6 methods, vignette)

## PLNmodels 0.11.2

- Rewriting C++ by merging modern_cpp to dev, thanks to François
  Gindraud
- various bug fixes in offset
- less verbose about R squared when questionable
- correction in BIC/ICL for PLNPCA
- Enhanced vignettes for PLNPCA and PLNmixture

## PLNmodels 0.11.1

- Add compatibility with factoextra for PLNPCA

## PLNmodels 0.11.0

- Add development version of PLNmixture

## PLNmodels 0.10.7

- add type = “poscounts” option to RLE normalization
- added wrench normalization to the list of available offsets
- added the oaks data set from Jakuschkin et al (2016)

## PLNmodels 0.10.6

CRAN release: 2020-06-22

- Correction in likelihood of diagonal PLN
- amending test-pln to fulfill CRAN request (error on ATLAS variant of
  BLAS…)

## PLNmodels 0.10.5

CRAN release: 2020-06-16

- Refactor code of R6 classes to benefit from Roxygen 7.0.0 R6-related
  new features for documentation

## PLNmodels 0.10.4

- Change name of variational variance parameters to S2 (used to be S)
- use spell_check to check spelling, found many typos

## PLNmodels 0.10.3

- Change in optimization for all PLN models (PLNs, PCA, LDA, networks):
  solving in S such that S = S² for the variational parameters, thus
  avoiding lower bound and constrained optimization. Slightly finer
  results/estimations for similar computational cost, but easier to
  maintain.

## PLNmodels 0.10.2

- Fix bug in predict() methods when factor levels differ between train
  and test datasets.
- Fix bug in PLNPCAfit S3 plot() method
- Some simplification in C++ code
- correction/changes in PLN likelihoods? + added constant terms in all
  likelihoods of all PLN models
- VEstep now available for all model of covariance in PLN (full,
  diagonal, spherical)

## PLNmodels 0.9.5 - minor release

CRAN release: 2020-01-27

- removed any use of rmarkdown::paged_table() in the vignettes
- added screenshot.force = FALSE, in knitr options in the vignettes

## PLNmodels 0.9.4 - minor release

CRAN release: 2020-01-14

- removing dependencies to bioconductor packages, too cumbersome to
  maintain on CRAN

## PLNmodels 0.9.3 - minor release

CRAN release: 2019-12-05

- correction in test to comply new class of matrix object

## PLNmodels 0.9.2.9002 - development version

- added the possibility for matrix of weights for the penalty in
  PLNnetworks

## PLNmodels 0.9.2

CRAN release: 2019-05-17

- various bug fixes

## PLNmodels 0.9.1

- Use nloptr to prepare CRAN release

## PLNmodels 0.8.2

- Enhancement in PLNLDA

## PLNmodels 0.8.1

- Preparing first CRAN release

## PLNmodels 0.7.0.1

- Added a `NEWS.md` file to track changes to the package.
