# Changelog

## PLNmodels (development version)

### Breaking changes in network fits

The defaults of
[`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md),
[`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md)
and [`ZIPLN()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN.md)
with a sparse covariance have changed: penalty paths, criteria and
selected models differ from version 1.3.2.

- **The l1 penalty now applies on the correlation scale** (new
  `penalty_scale = "correlation"`, the graphical Lasso on residual
  correlations of Rothman, Bickel, Levina and Zhu, 2008). On the
  covariance scale, species with a large latent variance had nearly free
  edges and turned into artificial hubs; networks are now recovered much
  better. **Penalties change meaning**: they lie between 0 and 1, a
  penalty of 1 or more giving the empty network.
- **Penalties given explicitly** through `penalties =` while
  `penalty_scale` is left to its default: values of at most 1 are taken
  on the correlation scale (with a message, once per session); values
  above 1 are taken as covariance-scale penalties and converted, with a
  warning (in
  [`ZIPLN_param()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN_param.md),
  a `penalty` above 1 gives an empty network, with a warning). Setting
  `penalty_scale` explicitly silences these messages.
- **The latent means of degenerate species are bounded** (new
  `latent_floor = 1e-3`, see “Degenerate species” below). A fit without
  degenerate species is unchanged.
- **The diagonal of the precision matrix is no longer penalized**
  (`penalize_diagonal = FALSE`), and
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
  starts from a diagonal inception (`inception_cov = "diagonal"`):
  penalty paths now start from the empty network.
- **On the correlation scale, the scale of the penalty is set once per
  fit**, from the residual covariance at its start (that of the previous
  fit along the path), instead of being recomputed at every iteration
  ([\#203](https://github.com/pln-team/PLNmodels/issues/203)). The
  alternating optimization then maximizes a fixed criterion instead of
  looking for a fixed point: it is monotone, up to the latent floor. In
  simulations with a known network, the networks are the same, and the
  fits of
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
  take half as many iterations, and half the time.
- `$pen_loglik` is now the criterion actually maximized,
  `loglik - n/2 * sum(abs(rho * Omega))` with `rho` the penalty matrix
  (weights and scale included); its values change. The outer loop of
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
  tests its convergence on this criterion, recorded along the
  iterations, with the opposite sign, in `$optim_par$pen_objective`.

**To get the former behavior back:**

``` r

PLNnetwork_param(penalty_scale = "covariance", latent_floor = NULL,
                 penalize_diagonal = TRUE, inception_cov = "full")
```

(likewise in
[`ZIPLNnetwork_param()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork_param.md)
and
[`ZIPLN_param()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN_param.md),
without `inception_cov`). Fits are then close to those of 1.3.2, not
identical, since the graphical Lasso has changed too.

### Breaking changes in the optimization of PLN models

- **[`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md) now
  uses the `"builtin"` backend by default** (it used `"nlopt"`), with
  new defaults shared by
  [`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md),
  [`PLNLDA()`](https://pln-team.github.io/PLNmodels/reference/PLNLDA.md),
  the components of
  [`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md)
  and
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md):
  SQUAREM acceleration of the EM loop (`accelerate = TRUE`), loose VE
  steps (`ftol_in = 1e-4`), `ftol_em = 1e-7`, `maxit_em = 1000`, and
  convergence tests on the bound including its constant term
  (`objective_constant = TRUE`). With `covariance = "fixed"`, the VE
  step uses conjugate gradients (`cg_max = 5`). Fits reach a better
  bound in the same time or faster, markedly so on large data sets. **To
  get the former behavior back:** `PLN_param(backend = "nlopt")`, or,
  for the builtin backend,
  `config_optim = list(accelerate = FALSE, objective_constant = FALSE, ftol_in = 1e-8, ftol_em = 1e-8, maxit_em = 200)`.
- **The outer loops of
  [`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md)
  and
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
  have their own controls, `ftol_out` and `maxit_out`** (defaults 1e-3
  and 50 for
  [`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md),
  1e-5 and 20 for
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)).
  They used `ftol_em` and `maxit_em`, which the mixture components and
  the inception of
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
  shared, so that these stopped far from convergence; they now have the
  defaults of
  [`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md).
  [`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md)
  is faster and better.
- **The VE step of the builtin backend is preconditioned in two levels**
  (new `coarse = TRUE` in `config_optim` of
  [`PLN_param()`](https://pln-team.github.io/PLNmodels/reference/PLN_param.md)):
  the Newton step is corrected exactly in the directions of the
  regression coefficients, along which the former step stalled on small
  counts. Fits reach a better bound, often faster (e.g. twice as fast on
  large single-cell data). Also in
  [`PLNLDA_param()`](https://pln-team.github.io/PLNmodels/reference/PLNLDA_param.md)
  and
  [`PLNmixture_param()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture_param.md);
  `config_optim = list(coarse = FALSE)` gives the former step. Not used
  by
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md).
- **`maxit_ve` now has an effect in
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)**
  (builtin backend): it caps the Newton steps of the VE step at fixed
  `Omega`, which used to run to convergence. Selected networks may
  differ; in simulations they are recovered as well as before.

### Fitting ZIPLN models

The defaults of
[`ZIPLN()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN.md)
change; fits are better, and differ from version 1.3.2.

- **Two starting points** (new `init = "best"` in
  [`ZIPLN_param()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN_param.md)
  and
  [`ZIPLNnetwork_param()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork_param.md)):
  the former one (`init = "lm"`) and a new one fitted on the positive
  counts (`init = "positive"`, see
  [`compute_ZIPLN_starting_point()`](https://pln-team.github.io/PLNmodels/reference/compute_ZIPLN_starting_point.md));
  the best bound is kept. This matters with abundant species and true
  zero inflation, where the former starting point underestimated the
  zero inflation. The second fit is abandoned early when it cannot win.
  Fitting may take up to twice as long; `init = "lm"` gives the former
  behavior. The starting point kept is in `$optim_par$init`.
- **The outer loop is accelerated by SQUAREM** (`accelerate = TRUE`, not
  used for sparse fits), and the default `maxit_out` of the builtin
  backend goes from 200 to 500: the former defaults often stopped before
  convergence on large data sets.
- **The VE step is a truncated Newton method** (builtin backend;
  `cg_max = 5`, new), and the default `ftol_in` goes from 1e-8 to 1e-6,
  tested on the bound with its constant term, and preconditioned in two
  levels as in
  [`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md)
  (`coarse = TRUE`, new). Better, and mostly faster;
  `cg_max = 1, ftol_in = 1e-8, coarse = FALSE` gives the former VE step.
  Not used with a sparse covariance nor in
  [`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md).
- **The argument `zi` is always validated**
  ([\#204](https://github.com/pln-team/PLNmodels/issues/204)): an
  invalid value is an error, even when the formula has a zero-inflation
  part (`Y ~ X | X0`). In the latter case the zero inflation depends on
  the covariates of that part (model `"covar"`, see `$zi_model`) and
  `zi` is ignored, now with a message when it is set. Same in
  [`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md).

### PLNPCA: builtin backend by default

- **[`PLNPCA()`](https://pln-team.github.io/PLNmodels/reference/PLNPCA.md)
  now uses the `"builtin"` backend by default** (it used `"nlopt"`). On
  the benchmark data sets, it reaches a higher bound than `"nlopt"` at
  22 ranks out of 24, in about half the time on small and moderate data
  and in a similar time on large data; at some ranks it can still stop
  in a poorer basin than `"nlopt"`. Fits differ from version 1.3.2. **To
  get the former behavior back:** `PLNPCA_param(backend = "nlopt")`.
- **The trust region of the `"builtin"` backend is preconditioned by
  species blocks** (new `precond = "block"` in `config_optim`): the
  blocks of the Hessian in `(B, C)` for each species, instead of its
  diagonal (`precond = "jacobi"`, the former behavior). About half as
  many outer iterations; better bounds on most data sets, and fits about
  1.6 to 1.8 times as fast on small and moderate data. The VE step at a
  trial point starts from its first-order prediction.
- **Bug fix: the trust region of the `"builtin"` backend could
  collapse** (data sets with degenerate species, e.g. mollusk), stopping
  hundreds of units of the bound below `"nlopt"`: the fixed-point update
  of the latent variances in the VE step could increase the objective.
  It is now safeguarded.
- **Bug fix: `$project()` of a `PLNPCAfit` failed** when given a control
  with the `"builtin"` backend (now the default): the VE step, that of
  `"nlopt"` for every backend, received the configuration of the builtin
  backend.

### Degenerate species and structural zeros

- A species often absent but abundant when present may have its latent
  means sent to minus infinity: its latent variance blows up, and in a
  network fit it becomes connected to most of the others.
  [`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md),
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md),
  [`ZIPLN()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN.md)
  and
  [`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md)
  now warn about such species (latent variance above 100, set by
  `options(PLNmodels.latent_variance_threshold = )`), listed in the new
  field `$degenerate_species`.
- In network fits, these species are kept in check by `latent_floor`
  (new, `1e-3` by default, `NULL` to remove it), which bounds their
  variational means from below once they cross the threshold, along the
  whole penalty path. The bounded species are in `$floored_species`.
- **New `structural_zeros(counts, covariates)`** finds the species
  absent from all the samples of a level of a factor covariate while
  present elsewhere.
  [`prepare_data()`](https://pln-team.github.io/PLNmodels/reference/prepare_data.md)
  reports them in a message, without removing anything.

### Robustness of network fits ([\#180](https://github.com/pln-team/PLNmodels/issues/180), [\#184](https://github.com/pln-team/PLNmodels/issues/184))

- **[`graphical_lasso()`](https://pln-team.github.io/PLNmodels/reference/graphical_lasso.md)
  is more robust**: it solves the problem scaled to a unit diagonal (an
  exact change of variables), which converges in a few sweeps where the
  unscaled solver stalled on covariances whose variances span orders of
  magnitude, and always returns a positive definite `wi` (new `shift`
  component). Results are unchanged on ordinary input.
- **A failure along the penalty path no longer stops
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)**:
  the fit concerned is marked as failed (`NA` criteria, reason in
  `$optim_par$failure`) and
  [`getBestModel()`](https://pln-team.github.io/PLNmodels/reference/getBestModel.md)
  skips it, with a warning.
  [`ZIPLN()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN.md)
  stops on the best iterate when the objective becomes non-finite
  instead of failing.
- A matrix of penalty weights that leaves no entry to penalize now stops
  with an explicit message.

### Uncertainty of the regression coefficients

- **Variances are computed after the fit, on demand**:
  [`standard_error()`](https://pln-team.github.io/PLNmodels/reference/standard_error.md),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html) and the new tests
  compute the estimator requested the first time, then keep it in the
  fit (also `$compute_variance()`).
  [`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md) still
  computes none by default; `config_post` still computes them at fitting
  time.
- **The sandwich estimator of the variance of `B` is now exact**
  (`standard_error(type = "sandwich")`, the default). It used to neglect
  the cross terms between `B` and the covariance parameters, which
  underestimates the variance of the intercepts when counts are low. It
  accounts for the observation weights and, with
  `covariance = "genpop"`, for the estimation of `sigma2` and `rho`.
  When the number of species is not small compared to the number of
  samples, the sandwich underestimates the variance: prefer the
  jackknife.
- **The jackknife starts each fit from the full one**, which makes it
  much faster.
- The exact sandwich with a full covariance needs 2 to 4 times fewer
  iterations on small counts (better preconditioned conjugate
  gradients).
- **New [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`test_coefficients()`](https://pln-team.github.io/PLNmodels/reference/test_coefficients.md)
  and
  [`test_covariates()`](https://pln-team.github.io/PLNmodels/reference/test_coefficients.md)**:
  Wald confidence intervals and tests for the entries of `B`, and, for
  each covariate, a test of its nullity for all species, combining the
  per-species tests (Simes by default, Bonferroni or Cauchy). Species
  observed in fewer than 10 samples are left out of the combined tests
  (`min_nonzero`): no variance estimator is reliable for them.
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) and these functions take
  an `estimator` argument (sandwich, jackknife, bootstrap…).
- **`variational_var = TRUE` is deprecated**: the variational Fisher
  information severely underestimates the variance of `B`.

### Bug fixes

- [`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md)
  failed when given its initial clusterings (`init_cl` as a list of
  clusterings in
  [`PLNmixture_param()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture_param.md));
  they are now used.
- The VE step of the builtin backend
  ([`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md),
  [`ZIPLN()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN.md))
  ran to its maximal number of iterations from a point where the bound
  overflows, such as a point extrapolated by SQUAREM (then rejected): it
  now stops at once.
- The variance-covariance matrix of `B` estimated by the jackknife
  (`attr(coef(fit), "vcov_jackknife")`) lacked the factor
  `(n - 1)^2 / n`: it was about `n` times too small. Its diagonal now
  matches `standard_error(type = "jackknife")`.
- The variational variance of the off-diagonal entries of `Omega`
  (`variational_var = TRUE`) was `2 Omega_kk Omega_ll / n`, which
  ignores the symmetry of `Omega`; it is now
  `(Omega_kk Omega_ll + Omega_kl^2) / n`. The diagonal is unchanged.
- [`ZIPLN()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN.md)
  (builtin backend) reported an objective inconsistent with its
  parameters and could settle far from the optimum, on data with many
  zeros ([\#186](https://github.com/pln-team/PLNmodels/issues/186)).
- The outer loop of
  [`ZIPLN()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN.md)
  took any increase of the objective for convergence
  ([\#185](https://github.com/pln-team/PLNmodels/issues/185)); the best
  iterate is now returned. Same fix in the VE step of
  [`predict()`](https://rdrr.io/r/stats/predict.html).
- [`ZIPLN()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN.md)
  and
  [`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md)
  accept a formula stored in a variable
  ([\#187](https://github.com/pln-team/PLNmodels/issues/187)).
- Offsets are robust to sparse and empty counts
  ([\#188](https://github.com/pln-team/PLNmodels/issues/188)):
  `offset_rle()` only uses species with a positive geometric mean,
  `offset_css()` falls back to TSS only for the samples that need it,
  and
  [`compute_offset()`](https://pln-team.github.io/PLNmodels/reference/compute_offset.md)
  returns `NA`, with a warning, for empty samples.
- Jackknife and bootstrap variance estimates failed with a fixed or
  `"genpop"` covariance; they now work, also in
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md).
- [`stability_selection()`](https://pln-team.github.io/PLNmodels/reference/stability_selection.md)
  now refits the subsamples with the settings of the collection.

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
