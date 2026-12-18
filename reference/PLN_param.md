# Control of a PLN fit

Helper to define list of parameters to control the PLN fit. All
arguments have defaults.

## Usage

``` r
PLN_param(
  backend = c("builtin", "nlopt", "torch"),
  trace = 1,
  covariance = c("full", "diagonal", "spherical", "fixed", "genpop"),
  Omega = NULL,
  C = NULL,
  config_post = list(),
  config_optim = list(),
  inception = NULL,
  init_method = c("LM", "GLM")
)
```

## Arguments

- backend:

  optimization backend, either `"builtin"` (default), `"nlopt"` or
  `"torch"`. `"builtin"` is the built-in Newton optimizer: EM loop
  accelerated by SQUAREM, VE steps by Newton on the variational means
  and log-variances, convergence tests on the bound with its constants
  (see details). Since version 1.4.0 it reaches a better bound than
  `"nlopt"` on every benchmark data set, in about the same time (and
  much better on large data sets: +235 on a data set with n = 880 and p
  = 259 with full covariance). `"nlopt"` (CCSAQ, with
  `config_optim$profiled = TRUE`), the default until version 1.3.2,
  optimizes the variational parameters jointly with B and Omega
  profiled. `"torch"` is **experimental**: it may converge to suboptimal
  solutions or fail on some datasets.

- trace:

  a integer for verbosity.

- covariance:

  character setting the model for the covariance matrix. Either "full",
  "diagonal", "spherical", "fixed" or "genpop". Default is "full".

- Omega:

  precision matrix of the latent variables. Inverse of Sigma. Must be
  specified if `covariance` is "fixed"

- C:

  a fixed p x p correlation matrix (e.g. a genetic relationship matrix).
  Must be specified if `covariance` is "genpop": the residual covariance
  is then modeled as `Sigma = sigma2 * (rho * C + (1 - rho) * I)`, with
  `sigma2` and `rho` estimated.

- config_post:

  a list for controlling the post-treatments (optional bootstrap,
  jackknife, R2, etc.). See details

- config_optim:

  a list for controlling the optimizer, specific to each backend. See
  details

- inception:

  Set up the parameters initialization: by default, the model is
  initialized with a multivariate linear model applied on
  log-transformed data, and with the same formula as the one provided by
  the user. However, the user can provide a PLNfit (typically obtained
  from a previous fit), which sometimes speeds up the inference.

- init_method:

  character: strategy for the starting-point computation (ignored when
  `inception` is a PLNfit). Either `"LM"` (default) or `"GLM"` (p
  independent Poisson GLMs, better for complex or unbalanced designs).
  See
  [`compute_PLN_starting_point()`](https://pln-team.github.io/PLNmodels/reference/compute_PLN_starting_point.md).

## Value

list of parameters configuring the fit.

## Details

The list of parameters `config_optim` controls the optimizers. When
"nlopt" is chosen the following entries are relevant

- "algorithm" the optimization method used by NLOPT among LD type, e.g.
  "CCSAQ", "MMA", "LBFGS". See NLOPT documentation for further details.
  Default is "CCSAQ".

- "maxeval" stop when the number of iteration exceeds maxeval. Default
  is 10000

- "ftol_rel" stop when an optimization step changes the objective
  function by less than ftol multiplied by the absolute value of the
  parameter. Default is 1e-8

- "xtol_rel" stop when an optimization step changes every parameters by
  less than xtol multiplied by the absolute value of the parameter.
  Default is 1e-6

- "ftol_abs" stop when an optimization step changes the objective
  function by less than ftol_abs. Default is 0.0 (disabled)

- "xtol_abs" stop when an optimization step changes every parameters by
  less than xtol_abs. Default is 0.0 (disabled)

- "maxtime" stop when the optimization time (in seconds) exceeds
  maxtime. Default is -1 (disabled)

- "profiled" (full covariance only) if TRUE, profile both B and Omega at
  every nlopt evaluation instead of running an EM loop (Omega fixed for
  the duration of each inner nlopt solve, B profiled in closed form at
  every evaluation). Despite the extra `O(n*p^2 + p^3)` cost per
  evaluation, benchmarks found it consistently faster than the EM loop
  (and with a slightly better loglik) across a range of problem sizes.
  Default is TRUE; set to FALSE to recover the EM loop.

When "torch" backend is used (only for PLN and PLNLDA for now), the
following entries are relevant:

- "algorithm" the optimizer used by torch among RPROP (default),
  RMSPROP, ADAM and ADAGRAD

- "maxeval" stop when the number of iteration exceeds maxeval. Default
  is 10 000

- "numepoch" stop training once this number of epochs exceeds numepoch.
  Set to -1 to enable infinite training. Default is 1 000

- "num_batch" number of batches to use during training. Defaults to 1
  (use full dataset at each epoch)

- "ftol_rel" stop when an optimization step changes the objective
  function by less than ftol multiplied by the absolute value of the
  parameter. Default is 1e-8

- "xtol_rel" stop when an optimization step changes every parameters by
  less than xtol multiplied by the absolute value of the parameter.
  Default is 1e-6

- "lr" learning rate. Default is 0.1.

- "momentum" momentum factor. Default is 0 (no momentum). Only used in
  RMSPROP

- "weight_decay" Weight decay penalty. Default is 0 (no decay). Not used
  in RPROP

- "step_sizes" pair of minimal (default: 1e-6) and maximal (default: 50)
  allowed step sizes. Only used in RPROP

- "etas" pair of multiplicative increase and decrease factors. Default
  is (0.5, 1.2). Only used in RPROP

- "centered" if TRUE, compute the centered RMSProp where the gradient is
  normalized by an estimation of its variance weight_decay (L2 penalty).
  Default to FALSE. Only used in RMSPROP

When "builtin" backend is used, the following entries are relevant
(defaults of
[`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md),
[`PLNLDA()`](https://pln-team.github.io/PLNmodels/reference/PLNLDA.md),
and of the PLN fits within
[`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md)
and
[`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md))

- "maxeval" stop a VE step when its number of Newton steps exceeds
  maxeval. Default is 10000

- "ftol_in" stop a VE step of the EM loop when the objective changes by
  less than ftol_in (relative). Default is 1e-4: the VE steps need not
  be precise within the EM loop. A VE step solved on its own (fixed
  covariance, predictions) stops at the tighter of ftol_in and ftol_em

- "maxit_em" stop the EM loop when the number of EM iterations exceeds
  maxit_em. Default is 1000

- "ftol_em" stop the EM loop when the ELBO changes by less than ftol_em
  (relative). Default is 1e-7

- "accelerate" if TRUE, accelerate the EM loop by SQUAREM (Varadhan and
  Roland, 2008): two EM iterations, then an extrapolated point, kept
  when it does better. The EM loop of the PLN model converges linearly,
  slowly when the latent means of small counts are poorly determined.
  Default is TRUE

- "objective_constant" if TRUE, the relative convergence tests are made
  on the bound with its constant term, \\\sum_i w_i \sum_j
  \log(Y\_{ij}!)\\, which the objectives of the optimizers omit. On
  large counts this term dominates them, and the relative tests are then
  much looser than they read. Default is TRUE (this entry also applies
  to the "nlopt" backend, where it is FALSE by default)

- "cg_max" maximal number of conjugate gradient iterations of the Newton
  step of the VE step. With 1, the Newton step is computed cell-wise,
  ignoring the coupling of the variational means through Omega and the
  covariates; above 1, it is a truncated Newton step computed by
  conjugate gradients preconditioned by the cell-wise step. Default is
  1, and 5 with `covariance = "fixed"`, where the VE step is the whole
  optimization

- "cg_tol" relative tolerance of the conjugate gradients. Default is 0.1

- "coarse" if TRUE, the Newton step of the VE step is preconditioned in
  two levels: the cell-wise step, corrected exactly in the directions of
  the regression coefficients B (one small d x d system per species, no
  product by Omega). Along these directions the cell-wise step only
  moves B by a fraction A / (A + diag(Omega)) of its Newton step, which
  stalls on small counts. With `cg_max = 1`, the step is then this
  two-level correction of the cell-wise step; above 1, it preconditions
  the conjugate gradients. Default is TRUE in `PLN_param()`,
  [`PLNLDA_param()`](https://pln-team.github.io/PLNmodels/reference/PLNLDA_param.md)
  and
  [`PLNmixture_param()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture_param.md),
  FALSE in
  [`PLNnetwork_param()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork_param.md)

- "ridge_kappa", "ridge_xi" a ridge penalty on the regression
  coefficients, \\-\frac12 \mathrm{tr}((B - \xi)^\top K (B - \xi)
  \Omega)\\ with \\K = \mathrm{diag}(\kappa)\\: "ridge_kappa" is
  \\\kappa\\, a weight per covariate (or one for all), "ridge_xi" the d
  x p matrix \\\xi\\ towards which B is shrunk (zero by default). It
  gives a finite estimate to the coefficient of a species absent from a
  level of a factor. The bound (loglik) is reported without the penalty.
  Builtin backend only; default is no penalty.

The list of parameters `config_post` controls the post-treatment
processing (for most `PLN*()` functions), with the following entries
(defaults may vary depending on the specific function, check
`config_post_default_*` for defaults values):

- jackknife boolean indicating whether jackknife should be performed to
  evaluate bias and variance of the model parameters. Default is FALSE.

- bootstrap integer indicating the number of bootstrap resamples
  generated to evaluate the variance of the model parameters. Default is
  0 (inactivated).

- variational_var boolean indicating whether the variational Fisher
  information matrix should be computed to estimate the variance of the
  model parameters. Deprecated: it severely underestimates the variance
  of B (use `sandwich_var`). Default is FALSE.

- sandwich_var boolean indicating whether the sandwich estimator of the
  variance of B should be computed. Default is FALSE.

None of these estimators of the variance is needed at fitting time:
[`standard_error()`](https://pln-team.github.io/PLNmodels/reference/standard_error.md),
[`vcov.PLNfit()`](https://pln-team.github.io/PLNmodels/reference/vcov.PLNfit.md),
[`confint.PLNfit()`](https://pln-team.github.io/PLNmodels/reference/confint.PLNfit.md)
and
[`test_coefficients()`](https://pln-team.github.io/PLNmodels/reference/test_coefficients.md)
compute the one requested when it is missing.

- rsquared boolean indicating whether approximation of R2 based on
  deviance should be computed. Default is TRUE
