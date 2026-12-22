# Control of PLNPCA fit

Helper to define list of parameters to control the PLNPCA fit. All
arguments have defaults.

## Usage

``` r
PLNPCA_param(
  backend = c("builtin", "nlopt", "torch"),
  trace = 1,
  config_optim = list(),
  config_post = list(),
  inception = NULL,
  init_method = c("LM", "GLM", "EM"),
  init_niter = 5L,
  sequential = FALSE
)
```

## Arguments

- backend:

  optimization backend, either `"builtin"` (default), `"nlopt"` or
  `"torch"` (experimental, not recommended). The `"builtin"` backend
  profiles out the variational parameters `(M, S)` and optimizes the
  loadings and regression coefficients `(B, C)` by a trust-region Newton
  method. It usually reaches a higher variational bound than `"nlopt"`,
  whose conservative steps can still find a better optimum at some
  ranks.

- trace:

  a integer for verbosity.

- config_optim:

  a list for controlling the optimizer, specific to each backend. See
  details

- config_post:

  a list for controlling the post-treatments (optional bootstrap,
  jackknife, R2, etc.). See details

- inception:

  an optional pre-fitted
  [`PLNfit`](https://pln-team.github.io/PLNmodels/reference/PLNfit.md)
  object, e.g. `PLN(formula, data)`: the starting point of all ranks is
  then computed from its variational means. The best starting point for
  large ranks, at the cost of a full PLN fit.

- init_method:

  character: how the starting point shared by all ranks is computed.

  - `"LM"` (default): multivariate linear model on the log-transformed
    counts.

  - `"GLM"`: p independent Poisson GLMs, rarely better than `"LM"` here.

  - `"EM"`: a few iterations (`init_niter`) of a full PLN model; better
    for large ranks, but can hurt small ones.

  Ignored when `inception` is given.

- init_niter:

  integer: number of PLN iterations when `init_method = "EM"`. Default
  is 5; too many iterations degrade the small ranks.

- sequential:

  logical. If `TRUE`, ranks are fitted in ascending order, each model
  being started from the previous rank (no parallel fitting across
  ranks). Default is `FALSE`.

## Value

list of parameters configuring the fit.

## Details

The list `config_optim` controls the optimizer. The entries of the
`"nlopt"` and `"torch"` backends are described in
[`PLN_param()`](https://pln-team.github.io/PLNmodels/reference/PLN_param.md).
Those of the `"builtin"` backend are

- "maxit_out" maximal number of trust-region iterations. Default is 150.
  On large data the trust region converges slowly but keeps improving
  the bound: raise it for the best bound of the higher ranks

- "ftol_out" stop when the objective changes by less than ftol_out
  (relative). Default is 1e-8

- "gtol" stop when the gradient falls below gtol times its initial
  value. Default is 1e-3

- "cg_maxit" maximal number of conjugate gradient iterations per
  trust-region step. Default is 8

- "precond" preconditioner of the conjugate gradients: "block" (default,
  species blocks of the Hessian) or "jacobi" (its diagonal)
