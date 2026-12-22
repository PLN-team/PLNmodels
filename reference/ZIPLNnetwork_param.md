# Control of ZIPLNnetwork fit

Helper to define list of parameters to control the ZIPLNnetwork fit. All
arguments have defaults.

## Usage

``` r
ZIPLNnetwork_param(
  backend = c("builtin", "nlopt"),
  inception_cov = c("full", "spherical", "diagonal"),
  trace = 1,
  n_penalties = 30,
  min_ratio = 0.1,
  penalize_diagonal = FALSE,
  penalty_weights = NULL,
  penalty_scale = c("correlation", "covariance"),
  latent_floor = 0.001,
  config_optim = list(),
  inception = NULL,
  init = c("best", "lm", "positive")
)
```

## Arguments

- backend:

  optimization backend, either `"builtin"` (default, cell-wise Newton
  step on (M,\\\psi\\) with R updated in closed form, combined with the
  partial E-step `maxit_ve = 1`) or `"nlopt"` (CCSAQ). `"builtin"`
  consistently finds a better ELBO across the penalty path at the cost
  of being slower.

- inception_cov:

  Covariance structure used for the inception ZIPLN, which starts the
  penalty path and sets its top: `"full"` (default), `"diagonal"` or
  `"spherical"`. The top of the grid of penalties is computed as in
  [`PLNnetwork_param()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork_param.md).
  Unlike for
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md),
  a full inception is the default: a diagonal one makes the top of the
  path exactly the empty network, but was found to lead to a lower BIC
  along the path, at a higher cost.

- trace:

  a integer for verbosity.

- n_penalties:

  an integer that specifies the number of values for the penalty grid
  when internally generated. Ignored when penalties is non `NULL`

- min_ratio:

  the penalty grid ranges from the minimal value that produces a sparse
  to this value multiplied by `min_ratio`. Default is 0.1.

- penalize_diagonal:

  boolean: should the diagonal terms be penalized in the
  graphical-Lasso? Default is `FALSE`. Penalizing the diagonal inflates
  the latent variances, which may then diverge along the path, the
  network never becoming empty.

- penalty_weights:

  either a single or a list of p x p matrix of weights (default: all
  weights equal to 1) to adapt the amount of shrinkage to each pairs of
  node. Must be symmetric with positive values.

- penalty_scale:

  character, the scale on which the l1 penalty applies. `"correlation"`
  (default) applies the graphical-Lasso to the residual *correlation*
  matrix (Rothman et al., 2008): the penalties are dimensionless,
  between 0 and 1, and the network does not depend on the scale of the
  latent variables. `"covariance"`, the only behavior until version
  1.3.2, penalizes the entries of the precision matrix as they are: a
  species with a large latent variance then has nearly free edges, and
  becomes a hub. See the section on the scale of the penalty.

- latent_floor:

  a positive number \\\epsilon\\ (default `1e-3`), or `NULL` for no
  floor: a floor on the variational means of the degenerate species,
  often absent but abundant when present, whose latent variances
  diverge. As soon as the latent variance of a species exceeds a
  threshold during the optimization, its variational means are kept such
  that \\\exp(O + M) \geq \epsilon\\, in this fit and in the following
  ones along the penalty path. The species concerned are in the field
  `floored_species` of the fits. The floor restricts the variational
  family, not the model, and leaves a fit without degenerate species as
  it is. The threshold is `floor_threshold` (an entry of `config_optim`)
  in
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md),
  and that of the field `degenerate_species` of the fits (see
  `options(PLNmodels.latent_variance_threshold = )`) in
  [`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md)
  and
  [`ZIPLN()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN.md).

- config_optim:

  a list for controlling the optimizer, specific to each backend. See
  details

- inception:

  an optional
  [`ZIPLNfit`](https://pln-team.github.io/PLNmodels/reference/ZIPLNfit.md),
  used as the inception of the penalty path instead of a fit with
  `inception_cov`.

- init:

  starting point of the inception, see
  [`ZIPLN_param()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN_param.md).

## Value

list of parameters configuring the fit.

## Details

See
[`PLNnetwork_param()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork_param.md)
for a full description of the optimization parameters. Note that some
defaults values are different than those used in
[`PLNnetwork_param()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork_param.md):

- "ftol_out" (outer loop convergence tolerance the objective function)
  is set by default to 1e-6

- "maxit_out" (max number of iterations for the outer loop) is set by
  default to 200

- the latent floor applies above the threshold of the field
  `degenerate_species` (100), not above `floor_threshold` (see
  `latent_floor`)

The scale of the penalty, its ratchet and the refits are those of
[`PLNnetwork_param()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork_param.md)
(section "Scale of the penalty"): each fit maximizes `pen_loglik` at a
fixed scale, but this scale depends on the fits before along the path.

## References

Rothman, A. J., Bickel, P. J., Levina, E. and Zhu, J. (2008). Sparse
permutation invariant covariance estimation. *Electronic Journal of
Statistics*, 2, 494–515.
[doi:10.1214/08-EJS176](https://doi.org/10.1214/08-EJS176)

## See also

[`PLNnetwork_param()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork_param.md)
and
[`PLN_param()`](https://pln-team.github.io/PLNmodels/reference/PLN_param.md)
