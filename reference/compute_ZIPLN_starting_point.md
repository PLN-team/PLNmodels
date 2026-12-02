# Helper function for ZIPLN initialization.

Fast starting points for ZIPLN, which mostly differ in how they explain
the zeros.

- `"lm"`: one multivariate `lm.fit` of `log((1 + Y) / exp(O))` on `X`,
  zeros included. `R` is set to the empirical zero rate of each species
  on its zero counts. The zeros are mostly explained by the
  Poisson-lognormal component.

- `"positive"`: `B` and the latent variances are estimated species by
  species on the positive counts only (as in a hurdle model), and
  `M = XB` on the zeros. `R` is the posterior probability of a
  structural zero under a Poisson-lognormal model with these parameters,
  the zero-inflation rate of each species being matched on its observed
  rate of zeros. The zeros are mostly explained by the zero-inflation
  component.

The two can lead to different local optima of the variational bound,
which is why
[`ZIPLN()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN.md)
tries both by default (see `init` in
[`ZIPLN_param()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN_param.md)).

## Usage

``` r
compute_ZIPLN_starting_point(
  Y,
  X,
  X0,
  O,
  w = NULL,
  method = c("lm", "positive")
)
```

## Arguments

- Y:

  Response count matrix (n × p)

- X:

  Design matrix for the PLN component (n × d)

- X0:

  Design matrix for the ZI component (n × d0, empty `matrix(NA,0,0)`
  when unused)

- O:

  Offset matrix in log-scale (n × p)

- w:

  Weight vector of length n (defaults to uniform weights)

- method:

  character: either `"lm"` (default) or `"positive"`, see the
  description.

## Value

Named list: `B` (d × p), `M` (n × p), `S2` (n × p), `R` (n × p), `B0`
(d0 × p)
