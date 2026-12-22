# Optimization methods in PLNmodels

All the models in **PLNmodels** are fitted by *variational inference*:
each one maximizes a tractable lower bound of an otherwise intractable
log-likelihood. This document describes, model by model, **which
optimizer is used** and, for the home-made `"builtin"` backend, **the
mathematical principles** behind it.

## 1 The common variational framework

Every model shares the same Poisson log-normal core. For a count matrix
$`\mathbf Y \in \mathbb N^{n\times p}`$, offsets $`\mathbf O`$ and
covariates $`\mathbf X`$, the latent Gaussian vectors
$`\mathbf Z_i \sim \mathcal N(\mathbf x_i^\top\mathbf B,\, \boldsymbol\Sigma)`$
drive Poisson emissions
$`Y_{ij}\,|\,Z_{ij}\sim\mathcal P(\exp(O_{ij}+Z_{ij}))`$.

Because the marginal likelihood integrates out $`\mathbf Z`$, inference
maximizes a **variational lower bound** (the ELBO) obtained with a
factorized Gaussian approximation
$`q(\mathbf Z_i)=\mathcal N(\mathbf x_i^\top\mathbf B+\mathbf m_i,\ \mathrm{diag}(\mathbf s_i^2))`$.
Writing $`\boldsymbol\Omega=\boldsymbol\Sigma^{-1}`$,
$`\mathbf A=\exp(\mathbf O+\mathbf X\mathbf B+\mathbf M+\tfrac12\mathbf S^2)`$
and $`\mathbf Z=\mathbf O+\mathbf X\mathbf B+\mathbf M`$, the bound
reads

``` math
J(\mathbf B,\boldsymbol\Omega,\mathbf M,\mathbf S^2)=
\sum_{ij}\Big(Y_{ij}Z_{ij}-A_{ij}+\tfrac12\log S^2_{ij}\Big)
-\tfrac12\sum_i\Big(\mathbf m_i^\top\boldsymbol\Omega\,\mathbf m_i+\mathrm{tr}(\mathrm{diag}(\mathbf s_i^2)\boldsymbol\Omega)\Big)
+\tfrac{n}{2}\log\det\boldsymbol\Omega + \text{cst}.
```

The **variational parameters** are the means $`\mathbf M`$ and variances
$`\mathbf S^2`$ (one pair per observation and per latent dimension); the
**model parameters** are the regression coefficients $`\mathbf B`$ and
the covariance structure $`\boldsymbol\Sigma`$ (or
$`\boldsymbol\Omega`$). Optimization alternates a **VE-step** (update
$`\mathbf M,\mathbf S^2`$ at fixed model parameters) with an **M-step**
(update $`\mathbf B,\boldsymbol\Sigma`$), until the ELBO stabilizes. The
different models change *what structure is imposed* on
$`\boldsymbol\Sigma`$ (or on the emission), not this general scheme.
Throughout, the variances are optimized in the unconstrained
parametrization $`\boldsymbol\psi=\log\mathbf S^2`$.

**Missing counts.** A count $`Y_{ij}`$ missing at random is left out of
the Poisson part of the bound, while the latent vector $`\mathbf Z_i`$
stays complete: with a mask $`W_{ij}\in\{0,1\}`$ (0 on the missing
cells), $`\mathbf A`$ is replaced by $`\mathbf W\odot\mathbf A`$ (and
$`Y_{ij}`$ by 0) in every expression of the bound, of its gradient and
of its Hessian. The optimizers below are therefore unchanged: on a
missing cell, the variational mean and variance follow from
$`\boldsymbol\Omega`$ and the observed cells of the sample, and reduce
to the prior when $`\boldsymbol\Omega`$ is diagonal. In the
zero-inflated models, the probability of a structural zero of a missing
cell stays at its prior value. `PLNPCA` and the `torch` backend do not
handle missing counts yet.

## 2 Which optimizer for which model

Three backends are available, selected through the `backend` argument of
each `*_param()` helper:

- **`nlopt`** — a first-order solver from the NLOPT library (the *CCSAQ*
  conservative convex separable approximation). Robust and cheap per
  iteration but needs many iterations.
- **`builtin`** — the home-made *second-order* optimizer implemented
  directly in the package (the subject of §3). It uses the analytic
  Hessian of the bound.
- **`torch`** — automatic differentiation with first-order optimizers
  (Adam, RPROP, …). **Experimental**; typically reaches a lower bound
  than the other two.

| Model | Imposed structure | Backends | Default | builtin optimizer |
|----|----|----|----|----|
| `PLN` | $`\boldsymbol\Sigma`$ full / diagonal / spherical / fixed / genetic | builtin, nlopt, torch | **builtin** | joint Newton VE-step with a two-level preconditioner, EM loop accelerated by SQUAREM (§3.1) |
| `PLNLDA` | PLN with per-group means | (via `PLN`) | **builtin** | as `PLN` |
| `PLNPCA` | rank-$`q`$$`\boldsymbol\Sigma=\mathbf C\mathbf C^\top`$ | builtin, nlopt, torch | **builtin** | profiled trust-region Newton (§3.4) |
| `PLNnetwork` | sparse $`\boldsymbol\Omega`$ ($`\ell_1`$) | builtin, nlopt, torch | **builtin** | Newton VE + graphical-lasso M-step (§3.2) |
| `PLNmixture` | mixture of $`K`$ PLN | builtin, nlopt, torch | **builtin** | outer mixture-EM + per-component builtin (§3.5) |
| `ZIPLN` | zero-inflation + $`\boldsymbol\Sigma`$ structure | builtin, nlopt | **builtin** | Newton-CG VE-step on $`(\mathbf M,\boldsymbol\psi)`$ with a two-level preconditioner, $`\mathbf R`$ in closed form, outer loop accelerated by SQUAREM (§3.3) |
| `ZIPLNnetwork` | zero-inflation + sparse $`\boldsymbol\Omega`$ | builtin, nlopt | **builtin** | cell-wise Newton VE-step ($`\mathbf R`$ in closed form) + graphical-lasso M-step (§3.2, §3.3) |

The default is `builtin` everywhere. `PLN` and `PLNLDA` switched to
`builtin` in version 1.4.0, once its EM loop was accelerated (§3.1): it
then reaches a better bound than `nlopt` on every benchmark data set, in
the same total time. `PLNPCA` switched in the same version, once its
trust region was preconditioned by species blocks (§3.4).

## 3 The `builtin` backend: mathematical principles

The common thread is that the **VE-step is concave and separable**,
which makes it an ideal target for Newton’s method with a cheaply
invertible Hessian; the M-steps are then either closed-form or a small
convex problem.

### 3.1 PLN and its covariance variants — joint coordinate Newton

At fixed $`(\mathbf B,\boldsymbol\Omega)`$ the bound decouples across
observations, and for each observation the pair
$`(\mathbf m_i,\boldsymbol\psi_i)`$ is updated by a **Newton step that
is joint in $`(m,\psi)`$ but diagonal across the $`p`$ coordinates**.
Per entry $`(i,j)`$ the gradient of the objective minimized, $`-J`$, is

``` math
-\partial_{m}J = (\mathbf M\boldsymbol\Omega)_{ij}+A_{ij}-Y_{ij},
\qquad
-\partial_{\psi}J = \tfrac12\big(A_{ij}S^2_{ij}+\omega_{jj}S^2_{ij}-1\big),
```

and the $`2\times2`$ block of its Hessian, using
$`\omega_{jj}=\Omega_{jj}`$, is

``` math
H=\begin{pmatrix} A_{ij}+\omega_{jj} & \tfrac12 A_{ij}S^2_{ij}\\[2pt]
\tfrac12 A_{ij}S^2_{ij} & \tfrac12 S^2_{ij}\big(A_{ij}(1+\tfrac12 S^2_{ij})+\omega_{jj}\big)\end{pmatrix},
```

so the joint step is obtained by inverting a $`2\times2`$ matrix in
closed form (`joint_blocks` and `solve_blocks` in
`src/covariance_pln.h`). Solving $`(m,\psi)`$*together* captures the
coupling between the mean and its variance and converges in a handful of
passes. The cross term $`\tfrac12 A_{ij}S^2_{ij}`$ is exactly this
coupling; a separate fixed point for $`\psi`$ would ignore it.

The **M-step** is analytic. The regression coefficients are profiled
out,
$`\widehat{\mathbf B}=(\mathbf X^\top\mathbf W\mathbf X)^{-1}\mathbf X^\top\mathbf W\,\mathbf M_{\text{full}}`$,
and the covariance is the empirical variational covariance of the
residual means
$`\mathbf M=\mathbf M_{\text{full}}-\mathbf X\widehat{\mathbf B}`$, with
the observation weights $`w_i`$,
$`\widehat{\boldsymbol\Sigma}=\big(\mathbf M^\top\mathbf W\mathbf M+\mathrm{diag}(\textstyle\sum_i w_i\mathbf s_i^2)\big)/\textstyle\sum_i w_i`$,
projected onto the requested structure (full, diagonal, spherical,
fixed, or the genetic $`\sigma^2(\rho\mathbf C+(1-\rho)\mathbf I)`$
solved by 1-D bisection on $`\rho`$). All variants share one templated
implementation (`CovTraitsBase`), each supplying only its
covariance-specific primitives.

**The EM loop.** Alternating VE-steps and M-steps converges linearly,
and slowly when the latent means of small counts are poorly determined
(an observed rate of 0.994 per iteration on the `microcosm` data, n =
880, p = 259). The default builtin settings therefore

- accelerate the EM loop by **SQUAREM** (Varadhan and Roland, 2008,
  scheme S3): the map $`F`$ is one EM iteration (VE-step, then M-step)
  on the state $`(\mathbf M,\boldsymbol\psi)`$, $`\mathbf B`$ being
  profiled; from two iterations, the point
  $`x - 2\alpha r + \alpha^2 v`$ with $`r = F(x) - x`$,
  $`v = F(F(x)) - 2F(x) + x`$ and
  $`\alpha = -\lVert r\rVert/\lVert v\rVert`$ is mapped once more by
  $`F`$ and kept when its bound is better (`accelerate = TRUE`), the
  bound on $`|\alpha|`$ adapting along the iterations;
- stop the VE-steps of the EM loop early (`ftol_in = 1e-4`): they need
  not be precise until the end, and a VE-step solved on its own (fixed
  covariance, predictions) stops at the tighter of `ftol_in` and
  `ftol_em`;
- make the relative convergence tests on the bound **with its constant
  term** $`\sum_i w_i\sum_j\log(Y_{ij}!)`$
  (`objective_constant = TRUE`). The objectives of the optimizers omit
  it, and on large counts it dominates them: a relative tolerance on the
  objective without it was up to 250 times looser than it read.

**Beyond the cell-wise step.** The cell-wise Newton step ignores the
coupling of the variational means through $`\boldsymbol\Omega`$ and
through the profiled $`\mathbf B`$. With $`\mathbf B`$ profiled, the
VE-step moves $`\mathbf M`$ in the range of
$`\mathbf Q=\mathbf I-\mathbf X\mathbf P_X`$, and the Newton system
reads
$`\mathbf H\mathbf V=\mathbf w\odot(\mathbf A\odot\mathbf V+\mathbf Q\mathbf V\boldsymbol\Omega)`$
in $`\mathbf M`$ (coupled to $`\boldsymbol\psi`$ cell by cell). Two
tools solve it better:

- **Conjugate gradients** (`cg_max > 1`): a truncated Newton step,
  preconditioned by the $`2\times2`$ blocks, each iteration costing one
  product by $`\boldsymbol\Omega`$. It is the default with
  `covariance = "fixed"` (`cg_max = 5`), where the VE-step is the whole
  optimization, and in `ZIPLN`.
- **A two-level preconditioner** (`coarse = TRUE`). The ill-conditioning
  of the system comes mostly from the profiling of $`\mathbf B`$, not
  from the off-diagonal entries of $`\boldsymbol\Omega`$. Along the
  directions of $`\mathbf B`$, $`\mathbf V=\mathbf X\mathbf C`$, the
  penalty is flat ($`\mathbf Q\mathbf X=0`$) and the curvature is the
  data term only, $`A_{ij}`$, whereas the cell-wise step uses
  $`A_{ij}+\omega_{jj}`$: on small counts it moves $`\mathbf B`$ by a
  small fraction $`A/(A+\omega)`$ of its Newton step. The coarse space
  of these directions is solved exactly: once $`\boldsymbol\psi`$ is
  eliminated cell by cell, its Galerkin matrix is block-diagonal over
  the species,
  $`\mathbf E_j=\mathbf X^\top\mathrm{diag}(\mathbf w\odot\mathbf d_j)\mathbf X`$
  ($`d\times d`$, the Hessian of a Poisson regression), and the
  balancing two-level preconditioner built on it needs no product by
  $`\boldsymbol\Omega`$, since $`\mathbf Q\mathbf X=0`$. With
  `cg_max = 1`, the step is this corrected cell-wise step; above, it
  preconditions the conjugate gradients. Species with structural zeros,
  whose coefficients go to $`-\infty`$, are handled by a small damping
  of $`\mathbf E_j`$.

At the optimum, the two-level preconditioner divides the number of
conjugate gradient iterations needed to solve the Newton system by 4 to
45 on the benchmark data sets (e.g. 360 to 8 on `mollusk`). In the fits,
it reaches a better bound in 27 of 28 benchmark cases (PLN and ZIPLN,
all covariance structures), and is up to twice as fast on large data
(single-cell data, n = 3 918, p = 500). It is on by default in `PLN`,
`PLNLDA`, `PLNmixture` and `ZIPLN`, not in the network fits (§3.2).

### 3.2 PLNnetwork — Newton VE-step + graphical-lasso M-step

`PLNnetwork` adds an $`\ell_1`$ penalty on the precision
$`\boldsymbol\Omega`$ to recover a sparse conditional-dependence graph.
The VE-step is unchanged (§3.1 Newton), and the covariance M-step
becomes a **graphical lasso**:

``` math
\widehat{\boldsymbol\Omega}=\arg\max_{\boldsymbol\Omega\succ0}\
\tfrac{n}{2}\log\det\boldsymbol\Omega-\tfrac{n}{2}\mathrm{tr}(\widehat{\boldsymbol\Sigma}\boldsymbol\Omega)
-\tfrac{n}{2}\textstyle\sum_{k\neq l}\rho_{kl}\,|\Omega_{kl}|,
\qquad \rho_{kl}=\lambda\,w_{kl}\sqrt{S_{kk}S_{ll}},
```

with $`w_{kl}`$ the penalty weights and $`\mathbf S`$ the residual
covariance at the start of the fit (`penalty_scale = "correlation"`, the
default; `"covariance"` drops the factor $`\sqrt{S_{kk}S_{ll}}`$). It is
solved by the package’s own graphical Lasso
([`graphical_lasso()`](https://pln-team.github.io/PLNmodels/reference/graphical_lasso.md),
a C++ port of GLASSOFAST, run on the problem scaled to a unit diagonal,
which always terminates). Along the penalty path $`\lambda`$, each model
is warm-started from the previous one, the path starting from a diagonal
inception (the empty network).

**A fixed criterion.** The scale $`\sqrt{S_{kk}S_{ll}}`$ is set once per
fit, so that the alternation of VE-steps and graphical-lasso M-steps is
an ascent of a fixed criterion, the penalized bound (field
`pen_loglik`). Were the scale recomputed from the current residual
covariance at every M-step, the alternation would look for a fixed point
instead: the criterion then rises and falls along the turns, and in
simulations with a known network it takes twice as many turns for the
same networks (`inst/simus_PLNnetwork/frozen_scale/`).

**A ratchet on the scale.** Set at the start of each fit, the scale lags
behind a latent variance that grows during the fit. On the `oaks` data,
species often absent but abundant when present (latent variances from 10
to 100) then alternate, from one penalty to the next, between a hub
connected to most of the other species and an isolated node, and the
criteria oscillate along the path. For a given penalty, the map from the
scale at the start of a fit to the scale at its end has a cycle of
period 2, not a fixed point. By default (`scale_ratchet = TRUE`), once
the latent variance of a species has exceeded 5 (`ratchet_threshold`),
$`\sqrt{S_{kk}}`$ is replaced by its maximum over the fits so far along
the path: the scale of such a species never decreases. This makes the
path of
[`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
smooth on `oaks`, at no cost, and leaves the networks recovered in
simulations unchanged (`inst/simus_PLNnetwork/scale_ratchet/`). The
threshold matters for
[`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md):
the scale of its species with many zeros fluctuates along the path, and
keeping its maximum for all species degrades the recovered networks.

The ratchet acts from the next fit on, but the variance of a species may
also jump during a fit (from 1 to 30 on `oaks`), its edges being nearly
free on the scale of the start: it then turns into a hub at this
penalty. When the scale of such a species at the end of a fit exceeds
1.5 times the scale used, the fit is made again at the same penalty,
from where it ended, with the scale of this species raised
(`scale_refit = TRUE`, at most 5 refits). The scales only increase, so
that this stops, unlike a fixed point of the scale, which cycles. On
`oaks`, this removes the hubs of the selected networks (maximal degree
49 to 22 for
[`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md),
53 to 20 for
[`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md))
at no cost. The two are needed: in simulations, refitting alone lets the
scale fall back after a jump, and the paths are less regular.

**What is fixed, and what is not.** The ratchet and the refits only act
between fits, on the choice of the scale: each fit, each refit included,
remains an ascent of the penalized bound at a fixed scale. The criterion
is fixed within a fit, not along the path. The scale is a plug-in
estimate of the latent variances, set by a rule that depends on the fits
before (warm start, ratchet, refits): a penalty fitted alone does not
give the same network as within a path, and the result depends on the
grid. The values of `pen_loglik` of a fit and of its refits, on
different scales, are not comparable, and the diagnostic plot shows the
last one only. On the ratcheted species, the scale may exceed
$`\sqrt{S_{kk}}`$ at the end of the fit: their penalty is stronger than
on the correlation scale proper, which is what removes the hubs. The
correlation-based estimator of Rothman et al. escapes these questions
because its scale, the empirical correlation, is observed and set once.
Here the scale is latent and must be estimated along the way. Within a
fit, the criterion also changes when a new species reaches the latent
floor (see below; marked by `optim_par$new_floor`).

**Partial steps.** Each turn makes a *partial* VE-step at fixed
$`\boldsymbol\Omega`$, one Newton step (`maxit_ve = 1`), and the loop
stops at a relative change of the penalized bound of `ftol_out = 1e-5`,
or after `maxit_out = 200` turns. Converging further is slow, since the
glasso and VE steps are strongly coupled (thousands of turns on the
`oaks` data to a tolerance of $`10^{-7}`$), but in simulations it
recovers the networks equally well
(`inst/simus_PLNnetwork/optim_settings/`). The former cap of 20 turns
stopped some fits before the tolerance, and their criteria were then
irregular along the path; these fits are now reported, and circled by
[`plot()`](https://rdrr.io/r/graphics/plot.default.html). Neither the
two-level preconditioner of §3.1, nor deeper VE-steps, nor SQUAREM on
the turns (whose map is only piecewise smooth, the support of the
graphical lasso changing along them) pay off here.

**Degenerate species.** A species often absent but abundant when present
may have its latent means sent to $`-\infty`$ and its latent variance
blow up. Once its variance exceeds 30 (`floor_threshold`; 100 for
[`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md)),
the variational means of such a species are kept above
$`\log\epsilon-O_{ij}`$ (`latent_floor` $`=\epsilon=10^{-3}`$), which is
the only step of the loop that is not an ascent.

### 3.3 ZIPLN — Newton-CG on $`(\mathbf M,\boldsymbol\psi)`$, $`\mathbf R`$ in closed form

Zero-inflated PLN augments the model with Bernoulli “excess-zero”
indicators; the variational approximation adds posterior probabilities
$`\mathbf R`$ of being an excess zero. The M-step updates the
zero-inflation coefficients and the covariance
(full/diagonal/spherical/fixed, or sparse via graphical lasso for
`ZIPLNnetwork`).

**The VE-step.** Inside the C++ solver, each iteration of the `builtin`
VE-step first sets $`\mathbf R`$ to its exact conditional optimum,
$`R_{ij}=\sigma\big(A_{ij}+\operatorname{logit}\pi_{ij}\big)`$ where
$`Y_{ij}=0`$ and $`R_{ij}=0`$ elsewhere, then takes a Newton step in
$`(\mathbf M,\boldsymbol\psi)`$ with $`\mathbf R`$ frozen, during the
step and its line search. Since $`\partial f/\partial\mathbf R=0`$ at
this optimum, the gradient in $`(\mathbf M,\boldsymbol\psi)`$ is that of
the bound with $`\mathbf R`$ profiled out. Given $`\mathbf R`$, the
bound in $`(\mathbf M,\boldsymbol\psi)`$ is that of `PLN` with the
Poisson rate $`(1-\mathbf R)\odot\mathbf A`$ and unit weights, so the
VE-step reuses the `PLN` covariance machinery of §3.1 with the
substitution $`\mathbf A\!\leftarrow\!(1-\mathbf R)\odot\mathbf A`$:
joint $`2\times2`$ blocks in $`(m_{ij},\psi_{ij})`$, $`\mathbf B`$
profiled and re-profiled at every step.

**Newton-CG.** On the zero counts the cell-wise step is slow. There
$`(1-R_{ij})A_{ij}\approx0`$, so the curvature of the cell reduces to
$`\omega_{jj}`$, and the diagonal of the Hessian no longer dominates the
coupling through $`\boldsymbol\Omega`$ and through the profiled
$`\mathbf B`$. The VE-step of `ZIPLN` is therefore a **truncated Newton
step**. The Newton system in $`(\mathbf M,\boldsymbol\psi)`$, coupling
included, is solved by at most `cg_max = 5` conjugate gradient
iterations, preconditioned by the two-level preconditioner of §3.1
(`coarse = TRUE`): the cell-wise $`2\times2`$ blocks, plus an exact
solve along the directions of $`\mathbf B`$. The iterations stop at a
relative residual of `cg_tol = 0.1`. The first iterate is the
(corrected) cell-wise step, up to its length. Each further iteration
costs one product by $`\boldsymbol\Omega`$. The step and its product by
$`\boldsymbol\Omega`$ are combinations of the conjugate directions and
of their products, so the line search needs no product. The VE-step
stops at `ftol_in = 1e-6` of the bound with its constant term.

**Outer loop.** It is accelerated by SQUAREM, as the EM loop of `PLN`
(`accelerate = TRUE`). The landscape has several local optima when the
zero inflation is strong: `ZIPLN` starts from two points, a linear model
on the log counts and a fit on the positive counts only, and keeps the
best bound (`init = "best"`).

**Sparse covariance.** With `ZIPLNnetwork`, none of these refinements is
used. The VE-step is a single cell-wise Newton step: `maxit_ve = 1`,
`cg_max = 1`, `coarse = FALSE`, `ftol_in = 1e-8`. The outer loop is not
accelerated. As for `PLNnetwork`, the bottleneck is the alternation with
the graphical lasso (§3.2), and these refinements do not pay off there.

> **Two starting points and the zero-inflation probabilities**
>
> The starting point matters most for the zero-inflation probabilities
> $`\boldsymbol\pi`$. [Figure 1](#fig-zipln-init) compares their
> estimation error on simulated data ($`n=100`$, $`p=20`$, AR latent
> correlations, 10 replicates for each of three correlation levels) when
> `ZIPLN` starts from the linear model only (`init = "lm"`, the former
> default), from the two points (`init = "best"`, the default), and from
> the true parameters. With abundant species, the linear model on
> $`\log(1+Y)`$ mistakes the excess zeros for latent variance: the fit
> stops at a local optimum whose bound is about 150 lower,
> $`\boldsymbol\pi`$ is underestimated and the latent variances are more
> than twice too large. Starting from the positive counts reaches the
> same optimum as the true parameters, and the error on
> $`\boldsymbol\pi`$ falls from 0.25 to 0.06 under strong zero
> inflation. With scarce species, the excess zeros are hard to tell
> apart from small Poisson counts: the bound prefers to explain them by
> the latent variance (from the true parameters, the fit ends at a lower
> bound, with a better $`\boldsymbol\pi`$), so that no choice of the
> starting point by the bound helps.
>
> ![](figures/zipln_init_pi.png)
>
> Figure 1: Error (root mean square over species) on the zero-inflation
> probabilities, by starting point. Scripts in `inst/simus_ZIPLN/init/`.

### 3.4 PLNPCA — profiled trust-region Newton

`PLNPCA` constrains $`\boldsymbol\Sigma=\mathbf C\mathbf C^\top`$ to
rank $`q`$, so the latent is
$`\mathbf Z=\mathbf O+\mathbf X\mathbf B+\mathbf M\mathbf C^\top`$ with
$`q`$-dimensional scores $`\mathbf M\in\mathbb R^{n\times q}`$ and
loadings $`\mathbf C\in\mathbb R^{p\times q}`$. Naïve block-coordinate
ascent stalls on the **saddle points** of this non-convex landscape; the
`builtin` optimizer avoids them with a profiled, saddle-aware
trust-region Newton.

**Profiling.** The score block $`(\mathbf M,\boldsymbol\psi)`$ is
concave and is solved by a per-observation Newton VE-step (a
$`q\times q`$ solve for each $`\mathbf m_i`$, plus a fixed point for
$`\mathbf s_i^2`$, safeguarded by a line search since it is not exact:
otherwise the profiled objective is not continuous and the trust region
collapses). This defines the profiled objective on the loadings alone,
``` math
g(\mathbf B,\mathbf C)=\max_{\mathbf M,\mathbf S^2}J(\mathbf B,\mathbf C,\mathbf M,\mathbf S^2).
```
By the **envelope theorem** its gradient is free — it is simply the
partial gradient $`\partial J/\partial(\mathbf B,\mathbf C)`$ evaluated
at the optimal $`(\mathbf M,\mathbf S^2)`$.

**Reduced (Schur) Hessian.** Writing $`\theta=(\mathbf B,\mathbf C)`$
(the loadings) and $`\varphi=(\mathbf M,\boldsymbol\psi)`$ (the profiled
scores), the Hessian of $`g`$ is the Schur complement
``` math
H_{\text{red}}=J_{\theta\theta}-J_{\theta\varphi}\,J_{\varphi\varphi}^{-1}\,J_{\varphi\theta}.
```
It is never formed. The inner block $`J_{\varphi\varphi}`$ is
**block-diagonal per observation** ($`2q\times2q`$, inverted
analytically); the cross/outer terms are applied through analytic
directional derivatives of the gradient, so a Hessian–vector product
$`H_{\text{red}}\mathbf v`$ costs only a couple of gradient evaluations
plus $`n`$ small solves.

**Saddle-aware trust region.** The reduced Hessian is *indefinite* (the
landscape is saddle-rich), so $`g`$ is maximized with a **trust-region**
method whose subproblem is solved by a **preconditioned Steihaug
conjugate gradient**. The outer block $`J_{\theta\theta}`$ is
block-diagonal by species: the preconditioner, which is also the metric
of the trust region, is made of its blocks of size $`(d+q)\times(d+q)`$
in $`(\mathbf B_{\cdot j},\mathbf C_{j\cdot})`$, inverted once per outer
iteration (`precond = "block"`). It absorbs the very different scales of
$`\mathbf B`$ and $`\mathbf C`$ and their coupling within a species; its
diagonal alone (`precond = "jacobi"`, the former default) took about
twice as many outer iterations and two to four times as many conjugate
gradient iterations. The conjugate gradient follows negative-curvature
directions to the trust-region boundary — precisely the directions that
let the iterate *escape saddles* rather than stall at them. Most of the
time goes into the profiling at the trial points; the VE step starts
there from the first-order prediction
$`\varphi-J_{\varphi\varphi}^{-1}J_{\varphi\theta}\,\mathbf s`$ of the
profiled scores, a by-product of the Hessian–vector product. On the
benchmark data sets it reaches a bound comparable to that of `nlopt`,
higher in most cases, in one to two orders of magnitude fewer outer
iterations.

> **Large data**
>
> On large problems the reduced Hessian is strongly indefinite and $`g`$
> is highly non-quadratic for large steps, so the trust region — not the
> linear solver — bounds progress: the outer iteration keeps improving
> the bound but converges slowly and is capped by `maxit_out` (default
> 150) rather than by the gradient tolerance. For the best bound on
> large data, raise it, e.g.
> `PLNPCA_param(backend = "builtin", config_optim = list(maxit_out = 300))`.

### 3.5 PLNmixture — mixture-EM with builtin components

A PLN mixture with $`K`$ components is fitted by a genuine EM loop at
the R level: an **E-step** updates the posterior class probabilities
$`\boldsymbol\tau`$ (a soft-max of the component variational bounds plus
the log mixing proportions), and an **M-step** re-fits each component as
a *weighted* PLN — using the `builtin` (or `nlopt`) optimizer of §3.1
with observation weights $`\tau_{ik}`$ — and updates the shared
covariate effects $`\boldsymbol\Theta`$. The mixing proportions are the
column means of $`\boldsymbol\tau`$.

The covariate effects enter the Poisson part of the bound through the
full latent means
$`\mathbf{F}_k = \mathbf{M}_k + \mathbf{X}\boldsymbol\Theta`$ of the
components, the same way as their latent means $`\mathbf{M}_k`$: a step
on $`\boldsymbol\Theta`$ at fixed $`\mathbf{M}_k`$ alone zigzags with
the VE steps of the components. Their M-step chains two steps:

- a Newton step on the Poisson part at fixed $`\mathbf{M}_k`$, which
  moves $`\mathbf{F}_k`$ along $`\mathbf{X}`$ and the constant (one
  Poisson regression per species; the common shift is carried by the
  group means), so that the fit does not depend on the coding of the
  covariates;
- a profiled step at fixed $`\mathbf{F}_k`$, as $`\mathbf{B}`$ in PLN:
  $`\boldsymbol\Theta`$ and the group means maximize the Gaussian part
  (generalized least squares, in closed form species by species for
  diagonal precisions, or for tied ones; by conjugate gradient for
  distinct full ones), and the $`\mathbf{M}_k`$ are shifted accordingly.

With covariates, this reaches better bounds than the former step on the
Poisson part alone, about 10 times faster (oaks, trichoptera). When the
covariance matrices are tied across the components (shared, or
proportional as in the default model), the components are fitted at
fixed covariance, and the tied matrices are updated in closed form at
the start of each EM iteration. This alternation converges slowly (as an
EM algorithm): every third update of the tied matrices is extrapolated
(SQUAREM, on the logarithms of the scale factors and of a diagonal
matrix), and replaced by the plain one if the bound decreases, which
divides the number of iterations by 2 to 5.

The EM loop only reaches a local optimum, which depends on the starting
clustering.
[`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md)
therefore fits the collection (one model per number of clusters) from
two starts, computed from the latent positions of a PLN model: a kmeans
on the distances between their variational distributions, and a kmeans
on their means completed by a chain of splits from the model with the
fewest clusters. Each start is then smoothed along the number of
clusters: the model with $`k`$ clusters is proposed to $`k + 1`$ after
splitting one of its components (in two, along a 2-means of the latent
positions of its members), and to $`k - 1`$ after merging two of them.
Only the most promising candidates are fitted (`max_candidates = 5`),
ranked by the change of the bound they would bring at fixed latent
positions. A candidate keeps the parameters of the components left
unchanged, starts the new ones from scratch, and replaces the model of
its slot if its bound is better (by more than $`10^{-4}`$, relative).
The trials that rank the candidates (one EM iteration each) fit the
components to a looser tolerance (`ftol_em = 1e-5`). Passes go on while
they replace a model (at most `it_smooth = 2`), and a model is a source
of candidates again only after it changed. The models kept are finally
polished (`ftol_out = 1e-6`): the EM loop of the mixture stops early
otherwise (`ftol_out = 1e-3`, relative to the whole bound). For each
number of clusters, the collection keeps the model with the best bound
of the two starts: neither start wins everywhere.

## 4 Parallel computing

There are two sources of parallelism, and they compete for the same
cores.

**Independent fits, through
[`parallel::mclapply`](https://rdrr.io/r/parallel/mclapply.html).**
Several functions fit many models that do not depend on each other, and
dispatch them on `getOption("mc.cores", 1L)` workers:

- [`PLNPCA()`](https://pln-team.github.io/PLNmodels/reference/PLNPCA.md):
  one model per rank;
- [`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md):
  one model per number of clusters and start, then the smoothing of each
  start (two starts by default, hence at most two workers for this step:
  the candidate models tried by the smoothing take a few ms each, less
  than the cost of a fork, and are fitted sequentially);
- [`stability_selection()`](https://pln-team.github.io/PLNmodels/reference/stability_selection.md):
  one network path per subsample;
- `standard_error(type = "jackknife")` and `type = "bootstrap"`: one fit
  per resample.

The other fits are sequential: a single
[`PLN()`](https://pln-team.github.io/PLNmodels/reference/PLN.md) or
[`ZIPLN()`](https://pln-team.github.io/PLNmodels/reference/ZIPLN.md)
fit, and the penalty path of
[`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)
and
[`ZIPLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/ZIPLNnetwork.md),
where each model is warm-started from the previous one. `mclapply`
relies on forking: it is only effective on Unix-like systems (Linux,
macOS), and runs sequentially on Windows.

**The linear algebra, through BLAS.** The products and factorizations of
$`p \times p`$ matrices go through the BLAS and LAPACK libraries linked
to R, which may be multithreaded (OpenBLAS, MKL, Accelerate). At the
sizes typical of count tables (tens to a few hundreds of species), a
single $`p\times p`$ operation is too small for its threads to pay off,
and the cost of synchronizing them dominates.

[Figure 2](#fig-parallel) times both sources on `oaks` ($`n = 116`$,
$`p = 114`$), on a machine with 14 physical cores (20 logical) and
OpenBLAS (20 threads by default). Only configurations with at most 20
threads in total (BLAS threads $`\times`$ workers) were run: beyond, the
machine is oversubscribed, and the time explodes (4 BLAS threads
$`\times`$ 14 workers made the jackknife 3.5 times slower than 4 workers
in a first run, and 20 $`\times`$ 4 did not finish within an hour).

- **With a single worker**, two BLAS threads are no faster than one;
  five are 15 to 30% slower, and twenty 2.5 to 3 times slower,
  sequential fits included
  ([`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md):
  3.6 s with one thread, 9.3 s with twenty).
- **For a given number of threads**, workers are much more efficient
  than BLAS threads: on 20 threads, 20 workers $`\times`$ 1 BLAS thread
  run
  [`PLNPCA()`](https://pln-team.github.io/PLNmodels/reference/PLNPCA.md)
  in 3.7 s, the jackknife in 3.9 s and the stability selection in 11 s,
  against 11 s, 11 s and 45 s for 4 workers $`\times`$ 5 BLAS threads.
- **With a single BLAS thread**, the time decreases with the number of
  workers: from 14 s to 3.3 s for
  [`PLNPCA()`](https://pln-team.github.io/PLNmodels/reference/PLNPCA.md)
  on 20 ranks, from 65 s to 11 s for a stability selection on 20
  subsamples, from 18 s to 3.9 s for the jackknife. The gain slows down
  beyond 10 workers: the fits are of unequal cost (the largest ranks of
  [`PLNPCA()`](https://pln-team.github.io/PLNmodels/reference/PLNPCA.md)
  set the pace), and the workers beyond the 14 physical cores share
  them.
  [`PLNmixture()`](https://pln-team.github.io/PLNmodels/reference/PLNmixture.md)
  gains less (from 11 s to 7.5 s), since its smoothing step uses at most
  two workers.

![](figures/parallel_blas.png)

Figure 2: Elapsed time against the number of workers (`mc.cores`), for
several numbers of BLAS threads, on `oaks`. Scripts and results in
`inst/benchmark/parallel/`.

We therefore recommend a single BLAS thread, and as many workers as
physical cores (or as independent fits, if fewer), set once at the top
of the script, for instance with the package **RhpcBLASctl**:

``` r

ncores <- parallel::detectCores(logical = FALSE)
RhpcBLASctl::blas_set_num_threads(1) # one thread for the linear algebra
options(mc.cores = ncores)           # the cores go to the independent fits
```

The BLAS setting can also be fixed before starting R, through the
environment variables `OPENBLAS_NUM_THREADS=1` or `OMP_NUM_THREADS=1`.
Much larger problems were not timed: with several thousands of species,
a sequential fit may again benefit from a few BLAS threads.

## 5 Summary

- All models maximize the same kind of Poisson log-normal variational
  bound; the optimizers differ in how they exploit its structure.
- The `builtin` backend is a **second-order** method throughout: a joint
  $`(\text{mean},\text{variance})`$ Newton VE-step everywhere, corrected
  exactly in the directions of the regression coefficients by a
  two-level preconditioner, and solved by preconditioned conjugate
  gradients (truncated Newton) where the coupling through
  $`\boldsymbol\Omega`$ matters (`ZIPLN`, fixed covariance), closed-form
  or graphical-lasso covariance M-steps, and — for `PLNPCA` — a
  profiled, saddle-aware **trust-region Newton** on the loadings.
- The outer loops (EM of `PLN`, outer loop of `ZIPLN`, update of the
  tied covariance matrices of `PLNmixture`) are accelerated by SQUAREM.
  The network fits maximize a fixed penalized criterion, with partial
  VE-steps.
- Independent fits (ranks, numbers of clusters, subsamples, resamples)
  are dispatched by `mclapply` on `mc.cores` workers; keep the linear
  algebra on a single BLAS thread ([Section 4](#sec-parallel)).
- `builtin` is the default everywhere; `nlopt` remains available, and
  can find a better basin for `PLNPCA` at some ranks. `torch` is
  experimental.
