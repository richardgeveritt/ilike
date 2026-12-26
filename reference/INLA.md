# Integrated nested Laplace approximation (INLA).

For a model with a latent field integrated out by the Laplace
approximation (`integrate x with laplace()`), the posterior of the other
parameters theta (the hyperparameters) and the marginals of the latent
field, as in Rue, Martino and Chopin (2009). theta's posterior is
explored at design points around its mode, on the scale standardised by
the mode and the Hessian there (found by
[`Laplace`](https://richardgeveritt.github.io/ilike/reference/Laplace.md)
on theta, on the unconstrained scale): a grid (`design = "grid"`, points
every `step` standard deviations, as far along each axis as the log
density stays within `cut^2/2` of its mode, as R-INLA explores, and then
those of the box so made that stay within it), or a central composite
design (`design = "ccd"`: the mode, 2m axial points and the 2^m corners
of a cube, at radius `f0` sqrt(m), with weights exact for a Gaussian's
mass and second moment). The default is the grid for at most two
hyperparameters and the CCD above. Each point carries the Gaussian
approximation of the latent field given theta, N(xhat, H^-1); the latent
marginals are the mixtures of these over the points, or with
`latent = "simplified"` of skew-normals fitted to the simplified Laplace
approximation (Rue, Martino and Chopin 2009, section 3.2.3): the
third-order term of the inner density adds a shift of the mean and a
skewness to each element's marginal.

## Usage

``` r
INLA(
  recipe,
  initial_values,
  design = "auto",
  step = 1,
  cut = 4,
  f0 = 1.1,
  draws = 0,
  transform = "auto",
  algorithm = NULL,
  constants = list(),
  seed = 1,
  theta_derivatives = NULL,
  latent = "auto",
  elements = NULL,
  check = 0,
  check_joint = 0,
  check_method = "importance",
  check_moves = 5,
  check_rho = NULL,
  simplified_cutoff = 0,
  model_parameter_list,
  algorithm_parameter_list
)
```

## Arguments

- recipe:

  A compiled ilike recipe, or the name of an ilike file.

- initial_values:

  A named list: where the search for theta's mode starts.

- design:

  (optional) "auto" (default), "grid" or "ccd".

- step:

  (optional) The grid's spacing, in standard deviations (default 1).

- cut:

  (optional) The grid explores and keeps points whose log density is
  within cut^2/2 of the mode's (default 4: R-INLA's 2.5 left about 1%
  error in the moments of a skewed hyperparameter in a test).

- f0:

  (optional) The CCD's radius factor (default 1.1, as R-INLA).

- draws:

  (optional) The number of joint draws of (theta, x) from the
  approximation (default 0). They are drawn from the Gaussians (the
  simplified correction is to the marginals only).

- transform:

  (optional) "auto" (default) or "none": the scale of theta's Gaussian,
  as in `Laplace`.

- algorithm:

  (optional) The name of an algorithm section whose settings apply.

- constants:

  (optional) A named list of values for the constants of the file, and
  for what its C++ functions read as `parameters["name"]` or
  `proposal_parameters["name"]`; the constants of an imported file are a
  list under the import's name. They override the file's defaults.

- seed:

  (optional) The seed of the random numbers (default 1).

- theta_derivatives:

  Required: "differences". The likelihood integrated over x has an exact
  gradient (through the inner mode), but theta's Hessian would need
  fourth derivatives, so it is made by central differences of the
  gradient (or of the value, for a term without third derivatives),
  which must be asked for.

- latent:

  (optional) "auto" (default: "simplified" when every term reading x has
  third derivatives, which ilike generates for model statements, and
  "gaussian" otherwise, with a note), "simplified" or "gaussian".

- elements:

  (optional) The elements of x (numbered from 1) given the simplified
  correction (default: all; each element costs a pass over the model's
  terms and a solve at each point, so a subset saves time on large
  fields). The others' marginals are Gaussian mixtures.

- check:

  (optional) The number of importance draws of x at each design point
  for a check of the inner Laplace approximation (default 0: none). Each
  point's draws come from its Gaussian, weighted by the inner density
  over the Gaussian's. This gives each point's effective sample size and
  an importance estimate of log p(y \| theta) to set against the Laplace
  value, and theta's weights, the evidence and the latent means and sds
  recomputed with those estimates. For a large field the weights can
  degenerate even when the marginals are good (the small errors of many
  elements add up): a low effective sample size there need not mean a
  poor approximation.

- check_joint:

  (optional) The number of draws of theta for a joint check of the whole
  approximation (default 0: none), which also sees the design's error in
  theta. theta is drawn from a t distribution with 5 degrees of freedom
  at INLA's posterior mean and covariance (on the standardised scale),
  and x from the inner Gaussian refitted at each draw (`check` draws of
  x, or one). Each draw's weight is the Laplace density of theta over
  the t's (the continuous Laplace posterior, with no design) times the
  inner correction of `check`. Each draw costs an inner fit, as a design
  point does.

- check_method:

  (optional) "importance" (default: `check`'s draws from each point's
  Gaussian, weighted by the inner density) or "annealed": an SMC sampler
  of `check` particles at each point from the Gaussian to the inner
  density, through the targets Gaussian^(1 - beta) times inner^beta
  (beta chosen by the conditional ESS, 0.9), with `check_moves` pCN
  moves about the Gaussian per step (whose acceptance uses only the part
  of the inner density the Gaussian misses, so they do not slow down
  with the field's size). Its evidence estimates p(y \| theta) where the
  importance weights degenerate (a large field), at the cost of more
  evaluations; `check` then has `steps`, the number of tempering steps,
  in place of the effective sample size.

- check_moves:

  (optional) The number of pCN moves per tempering step of the annealed
  check (default 5).

- check_rho:

  (optional) For the annealed check: NULL (default) tunes the pCN moves'
  rho for each particle from the population's expected squared jumps
  (esjd; beta = sqrt(1 - rho^2) in `[0.05, 1]`); a number in `[0, 1)`
  fixes rho.

- simplified_cutoff:

  (optional) The simplified Laplace terms' sums over the latent field
  are truncated where an element's correlation with the element being
  corrected is below this (as R-INLA does), and elements whose truncated
  sums no term of the model links share one pass of the third
  derivatives: faster for large fields. 0 (default) truncates nothing
  (exact; elements still share passes where they are exactly
  uncorrelated, e.g. an iid field). The result's simplified_passes gives
  the passes per point.

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

- algorithm_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

A list: `theta`, a data frame of the design points (theta on the model's
scale, the log density on the transformed scale and the normalised
weight); `theta_summary` (each component of theta: mean and sd under the
weights); `latent`, a data frame with one row per element of the latent
field (mean, sd, and the 2.5%, 50% and 97.5% quantiles of the mixture,
and the method, "simplified" or "gaussian"); `latent_note` (why the
simplified correction was not made, under latent = "auto"); with
`check > 0`, `check` (one row per design point: theta, the effective
sample size, the Laplace and importance values of log p(y \| theta) and
their difference), `check_theta_summary`, `check_log_evidence` and
`check_latent` (each element's mean and sd from the weighted draws);
with `check_joint > 0`, `joint`, a list: `theta_summary` (each
component's mean and sd three ways: INLA's, the continuous Laplace
posterior's (its difference from INLA's is the design's error) and the
exact posterior's (its difference from the Laplace one is the inner
Laplace error)), `log_evidence` (the same three), `ess` (of the theta
weights and of the joint weights), `latent` (each element's mean and sd
under the exact posterior) and `draws` (theta and the two log weights of
each draw); `log_evidence`; `mode`, the mode of theta; `design`;
`draws`, a data frame of joint draws of theta and x (when draws \> 0);
and `laplace`, the Laplace approximation of theta.
