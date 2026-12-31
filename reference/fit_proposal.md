# A proposal fitted to the output of another algorithm

Fits an importance proposal to the output of a cheaper or earlier run
([`MFDS`](https://richardgeveritt.github.io/ilike/reference/MFDS.md),
[`IENKI`](https://richardgeveritt.github.io/ilike/reference/IENKI.md),
[`MCMC`](https://richardgeveritt.github.io/ilike/reference/MCMC.md),
[`Laplace`](https://richardgeveritt.github.io/ilike/reference/Laplace.md),
or a weighted sample from
[`IS`](https://richardgeveritt.github.io/ilike/reference/IS.md) or
[`SMC_with_MCMC`](https://richardgeveritt.github.io/ilike/reference/SMC_with_MCMC.md)),
for the argument `proposal` of
[`IS`](https://richardgeveritt.github.io/ilike/reference/IS.md),
[`SMC_with_MCMC`](https://richardgeveritt.github.io/ilike/reference/SMC_with_MCMC.md)
and
[`SMC_marginal`](https://richardgeveritt.github.io/ilike/reference/SMC_marginal.md).
New points are drawn from the fitted distribution and weighted by its
density, so the result does not depend on how good the other run was: a
poor fit makes the estimates noisier, not wrong.

## Usage

``` r
fit_proposal(fit, df = 5, prior_weight = 0.1, burn_in = 0, scale = "auto")
```

## Arguments

- fit:

  The other run: the folder of its results (as returned by `MFDS`, or
  results_path/results_name), what
  [`Laplace`](https://richardgeveritt.github.io/ilike/reference/Laplace.md)
  returned, or a data frame from `load_enk_output`, `load_mcmc_output`
  or `load_smc_output`.

- df:

  (optional) The degrees of freedom of the t (default 5); `Inf` for a
  Gaussian.

- prior_weight:

  (optional) The proportion of the prior in the proposal, from 0 (none)
  to less than 1 (default 0.1). Use 0 for an improper prior, which
  cannot be simulated.

- burn_in:

  (optional) For MCMC output: the number of stored iterations left out
  at the start of each chain (default 0).

- scale:

  (optional) "auto" (default: each parameter's unbounded scale) or
  "none" (the model's own scale).

## Value

An object for the argument `proposal`, with `variables`, `df`,
`prior_weight`, `mean` and `covariance` (of the sample on the model's
scale, e.g. for `mvnorm_rw`), and `initial_values`, a function:
`initial_values(n)` gives n starting points for
[`MCMC`](https://richardgeveritt.github.io/ilike/reference/MCMC.md)
(from the run's sample, chosen at random: written in a call of `MCMC`
with a seed, the same each time; for Laplace, the mode).

## Details

The proposal is `(1 - prior_weight) t + prior_weight prior`: a
multivariate t with `df` degrees of freedom, with the mean and
covariance (as its scale matrix) of the run's final sample, mixed with
the model's prior. Both parts have known densities. (The sample itself
has none, so it is not the proposal.) The t is on the scale where each
parameter is unbounded (the log of a positive parameter, the logit of
one in an interval), and its density includes the Jacobian. Its heavy
tails keep the weights stable. The prior part bounds the weights by the
likelihood's maximum divided by `prior_weight`, and covers what the run
missed: without it, a mode that the run did not find is lost, with no
sign of it in the effective sample size or the Pareto diagnostic. With
it, a low effective sample size shows that something was missed. The
attribute `components` of the estimate says how much of the weight came
from each part.

Give the run that uses the proposal a different `seed` from the run it
was fitted to.

## Examples

``` r
if (FALSE) { # \dontrun{
MCMC("model.ilike", results_name = "fit", seed = 1)
q = fit_proposal("fit", burn_in = 1000)
IS("model.ilike", proposal = q, number_of_importance_points = 10000, seed = 2)
} # }
```
