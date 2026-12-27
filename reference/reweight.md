# Reuse a posterior sample for a nearby posterior, and say whether that can be trusted

A sample of a posterior \\\pi_0\\ (from
[`MCMC`](https://richardgeveritt.github.io/ilike/reference/MCMC.md),
[`IS`](https://richardgeveritt.github.io/ilike/reference/IS.md) or an
SMC) can stand for a nearby posterior \\\pi_1\\ without a new run: each
point's weight is multiplied by \\\pi_1(\theta) / \pi_0(\theta)\\, known
up to a constant from the model's factors. This answers, from one run,
how the posterior changes when a factor's learning rate changes, when
the prior is raised to a power (a check of how much the conclusions
depend on the prior), or when observations are added. The reweighting is
reliable only when \\\pi_1\\ is close enough to \\\pi_0\\; for each case
the result gives the Pareto shape \\\hat k\\ of the weights (Vehtari et
al., Pareto smoothed importance sampling) and their effective sample
size. A case is marked unreliable, and its posterior should be found by
a new run instead, when \\\hat k\\ is above \\\min(0.7, 1 - 1/\log\_{10}
S)\\, with \\S\\ the number of distinct points (the weights' tail is too
heavy), or when the effective sample size is below `min_ess`. The second
catches weights that are bounded but concentrated on a few points, as
when a likelihood is raised to a much larger power: their \\\hat k\\ is
small, but few points carry the estimate.

## Usage

``` r
reweight(
  sample,
  recipe,
  change,
  factor = NULL,
  smoothing = c("none", "pareto"),
  current_rate = NULL,
  min_ess = 100,
  burn_in = 0,
  constants = list(),
  seed = 1,
  model_parameter_list
)
```

## Arguments

- sample:

  The sample: the folder of an MCMC, IS or SMC run's output (for an MCMC
  run, a folder written by a version that records the run's burn-in,
  from December 2026; for an older one, its loaded output), or its
  output as loaded by
  [`load_mcmc_output`](https://richardgeveritt.github.io/ilike/reference/load_mcmc_output.md)
  or
  [`load_smc_output`](https://richardgeveritt.github.io/ilike/reference/load_smc_output.md)
  (in the long format). For an SMC, the points of its last target.

- recipe:

  The compiled ilike recipe the sample was drawn from, or the name of
  its ilike file.

- change:

  The change, as above.

- factor:

  (with `rate` and `add`) The factor: its name in the model or its
  number (from 1).

- smoothing:

  (optional) `"none"` (default) or `"pareto"`.

- current_rate:

  (optional, with `rate`) The factor's current rate (default: as
  compiled, for a factor with a rate; otherwise 1).

- min_ess:

  (optional) The smallest effective sample size of the new weights for a
  reliable case (default 100).

- burn_in:

  (optional) For a Markov chain, the number of stored iterations to drop
  from each chain (default 0).

- constants:

  (optional) A named list of values for the constants of the file, and
  for what its C++ functions read as `parameters["name"]` or
  `proposal_parameters["name"]`; the constants of an imported file are a
  list under the import's name. They override the file's defaults.

- seed:

  (optional) The seed of the random numbers, for a scoring rule computed
  by simulation (default 1). A factor that is an estimate of a
  likelihood (a filter, ABC, a synthetic likelihood, a variable
  integrated out by simulation) is refused, except with `prior_power`.

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

A list: `cases`, a data frame with a row per case (`case`, `khat`,
`ess`, the effective sample size of the new weights, `reliable`, and
each parameter's weighted mean and standard deviation, `mean_theta`,
`sd_theta`, ...); `log_weights`, a matrix with a column per case of the
new normalised log weights (smoothed, with `smoothing = "pareto"`); and
`points`, the sample's points.

## Details

The cases (`change`):

- `list(rate = c(...))`, with `factor`:

  The factor's learning rate becomes each of the rates: the factor's log
  value, which carries its current rate \\w_0\\, is multiplied by \\w /
  w_0\\. For a likelihood with `rate y = w`, a `pro(...)` factor or a
  loss.

- `list(prior_power = c(...))`:

  The prior is raised to each power \\\alpha\\.

- `list(add = list(y = ...))`, with `factor`:

  The observations given (named as the factor's data) are added: the
  factor is evaluated on them alone and added. A likelihood written as
  statements must loop over its data's size, `for (i in 1:length(y))`.

- a function:

  Of a point (a named list), returning \\\log \pi_1(\theta) - \log
  \pi_0(\theta)\\ up to a constant.

The sample's own weights are kept (an SMC's final generation, or an
importance sampler's points), and \\\hat k\\ is fitted to the change's
weights weighted by them; a Markov chain's repeated points are counted
once, with their multiplicity as weight. With `smoothing = "pareto"` the
new weights are Pareto smoothed before the estimates, and \\\hat k\\ is
still that of the raw weights; in tests it changed the estimates little,
and it cannot make an unreliable case reliable.
