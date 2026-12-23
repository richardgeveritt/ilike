# The variability of an estimated likelihood at one point

Estimates a model's target (or some of its factors) at one point several
times, each with a new seed, and reports how much the estimates vary.
Use it to choose the size of an estimated factor for pseudo-marginal
MCMC (PMMH): the particles of a particle filter (pf), the members of an
ensemble Kalman filter (enkf), the simulations of a synthetic likelihood
(sl), or the points of any other factor whose value is estimated. A
chain mixes poorly when the estimate is very variable (a lucky high
estimate is hard to leave), and each estimate costs more when the factor
is larger. Two rules are offered, at a representative point, for example
near the posterior mean. By default, following Sherlock (2024), choose
the size so that the relative variance of the estimate, var(Z) / E(Z)^2,
is about 1.5 (`criterion = "relative_variance"`). The older rule
(Doucet, Pitt, Deligiannidis and Kohn, 2015; Sherlock, Thiery, Roberts
and Rosenthal, 2015) asks for a standard deviation of the log estimate
of about 1.2 (`criterion = "log_sd"`). For estimates whose log is close
to normal the two agree; where they disagree, as when the estimate has a
heavy right tail that the log hides, the relative variance is the safer
guide.

## Usage

``` r
estimate_variability(
  recipe,
  parameters,
  replicates = 100,
  index = matrix(0, 0, 0),
  criterion = c("relative_variance", "log_sd"),
  target = NULL,
  constants = list(),
  algorithm = NULL,
  seed = NULL,
  model_parameter_list
)
```

## Arguments

- recipe:

  A compiled ilike recipe, or the name of an ilike file.

- parameters:

  A named list: the point at which to estimate.

- replicates:

  (optional) The number of estimates (default 100).

- index:

  (optional) The factors to estimate, numbered from 1 (default: all
  factors; the factors that are not estimated multiply every estimate by
  the same value, and do not change its relative variance).

- criterion:

  (optional) What `scale` aims at: `"relative_variance"` (default), the
  relative variance of the estimate, or `"log_sd"`, the standard
  deviation of the log estimate.

- target:

  (optional) The value of the criterion aimed at, for `scale` (default
  1.5 for the relative variance, 1.2 for the standard deviation of the
  log).

- constants:

  (optional) A named list of values for the constants of the file, and
  for what its C++ functions read as `parameters["name"]` or
  `proposal_parameters["name"]`; the constants of an imported file are a
  list under the import's name. They override the file's defaults.

- algorithm:

  (optional) For a recipe with several algorithm sections: the name of
  one.

- seed:

  (optional) The first seed: the estimates use `seed`, `seed + 1`, and
  so on.

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

A list with `log_estimates` (the log of each estimate);
`relative_variance`, the sample variance of the estimates over the
square of their sample mean; `sd`, the standard deviation of the log
estimates; `scale`, the factor by which to multiply the size of the
estimated factor to bring the criterion to about `target` (NA when every
estimate is the same, as when no factor is estimated, or, for the
standard deviation of the log, when an estimate is 0); `criterion` and
`target`, as used; and `largest_share`, the largest estimate's share of
the total.

## Details

The variance of the log estimate is roughly inversely proportional to
the size of the factor (number of particles, members or simulations), so
multiplying the size by `scale` brings the criterion to about `target`:
`scale` is log(1 + relative_variance) / log(1 + target) for the relative
variance (exact when the log estimate is normal), and (sd / target)^2
for the standard deviation of the log. A large relative variance cannot
be measured from a modest number of replicates: it comes from rare large
estimates that the replicates seldom contain, so the sample relative
variance falls far short of it (with 200 replicates and a variance of
the log of 5, it is typically 3 to 9, where the lognormal value is about
150). So for the relative variance, `scale` uses the larger of log(1 +
relative_variance) and the variance of the log estimates; the two agree
near the target, where the relative variance decides. Check the result
by running again at the new size. A warning is given when the largest
estimate holds more than a fifth of the total of all of them: the
relative variance then rests on a few estimates and is uncertain. If
more replicates do not settle it, the estimate may have heavy tails (an
infinite relative variance, whatever the size of the factor), and a
chain using it can behave badly even when the variance of the log
estimate looks moderate; correlated estimates (`correlated = ...`) or a
better proposal in the filter may help. For a synthetic likelihood,
whose estimate is not unbiased, the same rule is a reasonable guide.
