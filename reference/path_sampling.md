# Path sampling for the log evidence

The log evidence, log Z, by path sampling (thermodynamic integration).
Along the path p(theta) p(y \| theta)^lambda, lambda from 0 (the prior)
to 1 (the posterior), log Z is the integral over lambda of the
expectation of log p(y \| theta) under the tempered posterior. Three
ways to estimate it:

## Usage

``` r
path_sampling(
  recipe,
  method = "unbiased",
  pairs = 1000,
  powers = "uniform",
  grid = NULL,
  pilot_pairs = 20,
  discard = 0.1,
  initial_values = NULL,
  level = 0.95,
  seed = 1,
  algorithm = NULL,
  pilot = 0.2,
  ...
)
```

## Arguments

- recipe:

  A compiled ilike recipe, or an ilike file, or a vector of ilike files.

- method:

  (optional) "unbiased" (the default), "mcmc", "smc" or "tempering".

- pairs:

  With method = "unbiased": the number of pairs (each with its own
  power).

- powers:

  (optional) "uniform" (the default) or "tuned".

- grid:

  (optional) With method = "unbiased" and powers = "tuned": the powers
  of the pilot (default 0, 0.1, ..., 1); with method = "mcmc": the
  powers of the chains (default (0, 1/20, ..., 1)^5).

- pilot_pairs:

  (optional) With powers = "tuned": the pairs of the pilot at each power
  of grid (default 20).

- discard:

  (optional) With method = "mcmc": the share of each chain discarded
  before averaging (default 0.1).

- initial_values:

  (optional) One starting value for every chain (a list of one named
  list); without it, independent draws from the prior.

- level:

  (optional) The confidence level of the interval (default 0.95).

- seed:

  (optional) The seed.

- algorithm:

  (optional) The name of the algorithm section.

- pilot:

  (optional) With method = "tempering": the share of the section's
  iterations for the pilot that sets the pseudo-prior (default 0.2).

- ...:

  Other arguments of unbiased_MCMC, MCMC or SMC_with_MCMC (by method:
  burn_in, length, lag, parallel, model_parameter_list, ...); not
  results_name or initial_values.

## Value

A data frame with one row: Estimate (of log Z), StandardError, Lower,
Upper and Pairs (NA where the method gives none), with the attribute
method; with method = "unbiased", the attribute per_pair (a data frame
with each pair's Power, its estimate H of the expected log likelihood
there, and its Density q(Power)), and with powers = "tuned" the
attribute pilot; with method = "mcmc", per_power; along a parameter,
per_value and curve.

## Details

method = "unbiased" (the default): an unbiased estimate of log Z
(Rischard, Jacob and Pillai 2018, arXiv 1810.01382, section 3.1). Each
pair of coupled chains draws its own lambda from a density q on 0, 1,
runs unbiased MCMC with the likelihood raised to that power, and gives
an unbiased estimate of that expectation; divided by q(lambda) it is an
unbiased estimate of log Z (SMC and importance sampling are unbiased for
Z, not log Z). The estimate is the average over pairs, with its standard
error from their spread.

method = "mcmc": power posteriors (Friel and Pettitt 2008). One MCMC
chain at each power of grid (default (0, 1/20, ..., 1)^5, which puts
most powers near 0, where the expectation changes fastest), all in one
MCMC run with the section's termination; the expectation at each power
is the chain's average after its first share discard; log Z by the
trapezoidal rule over the grid. Consistent as the chains lengthen and
the grid refines, but not unbiased, and with no standard error
(attribute per_power: each power's expectation).

method = "smc": one SMC run along the section's annealing schedule, with
its path-sampling estimate (SMC_with_MCMC with estimator = "path": the
trapezoidal rule over the schedule, Zhou, Johansen and Aston 2016); the
section is an SMC section.

The recipe's algorithm section gives the moves and the path: an
annealing sequence, sequence = annealing(power, 0, 1, factors =
[...](https://rdrr.io/r/base/dots.html)), names the factors raised to
the power (its schedule is not used). They must be exact (not estimates:
the expectation of the log of an estimate is not the log likelihood).
The section's estimator = unbiased(burn_in = k, length = l, lag = L)
gives the settings of each pair, as for unbiased_MCMC.

Along a model parameter that the factors read (sequence = parameter(s,
[...](https://rdrr.io/r/base/dots.html), factors =
[...](https://rdrr.io/r/base/dots.html)), e.g. the noise s of yi ~
norm(mu, s)), the estimate is log z(s_K) - log z(s_1), z(s) the evidence
with s held at that value: the integral over s of the expectation of the
derivative in s of the factors that read s (from the gradient), by the
trapezoidal rule, with draws from one MCMC run at each value of grid
(method = "mcmc", default the sequence's values; no move may change s)
or from the generations of one SMC run along the sequence (method =
"smc"). The attributes per_value (each value's expectation) and curve
(log z at each value over log z at the first) give the curve.
bridge_sampling with bridge = "path" gives the same curve without the
trapezoidal rule's error. With method = "unbiased" (a section with
estimator = unbiased(...)), each pair holds its own s, drawn from q on
the interval of the sequence's values (uniform, or with powers = "tuned"
from a pilot at each value of grid, default the sequence's values), and
the average over pairs of H/q(s), with the sign of s_K - s_1, is
unbiased for log z(s_K) - log z(s_1); per_pair gives each pair's Value,
H and Density. Its variance depends on the estimator's settings: a
burn_in and lag long enough for the chains to meet (a few times the
meeting time) keeps each pair's H from having heavy tails.

method = "tempering": simulated tempering, one MCMC chain over theta and
the point of the path (the powers of grid, default (0, 1/20, ..., 1)^5,
or the values of a model parameter s, default the sequence's). The chain
is the section's moves on theta, at the current point, and a random walk
between neighbouring points, with a pseudo-prior c on the points (log z
at each, from bridges on a pilot of a share pilot of the section's
iterations) so that the chain visits them evenly. The estimate of log z
at each point over log z at the first is Rao-Blackwellised: c_k - c_1 +
log mean p(k \| theta) - log mean p(1 \| theta) over the stored states,
p(k \| theta) proportional to q_k(theta) exp(-c_k); its standard error
from batch means. The attributes curve, visits (each point's visits),
pseudo_prior and bridges_estimate (bridges between neighbouring points
from the draws at each, when each point is visited 20 times or more) go
with it. One run replaces the K runs of method = "mcmc", but the chain
must cross the whole path: check visits. With rounds = R (an argument in
...), R - 1 short runs (pilot of the section's iterations each) first
refine the pseudo-prior, each one's Rao-Blackwellised curve becoming the
next one's c; every run has c fixed, so each is a plain MCMC chain.

With powers = "uniform", q is uniform on 0, 1. With powers = "tuned", a
pilot runs pilot_pairs pairs at each power of grid, and q is
proportional to the square root of the mean square of the pairs'
estimates at each power (interpolated linearly between them), the choice
that minimises the estimate's variance (section 3.4); the pilot's cost
is added, and its pairs are not used in the estimate. The chains start
from independent draws from the prior (so the prior must be one that can
be simulated), unless initial_values gives one starting value for every
chain.
