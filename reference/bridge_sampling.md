# Bridge sampling for the log evidence

The log evidence, log Z, by bridge sampling (Meng and Wong 1996; Gelman
and Meng 1998, section 3.2): from draws of the posterior p(theta \| y) =
q1(theta)/Z, with q1 = p(theta) p(y \| theta), and draws of a proposal
density g with a known normalising constant, the ratio Z of the two
normalising constants by Meng and Wong's optimal iterative estimator \`r
= \[(1/n_g) sum_g l/(s_1 l + s_g r)\] / \[(1/n_1) sum_1 1/(s_1 l + s_g
r)\]\`, l = q1/g, iterated to convergence from r = 1 (on the log scale).
Each iterate is a consistent estimate; the limit has the smallest
asymptotic error for independent draws. The proposal is a normal with
the mean and covariance of one half of the posterior draws, and the
other half enter the estimator (as in Overstall and Forster 2010 and
Gronau et al. 2017), so that the proposal does not depend on the draws
it is compared with.

## Usage

``` r
bridge_sampling(
  recipe,
  algorithm = NULL,
  samples = NULL,
  burn_in = 0.1,
  seed = 1,
  tolerance = 1e-10,
  max_iterations = 1000,
  transform = TRUE,
  constants = list(),
  bridge = "normal",
  sampler = "mcmc",
  grid = NULL,
  discard = 0.1,
  initial_values = NULL,
  pilot = 0.2,
  ...,
  model_parameter_list
)
```

## Arguments

- recipe:

  A compiled ilike recipe, or an ilike file, or a vector of ilike files.

- algorithm:

  (optional) The name of the algorithm section (an MCMC section, for the
  posterior draws, or the section the recipe evaluates with).

- samples:

  (optional) The posterior draws: the output of load_mcmc_output (after
  any burn-in). Without it, bridge_sampling runs MCMC on the section.

- burn_in:

  (optional) Without samples: the share of the MCMC run left out
  (default 0.1).

- seed:

  (optional) The seed of the MCMC run and the proposal's draws (default
  1).

- tolerance:

  (optional) The iteration stops when log r changes by less than this
  (default 1e-10).

- max_iterations:

  (optional) The most iterations (default 1000). With bridge = "path",
  the bridges are along the algorithm section's annealing path instead
  (Meng and Wong's multiple bridges; Gelman and Meng 1998, eq. 37, of
  which path sampling is the limit): the section's \`sequence =
  annealing(power, ..., factors = \[...\])\` (with \`from = \[...\]\`
  for a path between two models, the estimate then the log ratio of
  their evidences) gives the path, and draws at each power come from one
  MCMC run per power of grid (sampler = "mcmc", default grid (j/20)^5,
  the section an MCMC section) or from the generations of one annealing
  SMC run of the section (sampler = "smc", an SMC section). Between
  neighbouring powers the log ratio of the two densities at a draw is
  the difference of the powers times U (the log likelihood of the
  factors annealed in less that of those annealed out), so each bridge
  needs only the draws' U, read from the runs' factor outputs (the
  factors must be exact). log Z is the sum of the bridges' log ratios.
  Each bridge's shares and error use the effective sizes of its two sets
  of draws: the weights' for SMC, a batch-means estimate for each MCMC
  run. With MCMC the estimate has a small bias that shrinks as the runs
  lengthen (the ratio estimator's, of order one over the effective
  number of draws, summed over the bridges); with SMC the reported error
  treats the generations as independent, which they are not, and is too
  small (repeated runs give the real spread). This needs no normal
  approximation, so it suits posteriors far from normal.

  With grid = "tuned", a pilot run on the default points (a share pilot
  of the section's iterations) measures each bridge's spread of log
  ratios, its length along the path; the same number of points is then
  placed so that every bridge has the same length (the thermodynamic
  length, which makes the bridges' variances alike), and the estimate is
  from a full run on them (attributes pilot and grid). With bridge =
  "path", the attribute path_sampling gives path sampling's estimate
  from the same draws (the expectation at each point of the derivative
  of log q along the path, in the attribute per_point, by the
  trapezoidal rule), for comparison.

  Along a model parameter, the attribute cdf gives Gelman and Meng's
  (1998, (16)-(17)) estimate of the cdf of s read as having density
  z(s): the posterior cdf of s under a uniform prior on the interval of
  its values (the trapezoidal rule on exp(log z) at the path's values).
  path_sampling's results along a parameter carry it too.

  The path can also run along a model parameter that the factors read,
  with \`sequence = parameter(s, \[...\], factors = \[...\])\` in the
  section (for example the noise s of \`y\[i\] ~ norm(mu, s)\`; factors
  names those that read s). The estimate is then log z(s_K) - log
  z(s_1), z(s) the evidence with s held at that value (a marginal
  likelihood as a function of s). The draws at each value come from one
  MCMC run held there (sampler = "mcmc", grid default the sequence's
  values; no move may change s) or from the generations of one SMC run
  along the sequence (sampler = "smc"); each bridge's log ratios are the
  differences of the named factors evaluated at the two values of s at
  each draw. The attribute curve gives log z at each value over log z at
  the first (for an annealing path, over z at power 0), with its
  standard error.

- transform:

  (optional) If TRUE (the default), bounded parameters are mapped to the
  real line (above).

- constants:

  (optional) A named list of values for the constants of the file, and
  for what its C++ functions read as `parameters["name"]` or
  `proposal_parameters["name"]`; the constants of an imported file are a
  list under the import's name. They override the file's defaults.

- bridge:

  (optional) "normal" (the default: a normal fitted to the posterior
  draws) or "path" (bridges along the section's annealing path).

- sampler:

  (optional) With bridge = "path": "mcmc" (one MCMC run per power of
  grid, the default), "smc" (one annealing SMC run) or "tempering" (one
  simulated tempering chain, as path_sampling(method = "tempering"), its
  draws grouped by the point visited; each point needs 20 visits; its
  Rao-Blackwellised estimate in the attribute rao_blackwellised, which
  is to be preferred: the bridges' standard error understates their
  error, the draws at a point not being contiguous).

- grid:

  (optional) With bridge = "path" and sampler = "mcmc": the powers
  (default (0, 1/20, ..., 1)^5), or along a parameter its values
  (default the sequence's); or "tuned": as many points, placed from a
  pilot run (below).

- discard:

  (optional) With bridge = "path" and sampler = "mcmc": the share of
  each run left out (default 0.1).

- initial_values:

  (optional) With bridge = "path" and sampler = "mcmc": one starting
  value for every run (default: independent draws from the prior). With
  bridge = "normal" and no samples: the starting values of its MCMC run,
  as in
  [`MCMC`](https://richardgeveritt.github.io/ilike/reference/MCMC.md).

- pilot:

  (optional) With grid = "tuned": the share of the section's iterations
  for the pilot run (default 0.2).

- ...:

  With bridge = "path": other arguments of MCMC or SMC_with_MCMC.

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

A data frame with one row: Estimate (of log Z), StandardError,
Iterations, Draws (the posterior draws in the estimator, as many as the
proposal's), with the attributes proposal (its mean and covariance) and
transforms. With bridge = "path", Draws counts every point's, the
attribute bridges gives each bridge's powers or values (From, To),
LogRatio and Iterations, and the attribute curve each point's Value,
LogRatio (log z there over log z at the first point) and StandardError.

## Details

The posterior draws come from MCMC: give samples (the output of
load_mcmc_output) or let bridge_sampling run the recipe's algorithm
section (an MCMC section, with a termination). The log posterior is
evaluated at every draw (evaluate_log). The parameters must be real
numbers (scalars or vectors); discrete and matrix-valued parameters are
refused.

A parameter with a bounded support (from its prior: gamma, lnorm, exp,
invgamma, the half distributions, chisq and weibull, positive; beta,
between 0 and 1; unif(a, b) and tnorm with bounds given as numbers) is
mapped to the real line first, as transform = auto maps it for moves
(log with one bound, logit with two), and the estimator works there,
with the posterior's density times the map's Jacobian, whose normalising
constant is the same Z (Gronau et al. 2017, section 4). A normal fits
the mapped draws far better than the bounded ones. Set transform = FALSE
to work on the parameters' own scale (the normal then puts some draws
outside the support, which only lowers the estimate's precision).
Simplex, covariance and correlation parameters are refused. So is a
model in which the parameters change a normalising constant that is not
known, or is estimated (normaliser = sav(...)): the density of each draw
needs its exact value. (A path, below, is refused only if it changes the
factors of that distribution.) For the same reason a likelihood that is
an estimate is refused: by a particle or ensemble Kalman filter, from
simulated data (sbi), or an integral by is(...) or smc(...). Along a
path only the factors that it changes have to be exact.

The standard error is that of the estimate of log Z from
Fruhwirth-Schnatter (2004), with the variance of the posterior draws'
term from batch means (the draws are an MCMC run's, so correlated); the
proposal's draws are independent.
