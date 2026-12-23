# Choose the learning rate of a generalised posterior.

A generalised (Gibbs) posterior is \\\pi(\theta) \exp\\-w L(\theta)\\\\,
with a loss \\L\\ in place of the log likelihood (a factor written with
`loss(…)`, a scoring rule `sbi(energy_score(…), …)`, or a likelihood
with `rate = w`). The learning rate \\w\\ sets the posterior's spread.
This function proposes a value of \\w\\ for the factor `factor`, by one
of the rules of Bissiri, Holmes and Walker (2016), without running the
posterior:

- `method = "reference"`:

  The loss's changes between parameter values are matched with a
  reference factor's: \\w\\ is the median, over pairs \\(\theta,
  \theta')\\ drawn from the prior, of \\\\L\_{ref}(\theta) -
  L\_{ref}(\theta')\\ / \\L(\theta) - L(\theta')\\\\, where
  \\-L\_{ref}\\ is the log of the reference factor (e.g. a likelihood,
  or a synthetic likelihood), so that the two posteriors have about the
  same scale (as Pacchiardi, Khoo and Dutta do to compare scoring
  rules).

- `method = "unit_information"`:

  The expected loss of one observation is matched with the prior's
  information: \\w = E\_\pi\[\log\\\pi(\hat\theta\_\pi) /
  \pi(\theta)\\\] \big/ \\L(\hat\theta) / (n - p)\\\\, with
  \\\hat\theta\_\pi\\ the prior's mode, \\\hat\theta\\ the loss's
  minimiser, \\n\\ the number of observations and \\p\\ the number of
  parameters. It assumes the loss of each observation is 0 at its own
  minimum over \\\theta\\ (as for \\\|y - \theta\|\\ or \\(y -
  \theta)^2\\); a flat prior gives no information, and is refused.

- `method = "information"`:

  The information matching of Lyddon, Holmes and Walker (2019): the
  trace of the generalised posterior's asymptotic precision, \\w J\\, is
  matched with that of the loss-likelihood bootstrap's, \\J I^{-1} J\\:
  \\w = \mathrm{tr}(J I^{-1} J^T) / \mathrm{tr}(J)\\, with \\J = n^{-1}
  \sum_i \nabla^2 \ell_i(\hat\theta)\\ and \\I = n^{-1} \sum_i \nabla
  \ell_i(\hat\theta) \nabla \ell_i(\hat\theta)^T\\ at the loss's
  minimiser, \\\ell_i\\ the loss of observation \\i\\. For a loss
  written as model statements, each term is one observation's loss; for
  a loss written as a function or a scoring rule, give the data
  (`data`): the factor is evaluated at one row at a time (its data must
  not have sizes compiled into the model). The derivatives are by
  central differences (`step`); for an estimated loss (evaluated with
  common random numbers), a larger step than the default smooths over
  the estimate's kinks.

- `method = "coverage"`:

  The general posterior calibration of Syring and Martin (2019): \\w\\
  is the rate at which the posterior's credible regions of level `level`
  have that coverage. For each of `bootstraps` resamples of the data's
  rows (`data`, drawn with replacement), the posteriors at every rate in
  `rates` come from one run of the SMC section `algorithm` (which
  anneals the loss alone, as for
  [`tune_rate`](https://richardgeveritt.github.io/ilike/reference/tune_rate.md));
  a rate's coverage is the share of resamples whose credible region
  contains the loss's minimiser on the whole data. The region is the
  posterior's ellipsoid: the points whose Mahalanobis distance from the
  posterior mean (with the posterior covariance) is within the `level`
  quantile of the particles' own distances. The coverage falls as the
  rate grows, and \\w\\ is where it crosses `level`, by linear
  interpolation in \\\log w\\ between the rates (in place of the paper's
  stochastic approximation, which needs a new run per step). Each rate's
  coverage is an estimate from `bootstraps` resamples.

The factor's value at \\\theta\\ is taken to be \\-w_0 L(\theta)\\,
where \\w_0\\ is the rate it was compiled with (`current_rate`). An
estimated loss (a scoring rule) is evaluated with new simulations at
each point for `"reference"`, and with the same seed at every point
(common random numbers, a fixed function of \\\theta\\) for the
minimisations of `"unit_information"`.

## Usage

``` r
calibrate_rate(
  recipe,
  factor,
  method = c("reference", "unit_information", "information", "coverage"),
  reference = NULL,
  reference_recipe = NULL,
  current_rate = 1,
  pairs = 200,
  observations = NULL,
  minimiser = NULL,
  data = NULL,
  step = 1e-04,
  algorithm = NULL,
  rates = NULL,
  level = 0.95,
  bootstraps = 100,
  constants = list(),
  seed = 1,
  model_parameter_list
)
```

## Arguments

- recipe:

  A compiled ilike recipe (in the ilike language), or the name of an
  ilike file.

- factor:

  The loss factor: its name in the model (e.g. `"score"`) or its number
  (from 1).

- method:

  `"reference"`, `"unit_information"`, `"information"` or `"coverage"`.

- reference:

  (`"reference"` only) The reference factor: its name or number, in
  `reference_recipe`.

- reference_recipe:

  (optional) The recipe holding the reference factor (default:
  `recipe`); it must have the same parameters.

- current_rate:

  (optional) The rate the loss factor was compiled with (default 1; for
  a `pro(…)` factor, read from the recipe).

- pairs:

  (optional) The number of pairs of prior draws (`"reference"`) or of
  prior draws (`"unit_information"`); default 200.

- observations:

  (`"unit_information"` only) The number of observations \\n\\.

- minimiser:

  (optional, `"unit_information"`, `"information"` and `"coverage"`) The
  loss's minimiser, a named list (e.g. from
  [`maximise`](https://richardgeveritt.github.io/ilike/reference/maximise.md)
  on the loss factor); by default it is found with `optim`.

- data:

  (`"information"`, for a loss not written as model statements, and
  `"coverage"`) The data, a named list of the data variables with one
  observation per row (vectors are columns).

- step:

  (optional, `"information"`) The central differences' step, relative to
  `max(1, |x|)` (default `1e-4`).

- algorithm:

  (`"coverage"`) The name of an SMC section annealing the loss alone.

- rates:

  (`"coverage"`) The rates at which the coverage is estimated (positive;
  a grid wide enough for the coverage to cross `level`).

- level:

  (optional, `"coverage"`) The credible regions' level, \\1 - \alpha\\
  (default 0.95).

- bootstraps:

  (optional, `"coverage"`) The number of bootstrap resamples (default
  100).

- constants:

  (optional) A named list of values for the constants of the file, and
  for what its C++ functions read as `parameters["name"]` or
  `proposal_parameters["name"]`; the constants of an imported file are a
  list under the import's name. They override the file's defaults.

- seed:

  (optional) The seed of the random numbers (default 1).

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

A list: `rate`, the proposed learning rate; `method`; and, for
`"reference"`, `ratios` (one per pair); for `"unit_information"`,
`prior_information` (the numerator), `unit_loss` (the denominator),
`prior_mode` and `minimiser`; for `"information"`, `J`, `I`,
`observations` and `minimiser`; for `"coverage"`, `coverage` (a data
frame of the rates and their estimated coverages), `level` and
`minimiser`.

## Details

A predictively oriented factor, `pro(lik, copies = m, rate = w)`, is
calibrated on its diagonal, where all copies are equal: there its target
is the \\m\\-th power of the generalised posterior at rate \\w/m\\, so
the rule gives that posterior's rate \\w_G\\ (returned as `gibbs_rate`)
and the proposed rate is \\m w_G\\ (the scale of Bayes when \\w_G = 1\\,
as for the log score with its own likelihood as reference). The points
are one copy's parameters, the factor's own rate is read from the recipe
(`current_rate` is not used), and the prior factor, which holds every
copy's prior, is divided by \\m\\. `"coverage"` is refused for it: a
predictively oriented posterior is meant not to concentrate on one
parameter value.
