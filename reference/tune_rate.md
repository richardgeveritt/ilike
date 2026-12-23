# Tune the learning rate of a generalised posterior by its predictions.

For each candidate learning rate \\w\\, the posterior \\\pi_w(\theta)
\propto \pi(\theta) \exp\\-w L(\theta)\\\\ is found on training data,
and its posterior predictive, the mixture \\\sum_k W_k P\_{\theta_k}\\
of the model over the weighted particles, is scored on held-out test
data; the best rate has the smallest score. One run of SMC finds every
posterior: the algorithm section `algorithm` anneals the loss factor
alone (`sequence = annealing(power, …, factors = [g])`), and its
schedule is replaced by \\0\\ and the rates, so that each rate is one of
its targets. The SMC's own settings (moves, particles, adaptive targets)
are used.

## Usage

``` r
tune_rate(
  recipe,
  factor,
  rates,
  test = NULL,
  algorithm,
  train = NULL,
  score = c("factor", "log"),
  points = 100,
  current_rate = 1,
  repeats = 1,
  constants = list(),
  seed = 1,
  folds = NULL,
  data = NULL,
  split = c("random", "contiguous", "forward"),
  model_parameter_list
)
```

## Arguments

- recipe:

  A compiled ilike recipe (in the ilike language), or the name of an
  ilike file.

- factor:

  The loss factor: its name in the model or its number (from 1).

- rates:

  The candidate learning rates (positive).

- test:

  The test data: a named list with the data variables (one observation
  per row; vectors are columns). Not given with `folds`.

- algorithm:

  The name of an SMC section annealing the loss factor alone.

- train:

  (optional) The training data, in the same form (default: the model's
  data).

- score:

  (optional) `"factor"` (default) or `"log"`.

- points:

  (optional) The simulations per particle for `score = "factor"`
  (default 100).

- current_rate:

  (optional) The rate the loss factor was compiled with (default 1; for
  a `pro(…)` factor, read from the recipe).

- repeats:

  (optional) The number of runs (default 1).

- constants:

  (optional) A named list of values for the constants of the file, and
  for what its C++ functions read as `parameters["name"]` or
  `proposal_parameters["name"]`; the constants of an imported file are a
  list under the import's name. They override the file's defaults.

- seed:

  (optional) The seed of the random numbers (default 1).

- folds:

  (optional) K: K-fold cross-validation. The rows of `data` are divided
  into K folds (at random, unless `split` says otherwise); each fold is
  the test data of a run on the other folds, and each rate's score is
  the sum over the folds (the predictive score of every observation,
  each predicted by a posterior that did not see it). With it, give
  `data`, not `test` or `train`. The result also has `folds` (each
  fold's table) and `assignment` (each row's fold). `split` chooses how
  the rows are divided.

- data:

  (with `folds`) The data to divide: a named list of the data variables,
  one observation per row.

- split:

  (with `folds`) How the rows are divided: `"random"` (default; for
  exchangeable data); `"contiguous"`, K blocks of consecutive rows in
  their order, each scored by a posterior fitted to the other blocks
  (blocked cross-validation, for data whose dependence is short-ranged);
  or `"forward"`, the same blocks, each from the second on scored by a
  posterior fitted to the blocks before it only (forecasting the next
  block from the past, for time series), so that `folds` has K - 1
  tables, for blocks 2 to K. The test rows are scored as the model
  scores them alone, given the parameters: for a time series, write the
  past a row depends on into the row (lagged values as data, e.g.
  `data = list(y = y[-1], x = y[-n])`).

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

A list: `scores`, a data frame with a row per rate (`rate`, `score`, its
standard deviation `score_sd` over the repeats, `khat`, the Pareto shape
of the weights of the first run's particles at that rate (each rate's
posterior is the run's particles reweighted to it, before that rate's
moves; above 0.7 that reweighting is unreliable: add rates in between,
or more particles), and each parameter's posterior mean and standard
deviation, `mean_theta`, `sd_theta`, … for the first run); `rate`, the
rate with the smallest mean score; and `posteriors`, for each rate, the
first run's particles (`points`, a list of named lists) and their
normalised `log_weights`.

## Details

The score is `"factor"`, the loss factor's own scoring rule (a factor
`sbi(energy_score(…) | kernel_score(…) | mmd(…), …)`): the sum over the
test observations of the score of the predictive, from `points`
simulations at each particle pooled with the particles' weights (for
`mmd`, \\n\\ times the squared MMD between the predictive and the test
observations); or `"log"`, for a loss that is minus a log likelihood (a
likelihood with `rate = w`, or the log score): minus the log predictive
density of the test observations, \\-\sum_i \log \sum_k W_k p(y_i \mid
\theta_k)\\, with \\\log p(y_i \mid \theta)\\ the loss factor's value at
one test observation divided by `current_rate` (so the factor's data
must not have sizes compiled into the model: a function reading the
data's length, not a loop to a constant; a likelihood written as
statements must loop over its data's size, `for (i in 1:length(y))`,
which is read at run time). For a `pro(…)` factor the predictive of each
particle is the mixture over its copies, so `score = "factor"` with a
`pro` scoring rule tunes the rate of a predictively oriented posterior.
Each score is a Monte Carlo estimate: compare rates by more than its
error (`repeats > 1` runs the whole tuning again with other seeds and
reports the scores' standard deviation).
