# Leave-one-out and K-fold predictive accuracy from one posterior sample

How well the model predicts observations it has not seen, without
refitting it: for each observation \\i\\, the sample of the posterior
given all the data is reweighted to the posterior without \\i\\ (each
point's weight divided by its likelihood of \\y_i\\), and the result is
the log predictive density \\\log \sum_s W^{(-i)}\_s p(y_i \mid
\theta_s)\\. Their sum, `elpd`, compares models, or learning rates; it
is minus
[`tune_rate`](https://richardgeveritt.github.io/ilike/reference/tune_rate.md)'s
log score on the same split. With `folds = K` a fold of rows is left out
at a time, and a fold's value is the sum of its rows' log predictive
densities (each given the posterior without the fold), as in
`tune_rate`.

## Usage

``` r
leave_out(
  sample,
  recipe,
  factor,
  data = NULL,
  folds = NULL,
  split = c("random", "contiguous", "forward"),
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

  The sample: the folder of an MCMC, IS or SMC run's output, or its
  loaded output, as for
  [`reweight`](https://richardgeveritt.github.io/ilike/reference/reweight.md).

- recipe:

  The compiled ilike recipe the sample was drawn from, or the name of
  its ilike file.

- factor:

  The likelihood factor: its name in the model or its number (from 1).

- data:

  (optional) The observations, a named list of the factor's data
  variables, one observation per row. Needed for a factor not written as
  model statements (a function, say), which is then evaluated at one row
  at a time; a likelihood written as statements, or a `pro(...)` factor
  of one, is split into its terms without it.

- folds:

  (optional) K: leave out a fold of rows at a time instead of one row.

- split:

  (optional, with `folds`) `"random"` (default) or `"contiguous"` (K
  blocks of consecutive rows), as in `tune_rate`. Forecasting each block
  from the past alone (`"forward"`) needs a posterior that has not seen
  the future: use `tune_rate(..., split = "forward")`.

- smoothing:

  (optional) `"none"` (default) or `"pareto"`.

- current_rate:

  (optional) The factor's rate (default: as compiled, for a factor with
  a rate; otherwise 1).

- min_ess:

  (optional) The smallest effective sample size of a reliable
  reweighting (default 100).

- burn_in:

  (optional) For a Markov chain, the number of stored iterations to drop
  from each chain (default 0).

- constants:

  (optional) A named list of values for the constants of the file, and
  for what its C++ functions read as `parameters["name"]` or
  `proposal_parameters["name"]`; the constants of an imported file are a
  list under the import's name. They override the file's defaults.

- seed:

  (optional) The seed of the folds and of a scoring rule computed by
  simulation (default 1). A factor that is an estimate of a likelihood
  is refused.

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

A list: `pointwise`, a data frame with a row per observation (or fold):
`row` (or `fold`), `elpd`, `khat`, `ess` and `reliable`; `elpd`, their
sum; `unreliable`, the rows (or folds) whose reweighting is unreliable;
and, with `folds`, `assignment` (each row's fold).

## Details

Each row or fold has the Pareto shape \\\hat k\\ of its weights and
their effective sample size, as in
[`reweight`](https://richardgeveritt.github.io/ilike/reference/reweight.md):
with \\\hat k\\ above \\\min(0.7, 1 - 1/\log\_{10} S)\\, or the
effective sample size below `min_ess`, the reweighting is unreliable,
and that observation's value should come from a run without it. A large
\\\hat k\\ also says that the posterior depends strongly on that
observation (an outlier, or a point of high leverage). For a likelihood
with a learning rate \\w\\ (`rate y = w`), the posterior without \\i\\
drops the term \\w \log p(y_i \mid \theta)\\, and the predictive density
is the model's, \\p(y_i \mid \theta)\\. For a `pro(...)` factor, \\p(y_i
\mid \theta)\\ is the mixture over the copies.
