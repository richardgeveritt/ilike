# Continue an SMC run over the data when new observations arrive.

A run of
[`SMC_with_MCMC`](https://richardgeveritt.github.io/ilike/reference/SMC_with_MCMC.md)
whose sequence takes in the data in the given order
(`sequence = data(fraction, …, order = given)`) has ended with the
posterior given the data so far. When new observations arrive,
`continue_SMC` carries on from its final generation instead of starting
again: the new rows are appended to the data, and an SMC over the data
starts where the stored run ended (the old data's share of all the data)
and takes in the new rows with the same section's moves and settings.
Its estimate is of \\\log p(y\_{\mathrm{new}} \mid y\_{\mathrm{old}})\\;
the total log evidence, the stored run's plus it, is an attribute.

## Usage

``` r
continue_SMC(
  results,
  data,
  recipe,
  results_name = "",
  results_path = getwd(),
  algorithm = NULL,
  schedule = NULL,
  number_of_particles = NULL,
  constants = list(),
  seed = NULL,
  store_output = TRUE,
  ...,
  model_parameter_list
)
```

## Arguments

- results:

  The results directory of the run to continue (an `SMC_with_MCMC` run,
  or an earlier continuation).

- data:

  The new observations: a named list with the new rows of each data
  variable that grows (one observation per row; vectors are columns),
  appended to the data of the run continued. Every variable given must
  grow by the same share.

- recipe:

  The compiled recipe (or file) of the run continued.

- results_name, results_path:

  Where the continuation's results go: a new directory, needed (the run
  continued is left unchanged, and a later continuation reads this one).

- algorithm:

  (optional) The SMC section (default: the recipe's only one).

- schedule:

  (optional) The fractions of all the data for the sequence's fixed
  points, the first being the old data's share (default: that share,
  then the section's own points beyond it; with a filter, each new
  observation in turn).

- number_of_particles:

  (optional) The number of particles (default: the stored run's).

- constants:

  (optional) A named list of values for the constants of the file, and
  for what its C++ functions read as `parameters["name"]` or
  `proposal_parameters["name"]`; the constants of an imported file are a
  list under the import's name. They override the file's defaults.

- seed:

  (optional) The seed of the random numbers.

- store_output:

  (optional) Whether the continuation's simulation-based factors keep
  their final simulations (`store_output` of their estimators, for this
  run only; default TRUE), so that the continuation can itself be
  continued exactly. FALSE writes much smaller result files, and a later
  continuation then draws new simulations at its restart, losing
  effective sample size there.

- ...:

  Other arguments of
  [`SMC_with_MCMC`](https://richardgeveritt.github.io/ilike/reference/SMC_with_MCMC.md).

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

The estimate of \\\log p(y\_{\mathrm{new}} \mid y\_{\mathrm{old}})\\,
with attributes `log_evidence` (the total, the stored run's plus the
estimate), `start` (the old data's share) and `continued` (the directory
continued).

## Details

The stored final generation is resampled to equal weights (systematic
resampling, `number_of_particles` particles), and each particle is
evaluated once at the stored run's last target. The likelihood must loop
over its data's size (`for (i in 1:length(y))`), which is read when the
model runs; a model that fixes the data's size when compiling is
refused. A prequential scoring rule continues exactly: each particle's
estimates of the old rows' terms are written with the stored run and put
back, and only the new rows are forecast (its share of the data is
counted in terms, from its `from`). A filter that the data sequence
takes in one observation at a time (SMC\\^2\\: `pf(...)`, `kf(...)`,
`enkf(...)` or `forward(...)` in `data(fraction, ..., factors = [...])`)
continues exactly too: each particle's filter at the stored run's end (a
particle filter's particles and weights, an ensemble Kalman filter's
members, a Kalman filter's mean and covariance, with its estimate) is
read back. The filter's `ssm(..., last_index = ...)` is raised by the
number of new rows, each row being one observation, and a hidden Markov
model's `forward(...)`, which keeps nothing between steps, needs only
that. A particle or ensemble Kalman filter with the exchange step starts
from the stored run's last number of particles or members. A filter that
keeps a path among the parameters (`path = x`) and a state-space model
written as model statements whose number of times is fixed when
compiling are refused (a hidden Markov model written with loops to the
data's size, `for (t in 2:length(y))`, continues); a last index written
`length(y) - 1` is read from the data. A simulation-based likelihood
(`sbi(...)` with `sl`, `energy_score`, `kernel_score`, `mmd`, with or
without `pro`, or the ABC kernels `euclidean_uniform_abc`,
`lp_uniform_abc`, `gaussian_abc`, in the data sequence or outside it)
continues exactly when its estimator was given `store_output = TRUE`:
the run continued then wrote each final particle's simulations (and a
generator's noise), and each particle's estimate is made again from
them, so that it is the stored run's. With `store_output = FALSE` (the
default) only the estimates are written, which keeps the result files
small: the continuation then starts from the run's previous point of the
sequence (where the final particles' records and the weights written
with them are) and takes its last step again, each particle drawing new
simulations weighted by the exchange of its stored estimate for theirs.
That is exact, but it loses effective sample size at the restart, and
`continue_SMC` warns of it. The continuation's own run keeps its
simulations unless `store_output = FALSE` is given here. A kernel
score's or MMD's bandwidth must be given (`bandwidth = ...`): the
default, the median distance between observations, changes with new
rows. For an MMD, whose term in the observations only is that of all the
data, the stored total log evidence is moved to the new data's term. The
ABC likelihoods on discrepancies (`wasserstein_abc`, `mmd_abc`),
importance sampling likelihoods (`integrate u with is(...)`, not
`by = element`) and normalising constants' estimates
(`normaliser = sav(...)`) outside the data sequence keep only their
estimates: they continue from the previous point of the sequence by the
exchange step, with a warning. Debiased estimates (`debias = ...`) are
refused. A sequence that takes in only filters needs no `order = given`:
a filter takes in its observations in time order. The recipe must have
the stored run's data: a run over the data keeps a record of them (each
variable's rows and two sums), and a recipe with other data, or the same
rows in another order, is refused. Continuations can be chained: each
writes, beside its results, the data it used and the total log evidence,
which the next one reads.
