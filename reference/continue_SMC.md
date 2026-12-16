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
  model_parameter_list = list(),
  seed = NULL,
  ...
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
  then the section's own points beyond it).

- number_of_particles:

  (optional) The number of particles (default: the stored run's).

- model_parameter_list:

  (optional) Values for the constants of the model.

- seed:

  (optional) The seed of the random numbers.

- ...:

  Other arguments of
  [`SMC_with_MCMC`](https://richardgeveritt.github.io/ilike/reference/SMC_with_MCMC.md).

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
counted in terms, from its `from`). Other factors that are estimated
(simulation-based likelihoods, filters) are refused, since a particle's
estimate is part of its state and is not kept with the stored run.
Continuations can be chained: each writes, beside its results, the data
it used and the total log evidence, which the next one reads.
