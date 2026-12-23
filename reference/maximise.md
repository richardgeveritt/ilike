# Find a mode or a maximum likelihood with optimiser moves.

Runs an algorithm section whose moves are optimisers (`sgd`, `adam`,
`newton` or `lbfgs`; the ilike book, section "Optimisers") and reports
the result: each chain is a restart. The objective is the log of the
moves' factors: the posterior's mode by default, the likelihood's
maximum when the moves are given `factors = [...]` without the prior.
The path is written as `MCMC` writes a chain (load it with
`load_mcmc_output`). End the run with
`termination = converged(gradient = 1e-8)` (stops when the gradient is
that small) or `termination = iterations(n)`.

## Usage

``` r
maximise(
  recipe,
  initial_values = list(),
  results_name = "",
  results_path = getwd(),
  algorithm = NULL,
  constants = list(),
  seed = 1,
  refine = NULL,
  ...,
  model_parameter_list
)
```

## Arguments

- recipe:

  A compiled ilike recipe, or the name of an ilike file.

- initial_values:

  (optional) A list of starting points, one per chain (a named list
  each).

- results_name:

  (optional) A folder for the path; by default a temporary one, removed
  afterwards.

- results_path:

  (optional) Where results_name is made (default: the working
  directory).

- algorithm:

  (optional) The name of the algorithm section (needed when the recipe
  has several).

- constants:

  (optional) A named list of values for the constants of the file, and
  for what its C++ functions read as `parameters["name"]` or
  `proposal_parameters["name"]`; the constants of an imported file are a
  list under the import's name. They override the file's defaults.

- seed:

  (optional) The seed of the random numbers (default 1).

- refine:

  (optional) For a section annealing beyond power 1 (a global search):
  the name of a section of local optimisers (e.g. lbfgs), run from the
  best particle found; give it the same objective (factors).

- ...:

  Other arguments of
  [`MCMC`](https://richardgeveritt.github.io/ilike/reference/MCMC.md)
  (e.g. `number_of_chains`), or of
  [`SMC_with_MCMC`](https://richardgeveritt.github.io/ilike/reference/SMC_with_MCMC.md)
  for an annealing section.

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

A list: `optimum`, each chain's last point (a list of named lists);
`average`, the mean of the second half of each chain's path
(Polyak-Ruppert averaging, for noisy gradients); `objective`, the log of
the moves' factors at each optimum; `hessian`, the Hessian of that
objective at the first chain's optimum with respect to the moved
variables (on the model's scale; from the model's second derivatives,
NULL with a warning where a factor has none), with `variables` naming
its order; `gradient_norm`, each chain's last gradient norm;
`iterations`, each chain's number of iterations; `path`, the loaded
path; and `factors`, the factors of the objective (numbered from 1; all
when NULL). For a section whose sequence is annealing beyond power 1
(`sequence = annealing(power, [0, 1, 1000])`; the ilike book, section
"SMC sequence"), the search is global: SMC_with_MCMC (or, with one
particle and a fixed schedule, simulated annealing) follows the annealed
targets, and the list has `optimum`, the particle of the last generation
with the largest objective (the factors annealing raises: the
likelihood's, or with `objective = posterior` or `whole_posterior` all
of them), `objective`, `particles` and `particle_objectives` (the last
generation), `iterations` (the number of targets), `hessian`, `method`
("annealing") and, with `refine`, `annealed_optimum` and
`annealed_objective` (before the local optimisers) and
`refine_iterations`. With an annealing section, `best` and
`best_objective`: the best point seen, of every generation reweighted at
powers of 1 or more (each particle's objective read from its incremental
weight, with no extra evaluations) and of the last generation; `refine`
starts from it. For a section with
`move t = saem(theta, iterations = K, ...)` beside moves on latent
variables (the ilike book, section "Latent variables: SAEM"), SAEM: one
start in `initial_values`; the list has `optimum` (theta's last value),
`average` (the mean of the second half of the steps after the burn-in),
`path` (theta and the gain at every step), `iterations` (the steps
taken), `variables`, `factors`, `method` ("saem") and `objective` (NA:
the marginal likelihood is not computed). After the steps, theta is held
at the average for `information = L` more generations (default 10): from
them, Louis' identity estimates the observed information I, and the list
has `hessian` (-I, labelled by theta's elements), `standard_errors` (the
square roots of the diagonal of I's inverse; NA with a warning if I is
not positive definite; for a probability vector, the inverse of I
restricted to the directions that keep its sum at 1) and
`information_generations`; with `information = 0`, `hessian` and
`standard_errors` are NULL. With `information = averaged` no generations
are held: Louis' two terms are averaged through the steps (saem with its
gains, pgd over the steps of the average), and `information_averaged` is
TRUE. `information_mc_error` and `standard_errors_mc_error` are the
Monte Carlo standard deviations of I's elements and of the standard
errors (from the spread of the generations' or steps' estimates, with
batch means for correlated steps). With
`stop = converged(score = z, window = m)` the steps end once the
particles' mean score, averaged over the last m steps, is within z of
its standard error of 0 (`stopped_by_score` is then TRUE). With
`objective = likelihood` (in saem or pgd) the prior of theta is left out
of the steps, the information and the score: the result is the maximum
likelihood estimate, its standard errors and `hessian` the likelihood's
(the default, `objective = posterior`, gives the posterior mode). With
`move t = pgd(theta, iterations = K, ...)` the same, from gradient steps
(`method` "pgd"; no burn-in). With `pgd(..., weights = ratio)` or
`saem(..., weights = ratio)` the particles are reweighted when theta
changes (each step shortened to keep the conditional effective sample
size), and `path` also has `log_evidence`: the running estimate of log
p(y \| theta) + log p(theta) at each step's theta (log p(y \| theta)
with `objective = likelihood`; the first particles are drawn with theta
at its start), and `objective` is its last value. That is at `average`,
not at `optimum`: after the last step theta is held at the average for
the standard errors, and the last row of `log_evidence` is there too
(with `information = 0` or `averaged` nothing is held, and both are at
`optimum`). It is reliable with an annealed section: without one, the
first step is a single importance step and the estimate can be far too
low. With `sequence = annealing(power, ...)` in the section, the power
at each step is beside it, and a warning is given if the steps ended
before the power reached 1 (for saem, also if it reached 1 after the
burn-in); the `fraction` column is the part of each proposed step taken.
