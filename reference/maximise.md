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
  model_parameter_list = list(),
  seed = 1,
  refine = NULL,
  ...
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

- model_parameter_list:

  (optional) Values for the constants of the model.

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
starts from it.
