# Find a root of a function by stochastic approximation.

Runs an algorithm section whose moves are
`robbins_monro(x, h = cpp::h, ...)` (the ilike book, section
"Optimisers"): each iteration moves x towards a zero of h, a C++
function of the file,
`Parameters h(RandomNumberGenerator &rng, const Parameters &parameters)`,
returning h's value under x's name. h may be noisy (it may draw from
rng, e.g. a simulation): the gain a_k = rate/(k + 1 + offset)^decay then
averages the noise out (Robbins and Monro 1951), and the Polyak average
of the second half of the path estimates the root. With
`jacobian = spsa(c = ...)` the step is Newton's, x \<- x - a_k Jbar^-1
h(x), with Jbar the running mean of Jacobian estimates from h at x +- c
Delta (Spall 2000). Each chain is a restart. End the run with
`termination = converged(gradient = 1e-8)` (stops when \|h\| is that
small: for an exact h) or `termination = iterations(n)`.

## Usage

``` r
find_root(
  recipe,
  initial_values = list(),
  results_name = "",
  results_path = getwd(),
  algorithm = NULL,
  model_parameter_list = list(),
  seed = 1,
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

- ...:

  Other arguments of
  [`MCMC`](https://richardgeveritt.github.io/ilike/reference/MCMC.md)
  (e.g. `number_of_chains`).

## Value

A list: `root`, each chain's last point (a list of named lists);
`average`, the mean of the second half of each chain's path (the
estimate for a noisy h); `h_norm`, each chain's last \|h\|;
`iterations`; `variables`; and `path`, the loaded path.
