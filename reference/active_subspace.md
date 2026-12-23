# Estimate an active subspace.

Estimates the active subspace of the likelihood with respect to one
vector variable \\\theta\\ (Constantine, Kent and Bui-Thanh, 2016): the
leading eigenvectors of \$\$\hat{C} = \sum_m w_m \nabla \log l(\theta_m)
\nabla \log l(\theta_m)^T,\$\$ where \\l\\ is the product of the
likelihood factors (all factors except the priors, unless `index` is
given) and the points \\\theta_m\\ are given or drawn from the prior.
The directions in which the gradient of the log-likelihood varies most
are the active directions; the rest are inactive.

## Usage

``` r
active_subspace(
  recipe,
  variable,
  points = NULL,
  parameters = list(),
  weights = NULL,
  draws = 1000,
  k = 0.9,
  index = NULL,
  constants = list(),
  algorithm = NULL,
  seed = NULL,
  model_parameter_list
)
```

## Arguments

- recipe:

  A compiled ilike recipe, or the name of an ilike file.

- variable:

  The name of the variable (a vector) whose active subspace is
  estimated.

- points:

  (optional) A matrix with one row per point, giving the elements of
  `variable` (in R's column-major order for a matrix variable). Default:
  `draws` points from the prior.

- parameters:

  (optional) A named list with the values of the other variables at
  every point (used only with `points`).

- weights:

  (optional) Non-negative weights of the points, e.g. the weights of SMC
  particles. Default: equal weights.

- draws:

  (optional) The number of prior draws when `points` is not given
  (default 1000).

- k:

  (optional) The dimension of the active subspace: a whole number, or a
  number in (0, 1), the smallest dimension whose eigenvalues account for
  this fraction of the trace of \\\hat{C}\\ (default 0.9).

- index:

  (optional) The factors whose gradients are used, numbered from 1
  (default: all factors except the priors).

- constants:

  (optional) A named list of values for the constants of the file, and
  for what its C++ functions read as `parameters["name"]` or
  `proposal_parameters["name"]`; the constants of an imported file are a
  list under the import's name. They override the file's defaults.

- algorithm:

  (optional) For a recipe with several algorithm sections: the name of
  one.

- seed:

  (optional) The seed for the prior draws (and for gradients estimated
  by simulation).

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

A list with `values` (the eigenvalues of \\\hat{C}\\, decreasing),
`vectors` (the eigenvectors, one per column, each with its largest
element positive), `k`, `A` (the first `k` eigenvectors: the active
directions), `B` (the others: the inactive directions), `C`
(\\\hat{C}\\), `points` and `gradients` (one row per point).
