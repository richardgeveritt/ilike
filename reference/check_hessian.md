# Check second derivatives against differences of the gradient.

Compares the Hessian of the log target (or of some of its factors) that
a recipe provides, from `second_gradient` functions written by the user
or generated, with central differences of the recipe's own gradient (see
[`check_gradient`](https://richardgeveritt.github.io/ilike/reference/check_gradient.md)
to check the gradient first).

## Usage

``` r
check_hessian(
  recipe,
  parameters,
  variables = names(parameters),
  index = integer(0),
  constants = list(),
  algorithm = NULL,
  model_parameter_list
)
```

## Arguments

- recipe:

  A compiled ilike recipe, or the name of an ilike file.

- parameters:

  A named list: the point at which to check.

- variables:

  (optional) The variables whose second derivatives are checked, stacked
  in this order (default: all those in `parameters`).

- index:

  (optional) The factors to check, numbered from 1 (default: all
  factors).

- constants:

  (optional) A named list of values for the constants of the file, and
  for what its C++ functions read as `parameters["name"]` or
  `proposal_parameters["name"]`; the constants of an imported file are a
  list under the import's name. They override the file's defaults.

- algorithm:

  (optional) For a recipe with several algorithm sections: the name of
  one.

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

A data frame with one row per pair of elements of the stacked variables:
`row`, `column` (positions in the stack), `hessian` (the recipe's),
`finite_difference`, and `error`, the absolute difference divided by
`max(1, |finite_difference|)`.
