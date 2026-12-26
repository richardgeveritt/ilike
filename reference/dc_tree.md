# The tree of divide-and-conquer SMC

The tree that SMC() would use for an algorithm section with tree = …
(written in the section, or tree = automatic, built from the model's
statements), without running it: one row per node, with its parent, the
variables or elements it holds and the number of the model's terms it
anneals in. A node's target is the model's terms in its subtree; the
root's is the posterior.

## Usage

``` r
dc_tree(
  recipe,
  algorithm = NULL,
  constants = list(),
  seed = 1,
  model_parameter_list
)
```

## Arguments

- recipe:

  A pre-compiled ilike recipe, or an ilike file, or a vector of ilike
  files.

- algorithm:

  (optional) The name of the algorithm section (needed when the recipe
  has several).

- constants:

  (optional) A named list of values for the constants of the file, and
  for what its C++ functions read as `parameters["name"]` or
  `proposal_parameters["name"]`; the constants of an imported file are a
  list under the import's name. They override the file's defaults.

- seed:

  (optional) The seed of the draws of the prior that give the variables'
  sizes.

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

A data frame with columns node, parent (NA for the root), elements and
terms.
