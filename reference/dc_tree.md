# The tree of divide-and-conquer SMC

The tree that SMC() would use for an algorithm section with tree = …
(written in the section, or tree = automatic, built from the model's
statements), without running it: one row per node, with its parent, the
variables or elements it holds and the number of the model's terms it
anneals in. A node's target is the model's terms in its subtree; the
root's is the posterior.

## Usage

``` r
dc_tree(recipe, algorithm = NULL, model_parameter_list = list(), seed = 1)
```

## Arguments

- recipe:

  A pre-compiled ilike recipe, or an ilike file, or a vector of ilike
  files.

- algorithm:

  (optional) The name of the algorithm section (needed when the recipe
  has several).

- model_parameter_list:

  (optional) A list containing parameters for the model.

- seed:

  (optional) The seed of the draws of the prior that give the variables'
  sizes.

## Value

A data frame with columns node, parent (NA for the root), elements and
terms.
