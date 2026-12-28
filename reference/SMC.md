# SMC samplers

Runs an SMC sampler along a sequence of targets (an annealing or
tempering sequence, …), choosing how a moved particle is weighted by
`weighting`:

- `"invariant"`: SMC with MCMC moves (as
  [`SMC_with_MCMC`](https://richardgeveritt.github.io/ilike/reference/SMC_with_MCMC.md)):
  reweight, resample, then move by MCMC moves; each particle is weighted
  at its point before the move, which assumes the moves leave the
  current target invariant (exact for Metropolis-Hastings moves,
  approximate for unadjusted ones).

- `"backward"`: the sampler of Del Moral, Doucet and Jasra: each
  particle is drawn from a forward kernel K (given in the algorithm
  section by kernel = …) around a resampled particle, and weighted by
  the target times a backward kernel over the previous target times K;
  the backward kernel is K evaluated backwards (weighting =
  backward(reverse)), so that for a symmetric kernel no kernel density
  is evaluated. Any kernel with a density can be used, an unadjusted
  Langevin step (kernel = langevin(…)) among them. If the kernel can
  step to where the prior or the likelihood is zero, the backward kernel
  is cut to where they are not, by extra draws of the kernel for each
  particle (with an evaluation of the prior at each and, where the
  likelihood has zeros, of the likelihood), so that the evidence stays
  unbiased; other runs make no such draws.

- `"marginal"`: marginal SMC (as
  [`SMC_marginal`](https://richardgeveritt.github.io/ilike/reference/SMC_marginal.md)):
  drawn from K, weighted by the target over the mixture of K around the
  whole previous generation.

The power of an annealing or tempering sequence is a variable, called
power when the section has no sequence (one step from the prior to the
posterior) or has sequence = repeat(T). It cannot have the name of a
variable of the model: for a model with a variable called power, choose
another name, as in sequence = annealing(beta, \[0, 1\]) or sequence =
repeat(T, variable = beta).

A section with tree = node(…) (or tree = automatic, built from the
model's statements; see
[`dc_tree`](https://richardgeveritt.github.io/ilike/reference/dc_tree.md))
is run by divide-and-conquer SMC (Lindsten et al., 2017): a tree of
nodes, each holding some of the variables, each an SMC with MCMC moves
on its part of the model, started from its children's populations; the
root's target is the posterior. Its result has an attribute nodes, a
data frame with each node's parent, variables and log evidence.

## Usage

``` r
SMC(
  recipe,
  weighting = NULL,
  algorithm = NULL,
  constants = list(),
  ...,
  model_parameter_list
)
```

## Arguments

- recipe:

  A pre-compiled ilike recipe, or an ilike file, or a vector of ilike
  files.

- weighting:

  (optional) "invariant", "backward" or "marginal"; overrides the
  section's weighting = ….

- algorithm:

  (optional) For a recipe in the ilike language: the name of the
  algorithm section to run (needed when the recipe has several). The
  section may also hold lines and run-time settings of other algorithms,
  which this one passes over; a setting that no algorithm has (a
  misspelt name) stops with a message.

- constants:

  (optional) A named list of values for the constants of the file, and
  for what its C++ functions read as `parameters["name"]` or
  `proposal_parameters["name"]`; the constants of an imported file are a
  list under the import's name. They override the file's defaults.

- ...:

  The other arguments of
  [`SMC_with_MCMC`](https://richardgeveritt.github.io/ilike/reference/SMC_with_MCMC.md)
  or
  [`SMC_marginal`](https://richardgeveritt.github.io/ilike/reference/SMC_marginal.md)
  (number_of_particles, results_name, seed, …).

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

Estimate of the log marginal likelihood (the evidence), as the function
run returns it.

## Details

Without `weighting` (here or in the section), a section with kernel = …
is run with "marginal" weighting and one with moves with "invariant"
weighting. The other arguments are those of
[`SMC_with_MCMC`](https://richardgeveritt.github.io/ilike/reference/SMC_with_MCMC.md)
(invariant) or
[`SMC_marginal`](https://richardgeveritt.github.io/ilike/reference/SMC_marginal.md)
(backward, marginal), given through `...`.
