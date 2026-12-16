# Unbiased MCMC with coupled chains

Runs pairs of coupled MCMC chains with a lag, from which unbiased
estimates of posterior expectations are made (Jacob, O'Leary and Atchade
2020; Atchade and Jacob 2024). Each pair has two chains X and Y that
move by the algorithm's moves. X first moves alone for `lag` steps; then
the pair moves jointly, with coupled proposals and a common uniform in
the accept step, until X at time t equals Y at time t - lag (the meeting
time tau); then X moves alone until time `length`. From one pair, \$\$H
= \frac{1}{l - k + 1}\sum\_{t = k}^{l} h(X_t) + \sum\_{t = k +
L}^{\tau - 1} v_t \\h(X_t) - h(Y\_{t - L})\\\$\$ has expectation equal
to the posterior expectation of h, whatever the starting points; the
average over independent pairs is consistent as the number of pairs
grows, with a standard error from the pairs' spread.

## Usage

``` r
unbiased_MCMC(
  recipe,
  results_name = "",
  results_path = getwd(),
  pairs = 1,
  burn_in = 0,
  length = NULL,
  lag = 1,
  initial_values = list(),
  parallel = FALSE,
  grain_size = 1,
  store = NULL,
  write_factor_output = FALSE,
  model_parameter_list = list(),
  algorithm_parameter_list = list(),
  external_packages = c(),
  julia_bin_dir = "",
  julia_required_libraries = c(),
  verify_cpp_function_types = FALSE,
  keep_temporary_recipe_code = FALSE,
  seed = NULL,
  progress = getOption("ilike.progress", interactive()),
  algorithm = NULL
)
```

## Arguments

- recipe:

  A compiled ilike recipe, or an ilike file, or a vector of ilike files.

- results_name:

  The name of the directory to which results are written. Needed to load
  the chains afterwards (load_unbiased_mcmc_output); without it, only
  the meeting times are returned.

- results_path:

  (optional) The path in which the results folder will be created
  (current working directory is the default).

- pairs:

  The number of pairs of chains.

- burn_in:

  The burn-in k (0 or more): the average starts at time k.

- length:

  The length l (at least burn_in): the average ends at time l (each X
  chain is run to time max(l, tau)).

- lag:

  The lag L (at least 1) between the two chains of a pair.

- initial_values:

  (optional) A list of initial values: one (every chain starts there),
  or one per chain (two per pair: X then Y of each pair). If not given,
  each chain starts at an independent draw from the recipe's
  is_proposal, or from the prior if it has none.

- parallel:

  (optional) If TRUE, chunks of grain_size pairs run in parallel
  threads; the results are those of the sequential run with the same
  seed and grain_size.

- grain_size:

  (optional) The number of pairs run together, each chunk with its own
  random-number stream (default 1).

- store:

  (optional) The names of the variables to write (default NULL: every
  variable).

- write_factor_output:

  (optional) If TRUE, write each point's factor outputs; FALSE (the
  default) writes only the points.

- model_parameter_list:

  (optional) A list containing parameters for the model.

- algorithm_parameter_list:

  (optional) A list containing named parameters for the algorithm.

- external_packages:

  (optional) A vector of names of other R packages the functions rely
  on.

- julia_bin_dir:

  (optional) The directory containing the Julia bin file - only needed
  if Julia functions are used.

- julia_required_libraries:

  (optional) Vector of strings, each of which is a Julia packge that
  will be installed and loaded.

- verify_cpp_function_types:

  (optional) If TRUE, check the types of the parameters of user-defined
  .cpp functions.

- keep_temporary_recipe_code:

  (optional) If TRUE, the .cpp file generated for compilation is left in
  the working directory.

- seed:

  (optional) The seed for the random number generator.

- progress:

  (optional) If TRUE, show a progress bar while the algorithm runs.

- algorithm:

  (optional) For a recipe in the ilike language: the name of the
  algorithm section to run.

## Value

(invisibly) A data frame with one row per pair: Pair, MeetingTime (tau)
and Cost (the number of steps of one chain's kernel, counting a coupled
step as two), with attributes burn_in, length and lag.

## Details

The pairs are independent, so they can run in parallel. Every pair must
be run to the end: keeping only the pairs that finish first would bias
the estimate.

The moves are metropolis, metropolis_hastings, independent_mh, nuts,
exchange and averaged moves, gibbs moves and moves on elements,
conditional_smc on a state-space path, or sweeps of them, with proposals
that can be coupled: random walks (reflection-maximal coupling by
default), Langevin (MALA) proposals, Barker, uniform and mirror
proposals and proposals written with a density (maximal coupling),
independent proposals (one draw for both chains), and hmc and nuts
(common random numbers: a common momentum, Heng and Jacob 2019). Common
random numbers bring the chains close but cannot make them meet, so with
hmc or nuts the algorithm needs a move that can, such as a random walk
with small steps in a random sweep (weights) or a sweep. The coupling of
a move can be chosen with its coupling argument (coupling = reflection,
maximal, maximal(eta = e) or common). Likelihoods that are estimates (an
inner particle filter or importance sampler, a simulator) are given the
same random numbers in both chains, so that the chains can meet
(Middleton et al. 2020). Gibbs moves and moves on elements are coupled
element by element: each element's two draws (over its states, from its
normal, gamma, inverse gamma or beta conditional, or a random-walk step)
come from a maximal coupling of the two chains' laws. conditional_smc is
coupled as coupled conditional particle filters (Jacob, Lindsten and
Schon 2020; with backward sampling, Lee, Singh and Vihola 2020): both
filters use the same random numbers, and their ancestors, final particle
and backward draws come from maximal couplings; it needs
resampling_scheme = multinomial (or path = ancestor_sampling). Moves
that adapt, unadjusted moves, gibbs moves with free labels, locally
balanced moves, moves on elements limited by a model indicator, moves
whose step makes a new state (multiple try, latent variables, jumps),
other kinds of moves, proposals on a transformed scale (except with
coupling = common) and estimates whose random numbers the coupling
cannot reach are refused, with the reason.

Choosing the settings: run a few hundred pairs with lag = 1, burn_in = 0
and length = 0 (meeting times only); then set burn_in to a large
quantile (e.g. 99\\

In an algorithm section of a file in the ilike language, the setting
`estimator = unbiased(burn_in = k, length = l, lag = L)` and `pairs = n`
give the defaults of these arguments.
