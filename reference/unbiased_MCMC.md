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
  cap = NULL,
  workers = NULL,
  budget = NULL,
  initial_values = list(),
  parallel = FALSE,
  grain_size = 1,
  store = NULL,
  write_factor_output = FALSE,
  constants = list(),
  external_packages = c(),
  julia_bin_dir = "",
  julia_required_libraries = c(),
  verify_cpp_function_types = FALSE,
  keep_temporary_recipe_code = FALSE,
  seed = NULL,
  progress = getOption("ilike.progress", interactive()),
  algorithm = NULL,
  tau_one = FALSE,
  model_parameter_list,
  algorithm_parameter_list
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

- cap:

  (optional) A cap T on each pair's meeting time (at least length, and
  more than lag): a pair whose chains have not met by time T stops
  there, without a meeting time. No cap by default. A run with pairs
  stopped at the cap gives no unbiased estimate:
  load_unbiased_mcmc_output and unbiased_estimate refuse it unless asked
  for the truncated, biased estimate (capped = "truncate").

- workers:

  (optional) With budget: the number of workers, each running pairs
  until its budget is spent.

- budget:

  (optional) With workers: each worker's budget, a total cost (steps of
  one chain's kernel, a coupled step counting as two). A pair that would
  end past it is stopped and left out, except a worker's first pair,
  which is always kept. Not with pairs or cap.

- initial_values:

  (optional) A list of initial values: one (every chain starts there),
  or one per chain (two per pair: X then Y of each pair). With a
  section's sequence = parameter(s, ...), s is held at the value each
  chain starts with (both chains of a pair the same), which
  initial_values must give. If not given, each chain starts at an
  independent draw from the recipe's is_proposal, or from the prior if
  it has none. The estimate is unbiased only if the X and Y chains start
  from the same distribution, so with one value per chain the X chains'
  values and the Y chains' must be the same values, in any order across
  pairs (otherwise the run is refused): to start from draws x_1, ...,
  x_n of your own, start the X chain of pair p at x_p and its Y chain at
  another pair's draw, e.g. x\_(p + 1) (x_1 for the last pair).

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

- constants:

  (optional) A named list of values for the constants of the file, and
  for what its C++ functions read as `parameters["name"]` or
  `proposal_parameters["name"]`; the constants of an imported file are a
  list under the import's name. They override the file's defaults.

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

  (optional) If TRUE, the .cpp file generated for compilation is kept,
  in R's temporary folder (tempdir()), and a message gives its path.

- seed:

  (optional) The seed for the random number generator.

- progress:

  (optional) If TRUE, show a progress bar while the algorithm runs.

- algorithm:

  (optional) For a recipe in the ilike language: the name of the
  algorithm section to run.

- tau_one:

  (optional) If TRUE (default FALSE), for a single independent_mh or
  pimh move with lag 1: both chains start at independent draws from the
  move's proposal (for pimh, a run of the filter and a path drawn from
  it), and X's first step proposes Y_0, so that the chains can meet at
  the first step (Deligiannidis, Jacob, Khribch and Wang 2024, Algorithm
  4); with a good proposal most pairs then cost one step of each chain.
  The variables the move draws are drawn from its proposal at the start
  whatever initial_values says; initial_values give the others, which
  should be the same in every chain.

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

- algorithm_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

(invisibly) A data frame with one row per pair: Pair, MeetingTime (tau;
NA for a pair stopped at the cap), Met (FALSE for such a pair) and Cost
(the number of steps of one chain's kernel, counting a coupled step as
two), with attributes burn_in, length, lag and cap. With a budget, also
Worker, Round (the pair's place in its worker's sequence) and Kept
(whether it counts), with attributes budget and workers; a pair stopped
because it would have ended past its worker's budget has MeetingTime NA
and Kept FALSE.

## Details

The pairs are independent, so they can run in parallel. Every pair must
be run to the end: keeping only the pairs that finish first would bias
the estimate.

Instead of a number of pairs, a budget can be given (Glynn and
Heidelberger 1990, 1991; Jacob, O'Leary and Atchade 2020, section 3.3):
each of `workers` workers runs pairs one after another and keeps those
that end within the budget, and always its first pair, even past it. The
estimate is then the average over workers of each worker's average,
which is unbiased; averaging all the kept pairs together would not be.
The budget is a cost (the steps of one chain's kernel, a coupled step
counting as two, as in Cost), so the run is reproducible from its seed.

The moves are metropolis, metropolis_hastings, independent_mh, nuts,
exchange moves, gibbs moves and moves on elements, conditional_smc on a
state-space path, or sweeps of them, with proposals that can be coupled:
random walks (reflection-maximal coupling by default), Langevin (MALA)
proposals, Barker, uniform and mirror proposals and proposals written
with a density (maximal coupling), independent proposals (one draw for
both chains), and hmc and nuts (common random numbers: a common
momentum, Heng and Jacob 2019). Common random numbers bring the chains
close but cannot make them meet, so with hmc or nuts the algorithm needs
a move that can, such as a random walk with small steps in a random
sweep (weights) or a sweep. The coupling of a move can be chosen with
its coupling argument (coupling = reflection, maximal, maximal(eta = e)
or common; reflection(accept = maximal) and maximal(accept = maximal)
also couple the accept decisions so that the whole step's coupling is
maximal, Wang, O'Leary and Jacob 2021; for hmc(..., sampling =
multinomial), w2 couples its chosen point by optimal transport instead
of maximally). For a Gaussian random walk (norm_rw, mvnorm_rw), coupling
= gcrn or gcrefl (Papp and Sherlock 2024) couples the two proposals
along the target's gradient at each chain's point, so that the chains
tend to accept together and contract, which the default
reflection-maximal coupling does poorly for targets that are much longer
in some directions than others, in many dimensions; once the chains are
within a distance d of each other (in units of the proposal's standard
deviations, switch = d, default 1) the reflection-maximal coupling makes
them meet. gcrn moves both chains the same amount along their own
gradients; gcrefl starts from the reflection and corrects it along the
gradients. They need the target's gradient (one more gradient per chain
and step). Likelihoods that are estimates (an inner particle filter or
importance sampler, a simulator) are given the same random numbers in
both chains, so that the chains can meet (Middleton et al. 2020). Gibbs
moves and moves on elements are coupled element by element: each
element's two draws (over its states, from its normal, gamma, inverse
gamma or beta conditional, or a random-walk step) come from a maximal
coupling of the two chains' laws; with coupling = common on the move
they use the same random numbers (the same quantile of each chain's
law), and with coupling = maximal_then_common they are coupled maximally
until the first element whose two values differ, then by common random
numbers for the rest of the scan (Biswas, Bhattacharya, Jacob and
Johndrow 2022). gibbs on a whole vector with a normal conditional uses
the same normal numbers in both chains while their conditionals differ,
and the maximal coupling once they agree up to rounding. bps and
boomerang moves (with refresh above 0) are coupled at their velocity
refreshments, which happen at the same times in both chains: each new
pair of velocities is drawn so that the chains aim at the same point
with positive probability, and when neither bounces before the next
refreshment they meet there, positions and velocities (Corenflos, Sutton
and Chopin 2025, Scandinavian Journal of Statistics 52, 1932-1974).
zig_zag is refused. conditional_smc is coupled as coupled conditional
particle filters (Jacob, Lindsten and Schon 2020; with backward
sampling, Lee, Singh and Vihola 2020): both filters use the same random
numbers, and their ancestors, final particle and backward draws come
from maximal couplings. With resampling_scheme = multinomial each
ancestor is coupled maximally; with stratified (the default), systematic
or residual resampling the two filters' resampling uses the same
uniforms, and the ancestors after the reference are put in one random
order shared by the two chains (a valid conditional particle filter in
its own right). Moves that adapt, unadjusted moves, gibbs moves with
free labels, locally balanced moves, moves on elements limited by a
model indicator, moves whose step makes a new state (multiple try,
averaged and other latent-variable moves, jumps), other kinds of moves,
proposals on a transformed scale (except with coupling = common) and
estimates whose random numbers the coupling cannot reach are refused,
with the reason.

Choosing the settings: run a few hundred pairs with lag = 1, burn_in = 0
and length = 0 (meeting times only); then set burn_in to a large
quantile (e.g. 99%) of tau - lag, lag = burn_in and length = 10 \*
burn_in.

In an algorithm section of a file in the ilike language, the setting
`estimator = unbiased(burn_in = k, length = l, lag = L)` and `pairs = n`
give the defaults of these arguments.
