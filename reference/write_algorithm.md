# Write an algorithm as mathematics

Writes, in LaTeX or markdown, the algorithm that a call to
[`MCMC`](https://richardgeveritt.github.io/ilike/reference/MCMC.md),
[`SMC`](https://richardgeveritt.github.io/ilike/reference/SMC.md),
[`IS`](https://richardgeveritt.github.io/ilike/reference/IS.md),
[`PF`](https://richardgeveritt.github.io/ilike/reference/PF.md),
[`KF`](https://richardgeveritt.github.io/ilike/reference/KF.md),
[`EnKF`](https://richardgeveritt.github.io/ilike/reference/EnKF.md),
[`IENKI`](https://richardgeveritt.github.io/ilike/reference/IENKI.md),
[`MFDS`](https://richardgeveritt.github.io/ilike/reference/MFDS.md),
[`maximise`](https://richardgeveritt.github.io/ilike/reference/maximise.md)
or
[`unbiased_MCMC`](https://richardgeveritt.github.io/ilike/reference/unbiased_MCMC.md)
would run: its target or sequence of targets, its settings, its steps,
and for each move the proposal, the acceptance probability and the
adaptation as formulas. Put the function around the call, exactly as you
would run it.

## Usage

``` r
write_algorithm(
  call,
  format = c("latex", "markdown"),
  file = NULL,
  overwrite = FALSE,
  symbols = list(),
  code = TRUE,
  max_values = 12,
  standalone = FALSE,
  strict = FALSE
)
```

## Arguments

- call:

  A call to `MCMC`, `SMC` (or `SMC_with_MCMC` or `SMC_marginal`), `IS`,
  `PF`, `KF`, `EnKF`, `IENKI`, `MFDS`, `maximise` or `unbiased_MCMC`,
  e.g. `MCMC("model.ilike", number_of_chains = 4)`. Its `results_name`
  is ignored.

- format:

  (optional) "latex" (default) or "markdown" (with the mathematics
  between dollar signs).

- file:

  (optional) A file to write the text to.

- overwrite:

  (optional) If TRUE, replace `file` if it exists. Default FALSE.

- symbols:

  (optional) A named list or vector giving the LaTeX symbols of some of
  the names in the file, as in
  [`write_model`](https://richardgeveritt.github.io/ilike/reference/write_model.md).

- code:

  (optional) If TRUE (default), include the file's algorithm section,
  and the source of its code sections when the algorithm uses a function
  in them (only when the call names the file, not a compiled recipe).

- max_values:

  (optional) Vectors and matrices with more values than this are
  described by their size only (default 12).

- standalone:

  (optional) If TRUE, a LaTeX document that can be compiled on its own
  (with the amsmath, amssymb and textcomp packages); by default, text to
  include in a document. No effect for markdown.

- strict:

  (optional) If TRUE, stop if anything cannot be described, instead of
  listing it. Default FALSE.

## Value

The text (a character string, which prints as it is), invisibly if it is
written to a file. Its attribute "not_described" holds what is not
described.

## Details

The call is made (so the model is compiled if it needs to be) but
stopped just before its sampler starts: nothing is written, and the
state of R's random numbers is left as it was. The text is written from
what the sampler would have been given, so settings come from the file,
the call and the defaults as they would in the run, and defaults are
marked as such. Checks that are made only when the sampler starts are
not made here.

Anything that cannot be described exactly is listed in a section "Not
described", so that nothing is left out without saying so. A move that
is not known is not written at all, and nor are the steps of a sampler
that has an option which changes them.

Moves (and the kernels of SMC) described now are the Metropolis,
Metropolis-Hastings, independent and unadjusted moves whose proposals
are random walks (`norm_rw`, `mvnorm_rw`, `unif_rw`, `mvunif_rw`,
`tnorm_rw`, `componentwise_rw`, `pc_rw`), `mirror`, `pcn`, `langevin`,
`barker`, `hmc`, `nuts`, the built-in distributions, or functions of the
file; moves on elements; `gibbs`; the piecewise-deterministic moves
`zig_zag`, `bps`, `boomerang` and `local_bps`, and `bouncy`; `slice` and
`elliptical`; the thermostats `adaptive_langevin` and `sghmc`; `hug`,
`hop` and `pcn_mala`; for discrete variables, `gibbs_with_gradients`,
`discrete_langevin`, `grid` and `grid_rw`; `multiple_try`,
`delayed_rejection`, and delayed acceptance (`screen`); the reversible
jumps `birth_death` and `rj`, with their averages (`points`) and
bridges; `exchange` for the parameters of a distribution with an unknown
normalising constant (not yet in SMC); the split-merge sampler
`conditional_smc(z, sequence = split_merge())`; `involution`; `annealed`
and `averaged` (over candidates, or over the paths of a filter; not yet
the latter, nor `annealed` with bridges, in SMC); the moves on latent
variables `conditional_smc`, `conditional_is`, `sample_path`, `ffbs` and
`pimh`; the adaptation methods `am`, `rb_am`, `scaled_am`, `scale`,
`componentwise_am`, `pc_am`, `online_pc_am`, `dual_averaging`,
`control_variate`, `precondition`, `score_fit` (with
`metric = hierarchical` of `hmc`, `nuts` and `langevin`), `spsa` and
`acceptance_rate` (one, or several together), and adaptation by a
function of the file, and in SMC `smc_adapt` with `gaussian`, `esjd`,
`pretune`, `score_fit` and `low_rank` (one, or several together); and
changes of variable by logarithms and logits.

For `SMC`, all three weightings are described, with the sequences
`annealing`, `parameter`, `level_set`, `nested_sampling` (the particles
that are kept, the estimate of the evidence, and the second run of
`unbiased = TRUE`), `models` (the jumps between the models, the bridges
and the estimate for each model) and `data` (the data points of
statements, of a filter as in SMC squared, or of a scoring rule), fixed
schedules and the adaptive targets `cess` and `unique`. Waste-free
chains, copies of fewer first points, rounds, Pareto smoothing of the
weights and the estimates of the evidence by path sampling are
described. Active subspaces are described, with the moves on their two
blocks, for a vector and for the points of
`integrate ... with is(..., as = T)` with their reprojection. A twisted
kernel (`twisting = controlled(...)`) is described. Divide-and-conquer
SMC (`tree = ...`) is described: the tree with the settings of its
nodes, their targets, how the children are joined, and the steps of a
node with each weighting. For `IS`, the proposal can be the prior, a
built-in distribution, functions of the file, a mixture or a proposal
made by
[`fit_proposal`](https://richardgeveritt.github.io/ilike/reference/fit_proposal.md);
adaptive importance sampling (`iterations` above 1, with `adapt` `means`
or `amis`) and Pareto smoothing are described.

For the filters (`PF`, `KF`, `EnKF`), the state-space model is written
with the state \\x_t\\ and the data \\y_t\\: Gaussian transitions and
measurements, random walks and functions of the file. A state that
follows a stochastic differential equation is written with its numerical
scheme. For `PF`, proposals, look-aheads, bridges, exact observations
and twisting (`controlled` and `iapf`, with the fits of the policy) are
described; quasi-random numbers are not yet. For `EnKF` and `IENKI`, all
three updates (`stochastic`, `sqrt` and `adjustment`) and all the
estimators are. A likelihood that is computed by a filter on another
file's model (`pf(inner)`, `kf(inner)`, `enkf(inner)`) is described in a
section of its own, and so is one that integrates a variable out:
`integrate x with laplace()`, `is(points = N)`, `smc(...)`, `forward` or
`enumeration`, and `forward(inner)`. So are the likelihoods estimated
from simulated data by `sbi(...)`: the ABC methods, synthetic likelihood
and the scoring rules.

For `MFDS`, the iterations, both updates, the known and the estimated
noise and the rule for stopping are described, the two stages for a
hierarchical model, and the importance sampling of `correct = TRUE`. For
`maximise`, the moves `sgd`, `adam`, `newton` and `lbfgs` are described,
searches by annealing or on level sets with a local search after them
(`refine`), and `saem` and `pgd` for models with latent variables, with
their standard errors. For `find_root`, both recursions of
`robbins_monro` are. For `Laplace`, the scale, the search for the mode
(after the optimiser moves of the section, if it has some), the normal
approximation, the evidence, the draws and their correction by
importance sampling are described. Gradients from minibatches
(`subsample`) are described wherever they can be used in these. For
`unbiased_MCMC`, the pairs of chains, the coupling of each move, the
estimate and budgets are described. The remaining algorithm functions
(`INLA`, `bridge_sampling`, ...) are not described yet.

The target's factors are named, not written out: use
[`write_model`](https://richardgeveritt.github.io/ilike/reference/write_model.md)
for the model's equations.

## See also

[`write_model`](https://richardgeveritt.github.io/ilike/reference/write_model.md)

## Examples

``` r
if (FALSE) { # \dontrun{
file = system.file("extdata", "lang_model_schools.ilike", package = "ilike")
write_algorithm(MCMC(file, number_of_chains = 4), format = "markdown")
file = system.file("extdata", "lang_smc_backward.ilike", package = "ilike")
write_algorithm(SMC(file, algorithm = "langevin", number_of_particles = 1000), format = "markdown")
} # }
```
