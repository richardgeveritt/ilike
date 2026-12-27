# SMC with an MCMC move

SMC with an MCMC move

## Usage

``` r
SMC_with_MCMC(
  recipe,
  results_name = "",
  results_path = getwd(),
  write_factor_output = TRUE,
  store = NULL,
  number_of_particles,
  parallel = FALSE,
  smc_iterations_to_store = 2,
  write_to_file_at_each_iteration = TRUE,
  constants = list(),
  external_packages = c(),
  julia_bin_dir = "",
  julia_required_libraries = c(),
  verify_cpp_function_types = FALSE,
  keep_temporary_recipe_code = FALSE,
  seed = NULL,
  grain_size = 64,
  check_factor_index = FALSE,
  waste_free_chains = 0,
  initial_points = 0,
  move_only_after_resampling = FALSE,
  progress = getOption("ilike.progress", interactive()),
  algorithm = NULL,
  unbiased = FALSE,
  estimator = "product",
  weighting = NULL,
  proposal = NULL,
  record_schedule = FALSE,
  rounds = 1,
  round_growth = 2,
  model_parameter_list,
  algorithm_parameter_list,
  fixed_parameter_list
)
```

## Arguments

- recipe:

  A pre-compiled ilike recipe, or an ilike file, or a vector of ilike
  files.

- results_name:

  (optional) The name of the directory to which results will be written
  (default is to not write output to file).

- results_path:

  (optional) The path in which the results folder will be created
  (current working directory is the default).

- write_factor_output:

  (optional) If TRUE (default), write each point's factor outputs (the
  iterationK/factorJ\_\* files used to load nested output, e.g. the
  states of a particle filter inside particle marginal MH). FALSE writes
  only the points, weights and evidence.

- store:

  (optional) The names of the variables to write to the results, e.g.
  c("theta", "beta") (default NULL: every variable). Weights and
  likelihoods are always written. Also settable in an algorithm section
  (`store = [theta, beta]`).

- number_of_particles:

  The number of particles.

- parallel:

  (optional) If TRUE, the MCMC moves of each chunk of grain_size
  particles run in parallel threads (the number set by
  RcppParallel::setThreadOptions). The results are exactly those of the
  sequential run with the same seed and grain_size. Needs a model
  written in C++ or with ilike:: built-in functions (not R, Python or
  Julia), and an MCMC termination with a fixed number of iterations;
  factors may be estimates from particle, Kalman or ensemble Kalman
  filters (as in SMC2), from an inner SMC sampler (integrate u with
  smc(...)) or simulation-based likelihoods (sbi: synthetic likelihoods,
  scoring rules, forecasts), each group of chunks then using its own
  copy of the factor; otherwise the moves are sequential, with a
  warning. The simulation of the first generation and the choice of each
  next target run in parallel too when the moves can; resampling and
  writing output are sequential.

- smc_iterations_to_store:

  (optional) The number of iterations of SMC output stored in memory as
  the algorithm is running (cannot be fewer than 2).

- write_to_file_at_each_iteration:

  (optional) Do we write the algorithm output to file at each SMC step
  (TRUE/FALSE)?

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
  .cpp functions. If FALSE (default), types are not checked.

- keep_temporary_recipe_code:

  (optional) If FALSE (default), the .cpp file generated for compilation
  is deleted. If TRUE,

- seed:

  (optional) The seed for the random number generator.

- grain_size:

  (optional) The number of particles moved together (default 64). With
  waste_free_chains, the number of chains moved together; when
  grain_size is not given, that is 64 divided by the length of the
  chains (number_of_particles/waste_free_chains), rounded up, so that a
  chunk is still about 64 particles (before version 0.0.243.2 it was 64
  chains, which ran up to 64 chains in one chunk and so on one thread).
  Each chunk of particles has its own random-number stream, determined
  by the seed and the chunk's position, so results depend on the seed
  and on grain_size when there are more particles than grain_size (and
  will not depend on whether the run is parallel).

- check_factor_index:

  (optional) If TRUE, after every accepted MCMC move that has a factor
  index, re-evaluate the exact factors that were left out of the move
  (neither in its factor index nor its cut factor index) and stop if any
  changed value, i.e. did not cancel in the acceptance ratio. Slower;
  for checking a model file. Default FALSE.

- waste_free_chains:

  (optional) If greater than 0 (M), run waste-free SMC (Dau and Chopin,
  2022): at every step M particles are resampled and each is run as an
  MCMC chain of number_of_particles/M states (itself and
  number_of_particles/M - 1 moves, whatever mcmc_termination says), and
  all the states form the next generation. Must divide
  number_of_particles. Needs a move that does not adapt and
  mcmc_termination ilike::iterations (it is available with estimated
  factors, as in SMC2, since version 0.0.3.0). Default 0: standard SMC.

- initial_points:

  (optional) If greater than 0 (A), the first generation is made from A
  points drawn from the importance proposal, each copied
  number_of_particles/A times (Everitt and Rowinska's delayed-acceptance
  ABC-SMC): the factors are evaluated at A points instead of
  number_of_particles. Only for models whose factors are expensive: the
  copies make the first population's effective sample size at most A,
  and the moves must spread them out. Must divide number_of_particles.
  Default 0: number_of_particles independent points.

- move_only_after_resampling:

  (optional) If TRUE, the particles are moved only at the steps where
  they are resampled (as in SMC^2, Chopin, Jacob and Papaspiliopoulos,
  2013); at the other steps they go to the next target unmoved. Default
  FALSE: moved at every step.

- progress:

  (optional) If TRUE, show a progress bar (cli) while the algorithm
  runs. Default getOption("ilike.progress", interactive()): shown in
  interactive sessions only.

- algorithm:

  (optional) For a recipe in the ilike language: the name of the
  algorithm section to run (needed when the recipe has several). The
  section may also hold lines and run-time settings of other algorithms,
  which this one passes over; a setting that no algorithm has (a
  misspelt name) stops with a message.

- unbiased:

  (optional) With sequence = nested_sampling(...): run the adaptive
  nested sampler, then nested sampling on its levels (fixed), whose
  estimate of the evidence is unbiased (Salomone et al.); the adaptive
  run's estimate is the attribute "log_evidence_adaptive". Default
  FALSE.

- estimator:

  (optional) The estimator of the evidence: "product" (default; the
  product of the steps' mean incremental weights), "path" (path
  sampling, Zhou, Johansen & Aston: the trapezoidal rule over the
  annealing schedule of the expected log likelihood) or "corrected_path"
  (the same with its variance correction). The names are shared with
  [`IENKI`](https://richardgeveritt.github.io/ilike/reference/IENKI.md).
  With a path estimator the value is its estimate, with the product
  estimate as the attribute "log_evidence_product", and as
  "log_evidence_start" the part of it that is the evidence of the path's
  start, the target at the first value of the schedule (0 when that is
  the prior; not 0 with a likelihood factor that is not annealed). Set
  in a section with estimator = path.

- weighting:

  (optional) Only "invariant" (the default): SMC with MCMC moves weights
  each particle at its point before the move, assuming the moves leave
  the current target invariant.
  [`SMC`](https://richardgeveritt.github.io/ilike/reference/SMC.md) runs
  the other weightings. Set in a section with weighting = invariant.

- proposal:

  (optional) The importance proposal of the first generation, written as
  in an algorithm section, e.g.
  `"mixture([norm(theta, -4, 1), norm(theta, 4, 1)])"`. It replaces the
  section's proposal. Needs the recipe given as its file(s), not
  compiled. Or the object of
  [`fit_proposal`](https://richardgeveritt.github.io/ilike/reference/fit_proposal.md),
  a proposal fitted to another run (the recipe may then be compiled).

- record_schedule:

  (optional) If TRUE, the result has the attributes "schedule" (the
  sequence variable's value at the start and after each step: with an
  adaptive target, the values chosen, which another run can use as a
  fixed schedule, e.g. sequence = annealing(power, betas) with betas
  given in constants), "cess" (each step's conditional ESS) and
  "barrier" (an estimate of the global barrier, the sum over steps of
  sqrt(log N - log CESS)). Default FALSE. Also settable in an algorithm
  section (record_schedule = true).

- rounds:

  (optional) The number of rounds (Syed, Bouchard-Cote, Chern and Doucet
  2026, Journal of the Royal Statistical Society Series B): round 1 is
  the section as written; each later round is SMC on a fixed schedule,
  with round_growth times as many steps as the previous round, the
  schedule's points placed so that each step loses the same share of the
  effective sample size (equal steps of the estimated barrier), as
  measured by the previous round's conditional effective sample sizes.
  The moves of each round from the second are tuned on the previous
  round's particles, so that each round's estimate of the evidence is
  unbiased. The value is the last round's estimate, with the attributes
  "rounds" (each round's number of steps, log evidence and barrier),
  "schedules" (each round's schedule) and "log_evidence_adaptive" (round
  1's estimate). Needs one annealing(…) or parameter(…) sequence; not
  available with moves that adapt within each step (adapt = …), the esjd
  or score_fit tuning, subspaces, transformations, or waste-free SMC.
  With results_name, the last round is written to the results directory
  and the earlier ones to its subfolders round_1, round_2, …. Default 1:
  one run. Also settable in an algorithm section (rounds = 4).

- round_growth:

  (optional) With rounds: the factor by which each round's number of
  steps exceeds the previous round's (rounded up). Default 2. Also
  settable in an algorithm section.

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

- algorithm_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

- fixed_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

Estimate of the marginal likelihood. With sequence = models(k, …) (SMC
with transformations), the last model's estimate, with an attribute
"models": a data frame with each model's k, log_evidence (the estimate
of log p(y \| k)) and probability (its posterior probability under k's
categorical prior, normalised over the models visited). With sequence =
nested_sampling(...), the nested-sampling estimate of the log evidence,
with attributes "nested_sample" (the weighted posterior sample: see
[`nested_sampling_weights`](https://richardgeveritt.github.io/ilike/reference/nested_sampling_weights.md)),
"levels" (the levels) and "log_prior_mass" (the log prior mass above the
last level). With proposal = mixture(…), an attribute "components": each
component's count of particles in the last generation and their share of
its normalised weight (by the component each particle was first drawn
from) and its contribution to the log evidence. Also the attributes
"relative_variance", an estimate from this single run of the variance of
the evidence estimate divided by the evidence squared (Lee and Whiteley,
2018), valid when the particles are resampled multinomially
(resampling_scheme = multinomial) and NA, with a note, when another
scheme resampled them (it is then much too small); "distinct_ancestors",
the number of distinct initial particles the final particles descend
from (when it is 1 the estimate is 1 whatever the run); and, where it
applies, "variance_note".
