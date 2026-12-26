# Importance sampler.

Importance sampler.

## Usage

``` r
IS(
  recipe,
  results_name = "",
  results_path = getwd(),
  write_factor_output = TRUE,
  store = NULL,
  number_of_importance_points,
  parallel = FALSE,
  constants = list(),
  external_packages = c(),
  julia_bin_dir = "",
  julia_required_libraries = c(),
  verify_cpp_function_types = FALSE,
  keep_temporary_recipe_code = FALSE,
  seed = NULL,
  grain_size = 256,
  progress = getOption("ilike.progress", interactive()),
  algorithm = NULL,
  proposal = NULL,
  iterations = 1,
  adapt = "none",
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

- number_of_importance_points:

  The number of importance points.

- parallel:

  (optional) If TRUE, the chunks of grain_size points are simulated and
  weighted in parallel threads (the number set by
  RcppParallel::setThreadOptions). The results are exactly those of the
  sequential run with the same seed and grain_size. Needs a model
  written in C++ or with ilike:: built-in functions (not R, Python or
  Julia), a fixed target, and factors that are exact or estimated by an
  algorithm that can be copied for each thread (filters, an inner SMC
  sampler, simulation-based likelihoods); otherwise the run is
  sequential, with a warning.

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

  (optional) The number of points simulated and weighted together
  (default 256). Each chunk of points has its own random-number stream,
  determined by the seed and the chunk's position, so results depend on
  the seed and on grain_size (and will not depend on whether the run is
  parallel). Larger chunks use more memory when the likelihood is
  estimated by an inner algorithm (each point of a chunk keeps its inner
  particles until the chunk is weighted); a chunk larger than the number
  of points gives the results of a single generation.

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

- proposal:

  (optional) The importance proposal, written as in an algorithm
  section, e.g. `"mixture([norm(theta, -4, 1), norm(theta, 4, 1)])"` or
  "norm(theta, 0, 5)". It replaces the section's proposal. Needs the
  recipe given as its file(s), not compiled. Or the object of
  [`fit_proposal`](https://richardgeveritt.github.io/ilike/reference/fit_proposal.md),
  a proposal fitted to another run (the recipe may then be compiled).

- iterations:

  (optional) The number of runs of adaptive importance sampling (default
  1: ordinary importance sampling), with adapt. Also settable in an
  algorithm section (iterations = 5).

- adapt:

  (optional) With iterations \> 1, how the proposal adapts between runs:
  "means" (adaptive population importance sampling: the proposal is a
  mixture of Gaussians, each of whose means moves to the weighted mean
  of the points it drew; the estimate is the average of the runs'
  estimates, each unbiased) or "amis" (adaptive multiple importance
  sampling: after each run a Gaussian fitted to all the weighted points
  so far is the next proposal, and every point is reweighted by the
  mixture of all the proposals used; consistent, not unbiased). Also
  settable in an algorithm section (adapt = means).

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

- algorithm_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

- fixed_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

Estimate of the marginal likelihood. With iterations \> 1, the attribute
"iterations" (each run's own log estimate), and "component_means" (adapt
= "means": the components' means after the last adaptation) or
"weighted_sample" (adapt = "amis": a list of every run's points, one row
each, and their normalised log weights); the results written are those
of the last run. With proposal = mixture(…), two attributes:
"components", a data frame with each component's count of points, its
share of the normalised weight and its contribution to the log evidence;
and "relative_variance", an estimate from the run of the variance of the
evidence estimate divided by the evidence squared (with stratified
allocation, from the variances within the components). Every run also
has the attributes "relative_variance", an estimate from the run of the
variance of the evidence estimate divided by the evidence squared (the
sample variance of the weights over N times their mean squared), and
"distinct_ancestors", the number of points.
