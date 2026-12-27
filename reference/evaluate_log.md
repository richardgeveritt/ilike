# Evaluate a model specified in a recipe.

Evaluate a model specified in a recipe.

## Usage

``` r
evaluate_log(
  recipe,
  results_name = "",
  results_path = getwd(),
  parameters,
  index = matrix(0, 0, 0),
  constants = list(),
  external_packages = c(),
  julia_bin_dir = "",
  julia_required_libraries = c(),
  verify_cpp_function_types = FALSE,
  keep_temporary_recipe_code = FALSE,
  seed = NULL,
  grain_size = 1e+05,
  algorithm = NULL,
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

- parameters:

  A list containing the parameters at which to evaluate the model.

- index:

  (optional) The index of the factors to evaluate, where the indexing
  starts at 1 (default is to evaluate all factors).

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

  (optional) Has no effect, and gives a warning if given: the evaluation
  is of one point, on one thread. (A factor that runs in parallel takes
  its chunk size from its own arguments.) Kept so that calls written for
  the algorithm functions still run.

- algorithm:

  (optional) For a recipe in the ilike language: the name of the
  algorithm section to use (needed when the recipe has several). Of its
  settings, evaluation takes those it has, such as seed, and ignores
  those of the algorithm itself, such as particles.

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

- algorithm_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

- fixed_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

The log of the model's target at the point: the sum of the factors'
logs. For a model with an estimate that can be negative
(`debias = roulette(...)`, `block_poisson(...)` or `taylor(...)`, and
`multifidelity(...)`) it is the log of the absolute value, with an
attribute `sign`, 1 or -1: the mean of `sign * exp(value)` over seeds is
then the unbiased estimate, not that of `exp(value)`.
