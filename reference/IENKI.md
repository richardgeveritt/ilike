# Iterative ensemble Kalman inversion

Iterative ensemble Kalman inversion

## Usage

``` r
IENKI(
  recipe,
  results_name = "",
  results_path = getwd(),
  number_of_ensemble_members,
  parallel = FALSE,
  enki_iterations_to_store = 2,
  write_to_file_at_each_iteration = TRUE,
  model_parameter_list = list(),
  algorithm_parameter_list = list(),
  external_packages = c(),
  julia_bin_dir = "",
  julia_required_libraries = c(),
  verify_cpp_function_types = FALSE,
  keep_temporary_recipe_code = FALSE,
  seed = NULL,
  grain_size = 1e+05,
  algorithm = NULL,
  estimator = "product"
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

- number_of_ensemble_members:

  The number of ensemble members.

- parallel:

  (optional) Set to true to perform the importance sampling in parallel,
  false for serial.

- enki_iterations_to_store:

  (optional) The number of iterations of EnK output stored in memory as
  the algorithm is running (cannot be fewer than 2).

- write_to_file_at_each_iteration:

  (optional) Do we write the algorithm output to file at each EnK step
  (TRUE/FALSE)?

- model_parameter_list:

  (optional) A list containing parameters for the recipe.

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
  .cpp functions. If FALSE (default), types are not checked.

- keep_temporary_recipe_code:

  (optional) If FALSE (default), the .cpp file generated for compilation
  is deleted. If TRUE,

- seed:

  (optional) The seed for the random number generator.

- grain_size:

  (optional) Sets a minimum chunk size for parallelisation (see
  https://oneapi-src.github.io/oneTBB/main/tbb_userguide/Controlling_Chunking_os.html).

- algorithm:

  (optional) For a recipe in the ilike language: the name of the
  algorithm section to run (needed when the recipe has several).

- estimator:

  (optional) The estimator of the evidence: "product" (default; the
  Monte Carlo estimate of each step's ratio, as in SMC), "gaussian"
  (from the ensemble's Gaussian approximation), "unbiased_gaussian" (its
  unbiased version), "path" (path sampling by the trapezoidal rule over
  the schedule, Zhou, Johansen & Aston) or "corrected_path" (with its
  variance correction). The names are shared with
  [`SMC_with_MCMC`](https://richardgeveritt.github.io/ilike/reference/SMC_with_MCMC.md).
  Set in a section with estimator = path.

## Value

Estimate of the marginal likelihood.
