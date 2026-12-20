# Ensemble Kalman filter

Ensemble Kalman filter

## Usage

``` r
EnKF(
  recipe,
  results_name = "",
  results_path = getwd(),
  number_of_ensemble_members,
  parallel = FALSE,
  enkf_iterations_to_store = 2,
  write_to_file_at_each_iteration = TRUE,
  model_parameter_list = list(),
  algorithm_parameter_list = list(),
  fixed_parameter_list = list(),
  external_packages = c(),
  julia_bin_dir = "",
  julia_required_libraries = c(),
  verify_cpp_function_types = FALSE,
  keep_temporary_recipe_code = FALSE,
  seed = NULL,
  grain_size = 1e+05,
  algorithm = NULL,
  estimator = "gaussian",
  random_numbers = "independent",
  scramble = "owen",
  smoother = FALSE,
  lag = 0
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

- enkf_iterations_to_store:

  (optional) The number of iterations of filter output stored in memory
  as the algorithm is running (cannot be fewer than 2).

- write_to_file_at_each_iteration:

  (optional) Do we write the algorithm output to file at each filtering
  step (TRUE/FALSE)?

- model_parameter_list:

  (optional) A list containing parameters for the model.

- algorithm_parameter_list:

  (optional) A list containing named parameters for the algorithm.

- fixed_parameter_list:

  (optional) A list containing parameters to condition on.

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

  (optional) The density of each observation given the past: "gaussian"
  (default; the Gaussian density with the ensemble's mean and
  covariance) or "unbiased_gaussian" (Ghurye and Olkin's unbiased
  estimate of that Gaussian density, from the predicted measurements
  with their noise; it needs more ensemble members than the
  measurement's size plus 3, and makes the estimate depend less on the
  number of members). Set in a section with estimator =
  unbiased_gaussian.

- random_numbers:

  (optional) Where the members' random numbers come from: "independent"
  (default) or "rqmc" (randomised quasi-Monte Carlo: at each step, the
  members' standard normals are the points of a scrambled Sobol' point
  set, one point per member, which usually makes the estimate less
  variable for the same number of members; best with a power of 2
  members). Needs every random draw of the model to be a built-in
  Gaussian (a norm or mvnorm prior on the state, linear_gaussian or
  nonlinear_gaussian transitions, Gaussian measurements), and is not
  available with estimator = "unbiased_gaussian". Set in a section with
  random_numbers = rqmc.

- scramble:

  (optional) With random_numbers = "rqmc": "owen" (default; nested
  uniform scrambling) or "shift" (a random digital shift, cheaper but
  usually less accurate).

- smoother:

  (optional) TRUE: also the ensemble Kalman smoother (each member's
  states updated by every later observation, through the ensemble's
  cross-covariances), returned as the attribute smoothed: an array of
  member, time and state element. Approximate, as the filter is.

- lag:

  (optional) With smoother = TRUE: at each step only the states of the
  last lag times are updated (0, the default: all).

## Value

Estimate of the marginal likelihood; with smoother = TRUE, its attribute
smoothed holds the smoothed members.
