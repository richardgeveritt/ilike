# Kalman filter

Kalman filter

## Usage

``` r
KF(
  recipe,
  results_name = "",
  results_path = getwd(),
  kf_iterations_to_store = 2,
  steady_state = 0,
  write_to_file_at_each_iteration = TRUE,
  constants = list(),
  external_packages = c(),
  julia_bin_dir = "",
  julia_required_libraries = c(),
  verify_cpp_function_types = FALSE,
  keep_temporary_recipe_code = FALSE,
  algorithm = NULL,
  model_parameter_list,
  algorithm_parameter_list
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

- kf_iterations_to_store:

  (optional) The number of iterations of filter output stored in memory
  as the algorithm is running (cannot be fewer than 2).

- steady_state:

  (optional) A tolerance: once the model's matrices stay the same and
  the predicted covariance changes by at most this (relative to its
  largest element) between two steps, the covariances are frozen and
  only the mean is updated (faster for long series; the result differs
  from the exact filter by about this tolerance). 0 (the default) never
  freezes.

- write_to_file_at_each_iteration:

  (optional) Do we write the algorithm output to file at each filtering
  step (TRUE/FALSE)?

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

- algorithm:

  (optional) For a recipe in the ilike language: the name of the
  algorithm section to run (needed when the recipe has several). The
  section may also hold lines and run-time settings of other algorithms,
  which this one passes over; a setting that no algorithm has (a
  misspelt name) stops with a message.

- model_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

- algorithm_parameter_list:

  Replaced by `constants`: a call with it stops with a message.

## Value

Estimate of the marginal likelihood.
