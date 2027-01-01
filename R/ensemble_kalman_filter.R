#' Ensemble Kalman filter
#'
#' @param recipe A pre-compiled ilike recipe, or an ilike file, or a vector of ilike files.
#' @param results_name (optional) The name of the directory to which results will be written (default is to not write output to file).
#' @param results_path (optional) The path in which the results folder will be created (current working directory is the default).
#' @param number_of_ensemble_members The number of ensemble members.
#' @param parallel (optional) TRUE: the members' own work (drawing them, moving them by the transition, and simulating their predicted measurements) runs in parallel threads, in chunks of grain_size members. The results are those of parallel = FALSE with the same seed and grain_size. Needs a model written in C++ (or with ilike:: built-in functions). Used when every measurement is a Gaussian data model and the members hold only the state, with independent random numbers; otherwise the members are drawn one at a time, as with parallel = FALSE.
#' @param enkf_iterations_to_store (optional) The number of iterations of filter output stored in memory as the algorithm is running (cannot be fewer than 2).
#' @param write_to_file_at_each_iteration (optional) Do we write the algorithm output to file at each filtering step (TRUE/FALSE)?
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param external_packages (optional) A vector of names of other R packages the functions rely on.
#' @param julia_bin_dir (optional) The directory containing the Julia bin file - only needed if Julia functions are used.
#' @param julia_required_libraries (optional) Vector of strings, each of which is a Julia packge that will be installed and loaded.
#' @param verify_cpp_function_types (optional) If TRUE, check the types of the parameters of user-defined .cpp functions. If FALSE (default), types are not checked.
#' @param keep_temporary_recipe_code (optional) If FALSE (default), the .cpp file generated for compilation is deleted. If TRUE,
#' @param seed (optional) The seed for the random number generator.
#' @param grain_size (optional) The number of members whose own work is done together, as one chunk (default 64; before version 0.0.237.1 it was 100000, so that all members were one chunk). Each chunk has its own random-number stream, determined by the seed and the chunk's position, so results depend on the seed and on grain_size when there are more members than grain_size (and not on whether the run is parallel).
#' @param algorithm (optional) For a recipe in the ilike language: the name of the algorithm section to run (needed when the recipe has several). The section may also hold lines and run-time settings of other algorithms, which this one passes over; a setting that no algorithm has (a misspelt name) stops with a message.
#' @param estimator (optional) The density of each observation given the past: "gaussian" (default; the Gaussian density with the ensemble's mean and covariance) or "unbiased_gaussian" (Ghurye and Olkin's unbiased estimate of that Gaussian density, from the predicted measurements with their noise; it needs more ensemble members than the measurement's size plus 3, and makes the estimate depend less on the number of members). Set in a section with estimator = unbiased_gaussian.
#' @param random_numbers (optional) Where the members' random numbers come from: "independent" (default) or "rqmc" (randomised quasi-Monte Carlo: at each step, the members' standard normals are the points of a scrambled Sobol' point set, one point per member, which usually makes the estimate less variable for the same number of members; best with a power of 2 members). Needs every random draw of the model to be a built-in Gaussian (a norm or mvnorm prior on the state, linear_gaussian or nonlinear_gaussian transitions, Gaussian measurements), and is not available with estimator = "unbiased_gaussian". Set in a section with random_numbers = rqmc.
#' @param scramble (optional) With random_numbers = "rqmc": "owen" (default; nested uniform scrambling) or "shift" (a random digital shift, cheaper but usually less accurate).
#' @param smoother (optional) TRUE: also the ensemble Kalman smoother (each member's states updated by every later observation, through the ensemble's cross-covariances), returned as the attribute smoothed: an array of member, time and state element. Approximate, as the filter is.
#' @param lag (optional) With smoother = TRUE: at each step only the states of the last lag times are updated (0, the default: all).
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param algorithm_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param fixed_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return Estimate of the marginal likelihood; with smoother = TRUE, its attribute smoothed holds the smoothed members.
#' @export
EnKF = function(recipe,
                                  results_name = "",
                                  results_path = getwd(),
                                  number_of_ensemble_members,
                                  parallel = FALSE,
                                  enkf_iterations_to_store = 2,
                                  write_to_file_at_each_iteration = TRUE,
                                  constants = list(),
                                  external_packages = c(),
                                  julia_bin_dir="",
                                  julia_required_libraries=c(),
                                  verify_cpp_function_types=FALSE,
                                  keep_temporary_recipe_code=FALSE,
                                  seed = NULL,
                                  grain_size = 64,
                                  algorithm = NULL,
                                  estimator = "gaussian",
                                  random_numbers = "independent",
                                  scramble = "owen",
                                  smoother = FALSE,
                                  lag = 0,
                                  model_parameter_list,
                                  algorithm_parameter_list,
                                  fixed_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  recipe = compiled_recipe(recipe, constants, external_packages = external_packages, julia_bin_dir = julia_bin_dir,
                           julia_required_libraries = julia_required_libraries, verify_cpp_function_types = verify_cpp_function_types,
                           keep_temporary_recipe_code = keep_temporary_recipe_code)
  run = prepare_run("EnKF", recipe, algorithm, options_given(match.call(), environment()))
  run_prepared(run$run)
}
