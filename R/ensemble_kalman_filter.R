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
  # a new run: its start-of-run notes are printed once each (dev/plan.md 3.11)
  reset_informs()

  if (is.character(recipe))
    recipe = compile(filenames = recipe,
                     constants = constants,
                     external_packages = external_packages,
                     julia_bin_dir = julia_bin_dir,
                     julia_required_libraries = julia_required_libraries,
                     verify_cpp_function_types = verify_cpp_function_types,
                     keep_temporary_recipe_code = keep_temporary_recipe_code)
  else if (!is.list(recipe))
    stop('"Receipe" argument must be either a compiled ilike recipe, the filename of an ilike file, or a vector of filenames of ilike files.')

  # a recipe in the ilike language: the algorithm to run, and the constants
  # with the file's defaults (dev/ilike-language.md)
  prepared = prepare_recipe(recipe, algorithm, constants, enk_likelihood_allowed = TRUE)
  recipe = prepared$recipe
  constants = prepared$constants
  apply_algorithm_settings(prepared$settings, names(match.call())[-1], environment(), names(formals(sys.function())))
  # bridges = B (steps of the state between observations) is the particle
  # filter's: the ensemble Kalman filter takes one step per observation interval and never read
  # it, so a section with it ran as if it were not there
  if (!is.null(recipe$bridges))
    stop("EnKF: bridges is a setting of the particle filter (PF) only; the ensemble Kalman filter takes one step of the transition per observation interval (ssm(..., predictions_per_update = ...) sets how many predictions it makes between updates).", call. = FALSE)
  # parallel = TRUE: refuse models that call R; pass the number of threads
  recipe = prepare_parallel(recipe, parallel)

  if (!results_name == "")
    results_directory = make_results_directory(results_name,results_path)
  else
    results_directory = ""

  seed_given = !is.null(seed)
  if (is.null(seed))
  {
    seed = ilike_rdtsc()
  }

  set.seed(r_seed(seed))

  # Sort filter method.
  # (dev/algorithms/kalman.md QM-5) each observation's density
  recipe$enk_estimator = as.character(estimator)
  # (dev/algorithms/kalman.md QM-4) the members' random numbers
  recipe$enk_random_numbers = as.character(random_numbers)
  recipe$enk_scramble = as.character(scramble)
  # (dev/algorithms/kalman.md QM-13) the ensemble Kalman smoother
  if (!is.logical(smoother) || (length(smoother) != 1) || is.na(smoother))
    stop("EnKF: smoother is TRUE or FALSE.", call. = FALSE)
  if (!is.numeric(lag) || (length(lag) != 1) || (lag < 0) || (lag != round(lag)))
    stop("EnKF: lag is a whole number, at least 0 (0: the smoother updates every earlier time).", call. = FALSE)
  recipe$enk_smoother = smoother
  recipe$enk_smoother_lag = lag

  filter_method = get_method(recipe,"ssm")

  if (is.null(filter_method))
  {
    stop("No ssm provided: ensemble Kalman filter failed.")
  }

  # # The indices of the factors used as likelihoods in the EnK method.
  # enk_likelihood_index_method = get_method(recipe,"enk_likelihood_index")
  #
  # if (is.null(enk_likelihood_index_method))
  # {
  #   enk_likelihood_index_method = list()
  # }
  #
  # # EnK shifter method.
  # enk_shifter_method = get_method(recipe,"enki_shifter")
  #
  # # Method for shifting the ensemble.
  # if (is.null(enk_shifter_method))
  # {
  #   print("No method set for shifting ensemble in EnK: defaulting to stochastic approach.")
  #   enk_shifter_method = list(method='stochastic')
  # }

  # (write_algorithm() stops here, and describes the run from these)
  prepared_run("EnKF", algorithm = algorithm, settings = prepared$settings, recipe = recipe, constants = constants,
               algorithm_parameters = list(), fixed = list(), number_of_particles = number_of_ensemble_members,
               estimator = estimator, random_numbers = random_numbers, smoother = smoother, lag = lag, seed = if (seed_given) seed else NULL)

  return(do_ensemble_kalman_filter(recipe,
                                   constants,
                                   proposal_constants(recipe, constants),
                                   number_of_ensemble_members,
                                   enkf_iterations_to_store,
                                   write_to_file_at_each_iteration,
                                   parallel,
                                   grain_size,
                                   results_directory,
                                   seed))
}
