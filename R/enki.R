#' Iterative ensemble Kalman inversion
#'
#' @param recipe A pre-compiled ilike recipe, or an ilike file, or a vector of ilike files.
#' @param results_name (optional) The name of the directory to which results will be written (default is to not write output to file).
#' @param results_path (optional) The path in which the results folder will be created (current working directory is the default).
#' @param number_of_ensemble_members The number of ensemble members.
#' @param parallel (optional) Set to true to perform the importance sampling in parallel, false for serial.
#' @param enki_iterations_to_store (optional) The number of iterations of EnK output stored in memory as the algorithm is running (cannot be fewer than 2).
#' @param write_to_file_at_each_iteration (optional) Do we write the algorithm output to file at each EnK step (TRUE/FALSE)?
#' @param model_parameter_list (optional) A list containing parameters for the recipe.
#' @param algorithm_parameter_list (optional) A list containing named parameters for the algorithm.
#' @param external_packages (optional) A vector of names of other R packages the functions rely on.
#' @param julia_bin_dir (optional) The directory containing the Julia bin file - only needed if Julia functions are used.
#' @param julia_required_libraries (optional) Vector of strings, each of which is a Julia packge that will be installed and loaded.
#' @param verify_cpp_function_types (optional) If TRUE, check the types of the parameters of user-defined .cpp functions. If FALSE (default), types are not checked.
#' @param keep_temporary_recipe_code (optional) If FALSE (default), the .cpp file generated for compilation is deleted. If TRUE,
#' @param seed (optional) The seed for the random number generator.
#' @param grain_size (optional) Sets a minimum chunk size for parallelisation (see https://oneapi-src.github.io/oneTBB/main/tbb_userguide/Controlling_Chunking_os.html).
#' @param algorithm (optional) For a recipe in the ilike language: the name of the algorithm section to run (needed when the recipe has several).
#' @param estimator (optional) The estimator of the evidence: "product" (default; the Monte Carlo estimate of each step's ratio, as in SMC), "gaussian" (from the ensemble's Gaussian approximation), "unbiased_gaussian" (its unbiased version), "path" (path sampling by the trapezoidal rule over the schedule, Zhou, Johansen & Aston) or "corrected_path" (with its variance correction). The names are shared with \code{\link{SMC_with_MCMC}}. Set in a section with estimator = path.
#' @return Estimate of the marginal likelihood.
#' @export
IENKI = function(recipe,
                results_name = "",
                results_path = getwd(),
                number_of_ensemble_members,
                parallel = FALSE,
                enki_iterations_to_store = 2,
                write_to_file_at_each_iteration = TRUE,
                model_parameter_list = list(),
                algorithm_parameter_list = list(),
                external_packages = c(),
                julia_bin_dir="",
                julia_required_libraries=c(),
                verify_cpp_function_types=FALSE,
                keep_temporary_recipe_code=FALSE,
                seed = NULL,
                grain_size = 100000,
                algorithm = NULL,
                estimator = "product")
{
  # a new run: its start-of-run notes are printed once each (dev/plan.md 3.11)
  reset_informs()
  stop_if_parallel(parallel)

  if (is.character(recipe))
    recipe = compile(filenames = recipe,
                    model_parameter_list = model_parameter_list,
                    external_packages = external_packages,
                    julia_bin_dir = julia_bin_dir,
                    julia_required_libraries = julia_required_libraries,
                    verify_cpp_function_types = verify_cpp_function_types,
                    keep_temporary_recipe_code = keep_temporary_recipe_code)
  else if (!is.list(recipe))
    stop('"Receipe" argument must be either a compiled ilike recipe, the filename of an ilike file, or a vector of filenames of ilike files.')

  # a recipe in the ilike language: the algorithm to run, and the constants
  # with the file's defaults (dev/ilike-language.md)
  prepared = prepare_recipe(recipe, algorithm, model_parameter_list, transform_allowed = TRUE, enk_likelihood_allowed = TRUE)
  recipe = prepared$recipe
  model_parameter_list = prepared$model_parameter_list
  apply_algorithm_settings(prepared$settings, names(match.call())[-1], environment(), names(formals(sys.function())))

  if (!results_name == "")
    results_directory = make_results_directory(results_name,results_path)
  else
    results_directory = ""

  if (is.null(seed))
  {
    seed = ilike_rdtsc()
  }

  set.seed(r_seed(seed))

  # Sort MCMC termination method.
  mcmc_termination_method = get_method(recipe,"mcmc_termination")

  if (is.null(mcmc_termination_method))
  {
    message("No MCMC termination method provided: using default of 1 iteration.")
    mcmc_termination_method = list(method="iterations",values=list(as.character(1)))
  }

  # Adaptive target method.
  adaptive_target_method = get_method(recipe,"adaptive_target")

  if (is.null(adaptive_target_method))
  {
    message("No method set for adaptive sequence of target distributions in EnK: defaulting to moving directly from one distribution to another.")
    adaptive_target_method = list(method='positive')
  }

  # EnK sequencing.
  enk_sequencer_method = get_enk_sequences(recipe,model_parameter_list)

  if (is.null(enk_sequencer_method))
  {
    message("No EnK sequence set. Defaulting to moving directly from prior to posterior.")
    enk_sequencer_method = default_annealing_sequence()
  }

  # EnK termination method.
  enk_termination_method = get_method(recipe,"enk_termination")

  if (is.null(enk_termination_method))
  {
    enk_termination_method = list()
  }

  # The indices of the factors used as likelihoods in the EnK method.
  # enk_likelihood_index_method = get_method(recipe,"enk_likelihood_index")
  #
  # if (is.null(enk_likelihood_index_method))
  # {
  #   enk_likelihood_index_method = list()
  # }

  # MCMC weights method.
  mcmc_weights_method = get_method(recipe,"mcmc_weights")

  if (is.null(mcmc_weights_method))
  {
    mcmc_weights_method = list()
  }

  # EnK shifter method.
  # enk_shifter_method = get_method(recipe,"enki_shifter")
  #
  # # Method for shifting the ensemble.
  # if (is.null(enk_shifter_method))
  # {
  #   print("No method set for shifting ensemble in EnK: defaulting to stochastic approach.")
  #   enk_shifter_method = list(method='stochastic')
  # }

  # (NS-E) the estimator of the evidence (names shared with SMC_with_MCMC)
  recipe$enk_estimator = as.character(estimator)
  result = do_enki(recipe,
                 model_parameter_list,
                 algorithm_parameter_list,
                 number_of_ensemble_members,
                 mcmc_termination_method,
                 mcmc_weights_method,
                 enk_sequencer_method,
                 adaptive_target_method,
                 enk_termination_method,
                 enki_iterations_to_store,
                 write_to_file_at_each_iteration,
                 parallel,
                 grain_size,
                 results_directory,
                 seed)
  if (!identical(as.character(estimator), "product"))
    attr(result, "estimator") = as.character(estimator)
  return(result)
}
