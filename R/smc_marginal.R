#' Marginal SMC
#'
#' Marginal SMC (population Monte Carlo along a sequence of targets): at each step every particle is drawn from a kernel K around a particle of the previous generation (chosen by resampling), and weighted by the target over the mixture of K around all of the previous generation's particles, each with its weight (an approximation to the weights with the optimal backward kernel). The kernel is given in the algorithm section by kernel = ..., e.g. kernel = mvnorm_rw(theta, smc_adapt = gaussian()), which tunes its covariance from the weighted particles; the first generation is drawn from the prior. Each step's estimate of the evidence is made afresh from its particles; the last one is returned.
#'
#' @param recipe A pre-compiled ilike recipe, or an ilike file, or a vector of ilike files.
#' @param results_name (optional) The name of the directory to which results will be written (default is to not write output to file).
#' @param results_path (optional) The path in which the results folder will be created (current working directory is the default).
#' @param write_factor_output (optional) If TRUE (default), write each point's factor outputs. FALSE writes only the points, weights and evidence.
#' @param store (optional) The names of the variables to write to the results, e.g. c("theta", "beta") (default NULL: every variable). Also settable in an algorithm section (store = [theta, beta]).
#' @param number_of_particles The number of particles.
#' @param parallel (optional) If TRUE, the mixture in each particle's weight (the kernel around every particle of the previous generation, the part whose cost grows with the square of the number of particles) is computed in parallel threads, the number set by RcppParallel::setThreadOptions. The results are exactly those of the sequential run with the same seed. The moves, the target's evaluation, resampling and writing output stay sequential. Needs a model written in C++ or with ilike:: built-in functions (not R, Python or Julia), and weighting = "marginal" (default FALSE).
#' @param smc_iterations_to_store (optional) The number of generations stored in memory as the algorithm is running (at least 2: the previous generation is read when the next is weighted).
#' @param write_to_file_at_each_iteration (optional) Do we write the algorithm output to file at each SMC step (TRUE/FALSE)?
#' @param model_parameter_list (optional) A list containing parameters for the model.
#' @param algorithm_parameter_list (optional) A list containing named parameters for the algorithm.
#' @param external_packages (optional) A vector of names of other R packages the functions rely on.
#' @param julia_bin_dir (optional) The directory containing the Julia bin file - only needed if Julia functions are used.
#' @param julia_required_libraries (optional) Vector of strings, each of which is a Julia packge that will be installed and loaded.
#' @param verify_cpp_function_types (optional) If TRUE, check the types of the parameters of user-defined .cpp functions. If FALSE (default), types are not checked.
#' @param keep_temporary_recipe_code (optional) If FALSE (default), the .cpp file generated for compilation is deleted. If TRUE, it is kept.
#' @param seed (optional) The seed for the random number generator.
#' @param progress (optional) If TRUE, show a progress bar (cli) while the algorithm runs. Default getOption("ilike.progress", interactive()).
#' @param weighting (optional) "marginal" (the default: the mixture over the previous generation) or "backward" (the backward-kernel weight of Del Moral, Doucet and Jasra, with the kernel evaluated backwards as the backward kernel). \code{\link{SMC}} chooses between all the weightings. Set in a section with weighting = marginal or weighting = backward(reverse).
#' @param algorithm (optional) For a recipe in the ilike language: the name of the algorithm section to run (needed when the recipe has several).
#' @param proposal (optional) The importance proposal of the first generation, written as in an algorithm section, e.g. "mixture([norm(theta, -4, 1), norm(theta, 4, 1)])". It replaces the section's proposal (with weighting = marginal). Needs the recipe given as its file(s), not compiled.
#' @return Estimate of the log marginal likelihood. With a constant target (sequence = repeat(T): population Monte Carlo), the log of the average of the generations' estimates, each of which is unbiased, with an attribute "iterations" (each generation's log estimate). With proposal = mixture(…), an attribute "components" (as for \code{\link{SMC_with_MCMC}}).
#' @export
SMC_marginal = function(recipe,
                        results_name = "",
                        results_path = getwd(),
                        write_factor_output = TRUE,
                        store = NULL,
                        number_of_particles,
                        parallel = FALSE,
                        smc_iterations_to_store = 2,
                        write_to_file_at_each_iteration = TRUE,
                        model_parameter_list = list(),
                        algorithm_parameter_list = list(),
                        external_packages = c(),
                        julia_bin_dir="",
                        julia_required_libraries=c(),
                        verify_cpp_function_types=FALSE,
                        keep_temporary_recipe_code=FALSE,
                        seed = NULL,
                        progress = getOption("ilike.progress", interactive()),
                        algorithm = NULL,
                        weighting = NULL,
                        proposal = NULL)
{
  # (dev/algorithms/smc.md MIS-5) a proposal given here replaces the section's
  if (!is.null(proposal))
    recipe = with_proposal_override(recipe, algorithm, proposal,
                                    function(files) compile(filenames = files,
                                                            model_parameter_list = model_parameter_list,
                                                            external_packages = external_packages,
                                                            julia_bin_dir = julia_bin_dir,
                                                            julia_required_libraries = julia_required_libraries,
                                                            verify_cpp_function_types = verify_cpp_function_types,
                                                            keep_temporary_recipe_code = keep_temporary_recipe_code))
  if (is.character(recipe))
    recipe = compile(filenames = recipe,
                     model_parameter_list = model_parameter_list,
                     external_packages = external_packages,
                     julia_bin_dir = julia_bin_dir,
                     julia_required_libraries = julia_required_libraries,
                     verify_cpp_function_types = verify_cpp_function_types,
                     keep_temporary_recipe_code = keep_temporary_recipe_code)
  else if (!is.list(recipe))
    stop('"recipe" argument must be either a compiled ilike recipe, the filename of an ilike file, or a vector of filenames of ilike files.')

  prepared = prepare_recipe(recipe, algorithm, model_parameter_list)
  recipe = prepared$recipe
  model_parameter_list = prepared$model_parameter_list
  apply_algorithm_settings(prepared$settings, names(match.call())[-1], environment(), names(formals(sys.function())))

  # (TW-S1) the kernel sampler's two weightings
  if (is.null(weighting))
    weighting = "marginal"
  if (!(weighting %in% c("marginal", "backward")))
    stop(paste("SMC_marginal: weighting = ", weighting, " is not run by the kernel sampler (marginal or backward); run it with SMC().", sep = ""), call. = FALSE)
  # the O(P^2) mixture of marginal weighting in parallel threads; parallel =
  # TRUE refuses models that call R, and passes the number of threads
  if (isTRUE(parallel) && (weighting != "marginal"))
    stop("SMC_marginal: parallel = TRUE is available with weighting = marginal only.", call. = FALSE)
  recipe = prepare_parallel(recipe, parallel)
  recipe$marginal_parallel = isTRUE(parallel)
  recipe$show_progress = isTRUE(progress)
  recipe$write_factor_output = write_factor_output
  recipe = set_stored_variables(recipe, store)

  if (!results_name == "")
    results_directory = make_results_directory(results_name,results_path)
  else
    results_directory = ""

  if (is.null(seed))
    seed = ilike_rdtsc()
  set.seed(r_seed(seed))

  adaptive_target_method = get_method(recipe,"adaptive_target")
  if (is.null(adaptive_target_method))
  {
    message("No method set for adaptive sequence of target distributions in SMC: defaulting to moving directly from one distribution to another.")
    adaptive_target_method = list(method='positive')
  }

  smc_sequencer_method = get_smc_sequences(recipe,model_parameter_list)
  if (is.null(smc_sequencer_method))
  {
    message("No SMC sequence set. Defaulting to importance sampling with prior as proposal.")
    smc_sequencer_method = default_annealing_sequence()
  }

  smc_termination_method = get_method(recipe,"smc_termination")
  if (is.null(smc_termination_method))
    smc_termination_method = list()

  # (TW-S2) the rejuvenation moves beside the kernel (weighting = backward):
  # their termination (default one iteration) and weights
  mcmc_termination_method = get_method(recipe, "mcmc_termination")
  if (is.null(mcmc_termination_method))
    mcmc_termination_method = list(method = "iterations", values = list(as.character(1)))
  mcmc_weights_method = get_method(recipe, "mcmc_weights")
  if (is.null(mcmc_weights_method))
    mcmc_weights_method = list()

  return(do_smc_marginal(recipe,
                         model_parameter_list,
                         algorithm_parameter_list,
                         number_of_particles,
                         smc_sequencer_method,
                         adaptive_target_method,
                         smc_termination_method,
                         max(2, smc_iterations_to_store),
                         write_to_file_at_each_iteration,
                         results_directory,
                         seed,
                         weighting,
                         mcmc_termination_method,
                         mcmc_weights_method))
}
