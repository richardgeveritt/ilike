#' Marginal SMC
#'
#' Marginal SMC (population Monte Carlo along a sequence of targets): at each step every particle is drawn from a kernel K around a particle of the previous generation (chosen by resampling), and weighted by the target over the mixture of K around all of the previous generation's particles, each with its weight (an approximation to the weights with the optimal backward kernel). The kernel is given in the algorithm section by kernel = ..., e.g. kernel = mvnorm_rw(theta, smc_adapt = gaussian()), which tunes its covariance from the weighted particles; the first generation is drawn from the prior. Each step's estimate of the evidence is made afresh from its particles; the last one is returned.
#'
#' @param recipe A pre-compiled ilike recipe, or an ilike file, or a vector of ilike files.
#' @param results_name (optional) The name of the directory to which results will be written (default is to not write output to file).
#' @param results_path (optional) The path in which the results folder will be created (current working directory is the default).
#' @param write_factor_output (optional) If TRUE (default), write each point's factor outputs. FALSE writes only the points, weights and evidence.
#' @param store (optional) The names of the variables to write to the results, e.g. c("theta", "beta") (default NULL: every variable). Also settable in an algorithm section (`store = [theta, beta]`).
#' @param number_of_particles The number of particles.
#' @param parallel (optional) If TRUE, the work at each particle is shared between parallel threads, the number set by RcppParallel::setThreadOptions: the target and the kernel's gradients and densities, when every factor can be evaluated by several threads at once (exact and annealed factors, not likelihoods estimated by simulation or by an inner algorithm), and with weighting = "marginal" the mixture in each particle's weight (the kernel around every particle of the previous generation, the part whose cost grows with the square of the number of particles). The results are exactly those of the sequential run with the same seed and grain_size. Moves beside the kernel (rejuvenation, with weighting = "backward") run in parallel in chunks of grain_size particles. The kernel's draws, resampling and writing output stay sequential; a warning says when a part that could be long did. Needs a model written in C++ or with ilike:: built-in functions (not R, Python or Julia) (default FALSE).
#' @param smc_iterations_to_store (optional) The number of generations stored in memory as the algorithm is running (at least 2: the previous generation is read when the next is weighted).
#' @param write_to_file_at_each_iteration (optional) Do we write the algorithm output to file at each SMC step (TRUE/FALSE)?
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param external_packages (optional) A vector of names of other R packages the functions rely on.
#' @param julia_bin_dir (optional) The directory containing the Julia bin file - only needed if Julia functions are used.
#' @param julia_required_libraries (optional) Vector of strings, each of which is a Julia packge that will be installed and loaded.
#' @param verify_cpp_function_types (optional) If TRUE, check the types of the parameters of user-defined .cpp functions. If FALSE (default), types are not checked.
#' @param keep_temporary_recipe_code (optional) If FALSE (default), the .cpp file generated for compilation is deleted. If TRUE, it is kept.
#' @param seed (optional) The seed for the random number generator.
#' @param progress (optional) If TRUE, show a progress bar (cli) while the algorithm runs. Default getOption("ilike.progress", interactive()).
#' @param weighting (optional) "marginal" (the default: the mixture over the previous generation) or "backward" (the backward-kernel weight of Del Moral, Doucet and Jasra, with the kernel evaluated backwards as the backward kernel). \code{\link{SMC}} chooses between all the weightings. Set in a section with weighting = marginal or weighting = backward(reverse).
#' @param algorithm (optional) For a recipe in the ilike language: the name of the algorithm section to run (needed when the recipe has several). The section may also hold lines and run-time settings of other algorithms, which this one passes over; a setting that no algorithm has (a misspelt name) stops with a message.
#' @param proposal (optional) The importance proposal of the first generation, written as in an algorithm section, e.g. `"mixture([norm(theta, -4, 1), norm(theta, 4, 1)])"`. It replaces the section's proposal (with weighting = marginal). Needs the recipe given as its file(s), not compiled. Or the object of \code{\link{fit_proposal}}, a proposal fitted to another run (the recipe may then be compiled).
#' @param grain_size (optional) The number of particles whose rejuvenation moves (moves beside the kernel, with weighting = "backward") are run together (default 64). Each chunk of particles has its own random-number stream, determined by the seed and the chunk's position, so with such moves results depend on the seed and on grain_size when there are more particles than grain_size (and not on whether the run is parallel). Without them it changes nothing.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param algorithm_parameter_list Replaced by \code{constants}: a call with it stops with a message.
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
                        constants = list(),
                        external_packages = c(),
                        julia_bin_dir="",
                        julia_required_libraries=c(),
                        verify_cpp_function_types=FALSE,
                        keep_temporary_recipe_code=FALSE,
                        seed = NULL,
                        progress = getOption("ilike.progress", interactive()),
                        algorithm = NULL,
                        weighting = NULL,
                        proposal = NULL,
                        grain_size = 64,
                        model_parameter_list,
                        algorithm_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  # (dev/algorithms/smc.md MIS-5) a proposal given here replaces the section's
  if (!is.null(proposal))
    recipe = with_proposal_override(recipe, algorithm, proposal,
                                    function(files) compile(filenames = files,
                                                            constants = constants,
                                                            external_packages = external_packages,
                                                            julia_bin_dir = julia_bin_dir,
                                                            julia_required_libraries = julia_required_libraries,
                                                            verify_cpp_function_types = verify_cpp_function_types,
                                                            keep_temporary_recipe_code = keep_temporary_recipe_code))
  recipe = compiled_recipe(recipe, constants, external_packages = external_packages, julia_bin_dir = julia_bin_dir,
                           julia_required_libraries = julia_required_libraries, verify_cpp_function_types = verify_cpp_function_types,
                           keep_temporary_recipe_code = keep_temporary_recipe_code)
  run = prepare_run("SMC_marginal", recipe, algorithm, options_given(match.call(), environment(), but = "proposal"))
  run_prepared(run$run)
}
