#' Importance sampler.
#'
#' @param recipe A pre-compiled ilike recipe, or an ilike file, or a vector of ilike files.
#' @param results_name (optional) The name of the directory to which results will be written (default is to not write output to file).
#' @param results_path (optional) The path in which the results folder will be created (current working directory is the default).
#' @param write_factor_output (optional) If TRUE (default), write each point's factor outputs (the iterationK/factorJ_* files used to load nested output, e.g. the states of a particle filter inside particle marginal MH). FALSE writes only the points, weights and evidence.
#' @param store (optional) The names of the variables to write to the results, e.g. c("theta", "beta") (default NULL: every variable). Weights and likelihoods are always written. Also settable in an algorithm section (`store = [theta, beta]`).
#' @param number_of_importance_points The number of importance points.
#' @param parallel (optional) If TRUE, the chunks of grain_size points are simulated and weighted in parallel threads (the number set by RcppParallel::setThreadOptions). The results are exactly those of the sequential run with the same seed and grain_size. Needs a model written in C++ or with ilike:: built-in functions (not R, Python or Julia), a fixed target, and factors that are exact or estimated by an algorithm that can be copied for each thread (filters, an inner SMC sampler, simulation-based likelihoods); otherwise the run is sequential, with a warning.
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param external_packages (optional) A vector of names of other R packages the functions rely on.
#' @param julia_bin_dir (optional) The directory containing the Julia bin file - only needed if Julia functions are used.
#' @param julia_required_libraries (optional) Vector of strings, each of which is a Julia packge that will be installed and loaded.
#' @param verify_cpp_function_types (optional) If TRUE, check the types of the parameters of user-defined .cpp functions. If FALSE (default), types are not checked.
#' @param keep_temporary_recipe_code (optional) If FALSE (default), the .cpp file generated for compilation is deleted. If TRUE,
#' @param seed (optional) The seed for the random number generator.
#' @param progress (optional) If TRUE, show a progress bar (cli) while the algorithm runs. Default getOption("ilike.progress", interactive()): shown in interactive sessions only.
#' @param grain_size (optional) The number of points simulated and weighted together (default 256). Each chunk of points has its own random-number stream, determined by the seed and the chunk's position, so results depend on the seed and on grain_size (and will not depend on whether the run is parallel). Larger chunks use more memory when the likelihood is estimated by an inner algorithm (each point of a chunk keeps its inner particles until the chunk is weighted); a chunk larger than the number of points gives the results of a single generation.
#' @param algorithm (optional) For a recipe in the ilike language: the name of the algorithm section to run (needed when the recipe has several). The section may also hold lines and run-time settings of other algorithms, which this one passes over; a setting that no algorithm has (a misspelt name) stops with a message.
#' @param iterations (optional) The number of runs of adaptive importance sampling (default 1: ordinary importance sampling), with adapt. Also settable in an algorithm section (iterations = 5).
#' @param adapt (optional) With iterations > 1, how the proposal adapts between runs: "means" (adaptive population importance sampling: the proposal is a mixture of Gaussians, each of whose means moves to the weighted mean of the points it drew; the estimate is the average of the runs' estimates, each unbiased) or "amis" (adaptive multiple importance sampling: after each run a Gaussian fitted to all the weighted points so far is the next proposal, and every point is reweighted by the mixture of all the proposals used; consistent, not unbiased). Also settable in an algorithm section (adapt = means).
#' @param proposal (optional) The importance proposal, written as in an algorithm section, e.g. `"mixture([norm(theta, -4, 1), norm(theta, 4, 1)])"` or "norm(theta, 0, 5)". It replaces the section's proposal. Needs the recipe given as its file(s), not compiled. Or the object of \code{\link{fit_proposal}}, a proposal fitted to another run (the recipe may then be compiled).
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param algorithm_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param fixed_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return Estimate of the marginal likelihood. With iterations > 1, the attribute "iterations" (each run's own log estimate), and "component_means" (adapt = "means": the components' means after the last adaptation) or "weighted_sample" (adapt = "amis": a list of every run's points, one row each, and their normalised log weights); the results written are those of the last run. With proposal = mixture(…), two attributes: "components", a data frame with each component's count of points, its share of the normalised weight and its contribution to the log evidence; and "relative_variance", an estimate from the run of the variance of the evidence estimate divided by the evidence squared (with stratified allocation, from the variances within the components). Every run also has the attributes "relative_variance", an estimate from the run of the variance of the evidence estimate divided by the evidence squared (the sample variance of the weights over N times their mean squared), and "distinct_ancestors", the number of points.
#' @export
IS = function(recipe,
                             results_name = "",
                             results_path = getwd(),
                             write_factor_output = TRUE,
                             store = NULL,
                             number_of_importance_points,
                             parallel = FALSE,
                             constants = list(),
                             external_packages = c(),
                             julia_bin_dir="",
                             julia_required_libraries=c(),
                             verify_cpp_function_types=FALSE,
                             keep_temporary_recipe_code=FALSE,
                             seed = NULL,
                             grain_size = 256,
                             progress = getOption("ilike.progress", interactive()),
                             algorithm = NULL,
                             proposal = NULL,
                             iterations = 1,
                             adapt = "none",
                             model_parameter_list,
                             algorithm_parameter_list,
                             fixed_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  # (dev/algorithms/smc.md MIS-1) a proposal given here replaces the section's
  if (!is.null(proposal))
    recipe = with_proposal_override(recipe, algorithm, proposal,
                                    function(files) compile(filenames = files,
                                                            constants = constants,
                                                            external_packages = external_packages,
                                                            julia_bin_dir = julia_bin_dir,
                                                            julia_required_libraries = julia_required_libraries,
                                                            verify_cpp_function_types = verify_cpp_function_types,
                                                            keep_temporary_recipe_code = keep_temporary_recipe_code))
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
  prepared = prepare_recipe(recipe, algorithm, constants)
  warn_flat_evidence(prepared$recipe, "IS")
  recipe = prepared$recipe
  constants = prepared$constants
  apply_algorithm_settings(prepared$settings, names(match.call())[-1], environment(), names(formals(sys.function())))

  # (dev/algorithms/smc.md MIS-5) adaptive importance sampling: read in C++
  if (!is.numeric(iterations) || length(iterations) != 1 || iterations < 1 || iterations != round(iterations))
    stop("iterations is a whole number of at least 1.", call. = FALSE)
  if (iterations > 1)
  {
    if (!(adapt %in% c("means", "amis")))
      stop("iterations > 1 needs adapt = \"means\" (the components' means move) or \"amis\" (adaptive multiple importance sampling).", call. = FALSE)
    if (length(recipe$held_values) > 0)
      stop("iterations > 1 is not written yet with held values.", call. = FALSE)
    recipe$is_iterations = iterations
    recipe$is_adapt = adapt
  }
  else if (!identical(adapt, "none"))
    stop("adapt needs iterations > 1 (the number of runs).", call. = FALSE)

  # parallel = TRUE: refuse models that call R; pass the number of threads
  recipe = prepare_parallel(recipe, parallel)
  # progress bar for this run (read in C++, apply_output_options)
  recipe$show_progress = isTRUE(progress)

  # Read in C++ (apply_output_options).
  recipe$write_factor_output = write_factor_output
  # (IF4, C421) the variables written (all when NULL)
  recipe = set_stored_variables(recipe, store)

  if (!results_name == "")
  {
    results_directory = make_results_directory(results_name,results_path)
    # (AS2a) a reparameterised model's theta, added when loading
    on.exit(write_reparameterisation(recipe, results_directory), add = TRUE)
  }
  else
    results_directory = ""

  seed_given = !is.null(seed)
  if (is.null(seed))
  {
    seed = ilike_rdtsc()
  }

  set.seed(r_seed(seed))

  # (write_algorithm() stops here, and describes the run from these)
  prepared_run("IS", algorithm = algorithm, settings = prepared$settings, recipe = recipe, constants = constants,
               algorithm_parameters = list(), fixed = recipe$held_values, number_of_particles = number_of_importance_points,
               iterations = iterations, adapt = adapt, seed = if (seed_given) seed else NULL)

  if (length(recipe$held_values)==0)
  {
    return(do_importance_sampler(recipe,
                                 constants,
                                 proposal_constants(recipe, constants),
                                 number_of_importance_points,
                                 parallel,
                                 grain_size,
                                 results_directory,
                                 seed))
  }
  else
  {
    return(do_importance_sampler_with_fixed_params(recipe,
                                 constants,
                                 proposal_constants(recipe, constants),
                                 recipe$held_values,
                                 number_of_importance_points,
                                 parallel,
                                 grain_size,
                                 results_directory,
                                 seed))
  }

}

# (dev/algorithms/smc.md MIS-1) IS(…, proposal = "…"): the recipe's files
# compiled with one more section holding the given proposal, whose entry then
# replaces the chosen section's proposal (the section is removed again).
with_proposal_override = function(recipe, algorithm, proposal, compile_files)
{
  # (MP, dev/algorithms/kalman.md) the object of fit_proposal(): numbers, so
  # nothing is compiled for it, and the recipe may be compiled already
  fitted = inherits(proposal, "ilike_fitted_proposal")
  if (fitted)
  {
    compiled = if (is.character(recipe)) compile_files(recipe) else recipe
    if (!identical(compiled$language, "ilike"))
      stop("proposal = fit_proposal(...) is for recipes in the ilike language.", call. = FALSE)
    return(with_proposal_entry(compiled, algorithm, fitted_proposal_entry(proposal, compiled)))
  }
  if (!is.character(recipe))
    stop("proposal = \"...\" replaces the proposal of an algorithm section, so give the recipe as its file(s), not compiled.", call. = FALSE)
  if (!is.character(proposal) || length(proposal) != 1)
    stop("proposal is one string, written as in an algorithm section, e.g. \"mixture([norm(theta, -4, 1), norm(theta, 4, 1)])\".", call. = FALSE)
  extra = tempfile(fileext = ".ilike")
  on.exit(unlink(extra), add = TRUE)
  writeLines(c("algorithm ilike_given_proposal {", paste("  proposal =", proposal), "}"), extra)
  compiled = compile_files(c(recipe, extra))
  if (!identical(compiled$language, "ilike"))
    stop("proposal = \"...\" is for recipes in the ilike language.", call. = FALSE)
  given = compiled$algorithms[["ilike_given_proposal"]]
  compiled$algorithms[["ilike_given_proposal"]] = NULL
  with_proposal_entry(compiled, algorithm, given$is_proposal)
}

# the compiled recipe with the chosen section's proposal replaced
with_proposal_entry = function(compiled, algorithm, entry)
{
  available = names(compiled$algorithms)
  if (is.null(algorithm))
  {
    if (length(available) > 1)
      stop(paste("The recipe has several algorithms (", paste(available, collapse = ", "),
                 "): choose one with algorithm = \"...\".", sep = ""), call. = FALSE)
    if (length(available) == 0)
    {
      compiled$algorithms[["main"]] = list(is_proposal = entry)
      return(compiled)
    }
    algorithm = available
  }
  else if (!(algorithm %in% available))
    stop(paste("The recipe has no algorithm called ", algorithm, ".", sep = ""), call. = FALSE)
  compiled$algorithms[[algorithm]]$is_proposal = entry
  compiled
}
