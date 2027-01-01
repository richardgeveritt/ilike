#' Iterative ensemble Kalman inversion
#'
#' @param recipe A pre-compiled ilike recipe, or an ilike file, or a vector of ilike files.
#' @param results_name (optional) The name of the directory to which results will be written (default is to not write output to file).
#' @param results_path (optional) The path in which the results folder will be created (current working directory is the default).
#' @param number_of_ensemble_members The number of ensemble members.
#' @param parallel (optional) TRUE: the members' own work (drawing them, and simulating their predicted measurements) runs in parallel threads, in chunks of grain_size members. The results are those of parallel = FALSE with the same seed and grain_size. Needs a model written in C++ (or with ilike:: built-in functions). Used when every measurement is a Gaussian data model, there is no transform and the members hold only the parameters; otherwise the members are drawn one at a time, as with parallel = FALSE.
#' @param enki_iterations_to_store (optional) The number of iterations of EnK output stored in memory as the algorithm is running (cannot be fewer than 2).
#' @param write_to_file_at_each_iteration (optional) Do we write the algorithm output to file at each EnK step (TRUE/FALSE)?
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param external_packages (optional) A vector of names of other R packages the functions rely on.
#' @param julia_bin_dir (optional) The directory containing the Julia bin file - only needed if Julia functions are used.
#' @param julia_required_libraries (optional) Vector of strings, each of which is a Julia packge that will be installed and loaded.
#' @param verify_cpp_function_types (optional) If TRUE, check the types of the parameters of user-defined .cpp functions. If FALSE (default), types are not checked.
#' @param keep_temporary_recipe_code (optional) If FALSE (default), the .cpp file generated for compilation is deleted. If TRUE,
#' @param seed (optional) The seed for the random number generator.
#' @param grain_size (optional) The number of members whose own work is done together, as one chunk (default 64; before version 0.0.237.1 it was 100000, so that all members were one chunk). Each chunk has its own random-number stream, determined by the seed and the chunk's position, so results depend on the seed and on grain_size when there are more members than grain_size (and not on whether the run is parallel).
#' @param algorithm (optional) For a recipe in the ilike language: the name of the algorithm section to run (needed when the recipe has several). The section may also hold lines and run-time settings of other algorithms, which this one passes over; a setting that no algorithm has (a misspelt name) stops with a message.
#' @param estimator (optional) The estimator of the evidence: "product" (default; the Monte Carlo estimate of each step's ratio, as in SMC), "gaussian" (from the ensemble's Gaussian approximation), "unbiased_gaussian" (its unbiased version), "path" (path sampling by the trapezoidal rule over the schedule, Zhou, Johansen & Aston) or "corrected_path" (with its variance correction). The two path estimators need a schedule of many steps, and simulate each member twice per step. The names are shared with \code{\link{SMC_with_MCMC}}. Set in a section with estimator = path.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param algorithm_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return Estimate of the marginal likelihood.
#' @export
IENKI = function(recipe,
                results_name = "",
                results_path = getwd(),
                number_of_ensemble_members,
                parallel = FALSE,
                enki_iterations_to_store = 2,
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
                estimator = "product",
                model_parameter_list,
                algorithm_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))
  recipe = compiled_recipe(recipe, constants, external_packages = external_packages, julia_bin_dir = julia_bin_dir,
                           julia_required_libraries = julia_required_libraries, verify_cpp_function_types = verify_cpp_function_types,
                           keep_temporary_recipe_code = keep_temporary_recipe_code)
  run = prepare_run("IENKI", recipe, algorithm, options_given(match.call(), environment()))
  run_prepared(run$run)
}
