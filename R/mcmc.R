#' MCMC
#'
#' @param recipe A pre-compiled ilike recipe, or an ilike file, or a vector of ilike files.
#' @param results_name (optional) The name of the directory to which results will be written (default is to not write output to file).
#' @param results_path (optional) The path in which the results folder will be created (current working directory is the default).
#' @param write_factor_output (optional) If TRUE (default), write each point's factor outputs (the iterationK/factorJ_* files used to load nested output, e.g. the states of a particle filter inside particle marginal MH). FALSE writes only the points, weights and evidence.
#' @param store (optional) The names of the variables to write to the results, e.g. c("theta", "beta") (default NULL: every variable). Weights and likelihoods are always written. Also settable in an algorithm section (`store = [theta, beta]`).
#' @param number_of_chains (optional) The number of chains.
#' @param initial_values (optional) A list of lists containing the initial values for the chains. If not given, each of the number_of_chains chains starts at an independent draw from the recipe's is_proposal, or from the prior if the recipe has no is_proposal. A value has to be strictly inside the parameter's limits (above 0 for a standard deviation) if all the moves that change it work on a transformed scale, as nuts does.
#' @param parallel (optional) If TRUE, chunks of grain_size chains run in parallel threads (the number set by RcppParallel::setThreadOptions); with the default grain_size of 1, each chain is a chunk, so several chains run in parallel. The results are exactly those of the sequential run with the same seed and grain_size. Needs a model written in C++ or with ilike:: built-in functions, exact factors or factors estimated by filters, an inner SMC sampler (integrate u with smc(...)) or simulation-based likelihoods (sbi), and a fixed number of iterations; otherwise the chains are run sequentially, with a warning.
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param external_packages (optional) A vector of names of other R packages the functions rely on.
#' @param julia_bin_dir (optional) The directory containing the Julia bin file - only needed if Julia functions are used.
#' @param julia_required_libraries (optional) Vector of strings, each of which is a Julia packge that will be installed and loaded.
#' @param verify_cpp_function_types (optional) If TRUE, check the types of the parameters of user-defined .cpp functions. If FALSE (default), types are not checked.
#' @param keep_temporary_recipe_code (optional) If FALSE (default), the .cpp file generated for compilation is deleted. If TRUE, this file is kept, in R's temporary folder (tempdir()), and a message gives its path.
#' @param check_factor_index (optional) If TRUE, after every accepted MCMC move that has a factor index, re-evaluate the exact factors that were left out of the move (neither in its factor index nor its cut factor index) and stop if any changed value, i.e. did not cancel in the acceptance ratio. Slower; for checking a model file. Default FALSE.
#' @param thin (optional) Store every thin-th iteration of each chain after the burn-in (default 1: every iteration). If burn_in + thin is more than the number of iterations the run makes, nothing is stored, so no output is written (with a warning).
#' @param burn_in (optional) The number of iterations at the start of each chain that are run but not stored (default 0). The iterations stored are burn_in + thin, burn_in + 2 thin, ...; load_mcmc_output numbers them 1, 2, ... and records burn_in and thin as attributes.
#' @param seed (optional) The seed for the random number generator.
#' @param progress (optional) If TRUE, show a progress bar (cli) while the algorithm runs. Default getOption("ilike.progress", interactive()): shown in interactive sessions only.
#' @param grain_size (optional) The number of chains run together (default 1: each chain its own chunk; before version 0.0.3.0 the default was 64, which ran up to 64 chains in one chunk and so on one thread). Each chunk of chains has its own random-number stream, determined by the seed and the chunk's position, so results depend on the seed and on grain_size when there is more than one chain (and will not depend on whether the run is parallel, or on the number of threads).
#' @param algorithm (optional) For a recipe in the ilike language: the name of the algorithm section to run (needed when the recipe has several). The section may also hold lines and run-time settings of other algorithms, which this one passes over; a setting that no algorithm has (a misspelt name) stops with a message.
#' @param check_chains (optional) If TRUE, compare the chains when the run ends, and warn if they disagree: the results are read back, and the R-hat of every parameter (rank-normalised and split, Vehtari et al. 2021) computed from the second half of each chain's stored iterations; it is near 1 when they agree, and the warning is given above 1.05. With one chain, its two parts are compared. Needs results_name. Default FALSE. Also settable in an algorithm section (check_chains = true).
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param algorithm_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @param fixed_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return Nothing: output can be found in the output_directory. With check_chains = TRUE, invisibly, the R-hat of every parameter (a named vector).
#' @export
MCMC = function(recipe,
                results_name = "",
                results_path = getwd(),
                write_factor_output = TRUE,
                store = NULL,
                number_of_chains=1,
                initial_values = list(),
                parallel = FALSE,
                constants = list(),
                external_packages = c(),
                julia_bin_dir="",
                julia_required_libraries=c(),
                verify_cpp_function_types=FALSE,
                keep_temporary_recipe_code=FALSE,
                seed = NULL,
                grain_size = 1,
                check_factor_index = FALSE,
                thin = 1,
                burn_in = 0,
                progress = getOption("ilike.progress", interactive()),
                algorithm = NULL,
                check_chains = FALSE,
                model_parameter_list,
                algorithm_parameter_list,
                fixed_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))

  recipe = compiled_recipe(recipe, constants, external_packages = external_packages, julia_bin_dir = julia_bin_dir,
                           julia_required_libraries = julia_required_libraries, verify_cpp_function_types = verify_cpp_function_types,
                           keep_temporary_recipe_code = keep_temporary_recipe_code)
  # (the starting values are asked for once the seed is settled: drawn in the call, they follow it)
  run = prepare_run("MCMC", recipe, algorithm, options_given(match.call(), environment(), but = "initial_values"),
                    starting_values = if (!missing(initial_values)) function(seed) evaluate_with_seed(recipe, seed, initial_values))
  if (run$results_directory != "")
    on.exit(write_chain_settings(run), add = TRUE)
  run_prepared(run$run)
  if (run$check_chains)
  {
    # (written on exit too: the loader reads them)
    write_chain_settings(run)
    return(invisible(check_mcmc_chains(dirname(run$results_directory))))
  }
  invisible(NULL)
}

# What the loaders of chains need to know, added to the results: the burn-in and thinning, the
# variables padded to a model indicator, and a reparameterised model's own variable
write_chain_settings = function(run)
{
  write_mcmc_settings(run$results_directory, run$burn_in, run$thin)
  write_padded_variables(run$recipe, run$results_directory)
  write_reparameterisation(run$recipe, run$results_directory)
}
