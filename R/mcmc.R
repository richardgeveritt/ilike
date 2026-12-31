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
  recipe = prepared$recipe
  constants = prepared$constants
  # (unbiased MCMC) estimator = unbiased(…): pairs of coupled chains, run by unbiased_MCMC()
  if (is.list(prepared$settings$estimator) && identical(prepared$settings$estimator$type, "unbiased"))
    stop("MCMC: this algorithm has estimator = unbiased(...), for pairs of coupled chains: run it with unbiased_MCMC().", call. = FALSE)
  # (ML) saem(...) and pgd(...) update parameters from a population of chains: maximise() runs them
  for (kind in c("saem", "pgd"))
    if (!is.null(recipe[[kind]]))
      stop("MCMC: this algorithm has ", kind, "(...), which maximises over its variables using a population of particles: run it with maximise(..., initial_values = ...).", call. = FALSE)
  apply_algorithm_settings("MCMC", prepared$settings, names(match.call())[-1], environment())

  if (!isTRUE(check_chains) && !isFALSE(check_chains))
    stop("check_chains must be TRUE or FALSE.")
  if (check_chains && (results_name == ""))
    stop("MCMC: check_chains = TRUE reads the results back, so it needs a results_name.", call. = FALSE)

  recipe = ignore_smc_adapt(recipe, "MCMC")

  # parallel = TRUE: refuse models that call R; pass the number of threads
  recipe = prepare_parallel(recipe, parallel)
  # progress bar for this run, counting iterations (apply_output_options)
  recipe$show_progress = isTRUE(progress)
  recipe$progress_counts_iterations = TRUE

  # Read in C++ (apply_output_options).
  recipe$write_factor_output = write_factor_output
  # (IF4, C421) the variables written (all when NULL)
  recipe = set_stored_variables(recipe, store)

  if (!results_name == "")
    results_directory = make_results_directory(results_name,results_path)
  else
    results_directory = ""

  seed_given = !is.null(seed)
  seed = seed_run(recipe, seed)

  # Sort MCMC termination method.
  mcmc_termination_method = get_method(recipe,"mcmc_termination")

  if (is.null(mcmc_termination_method))
  {
    message("No MCMC termination method provided: using default of 10^5 iterations.")
    mcmc_termination_method = list(method="iterations",values=list(as.character(100000)))
  }

  if (!missing(initial_values))
    initial_values = evaluate_with_seed(recipe, seed, initial_values)
  if (length(initial_values)==0)
  {
    # the chains start at independent draws from the recipe's is_proposal,
    # or from the prior if it has none (dev/plan.md 3.3)
    if (number_of_chains < 1)
      stop("number_of_chains must be at least 1.")
  }
  else
  {
    if (length(initial_values)!=number_of_chains)
    {
      message("Initial values provided: number of chains determined by the number of initial values.")
      number_of_chains = length(initial_values)
    }
    check_initial_values(initial_values, recipe$declarations, constants)
  }

  # MCMC weights method.
  mcmc_weights_method = get_method(recipe,"mcmc_weights")

  if (is.null(mcmc_weights_method))
  {
    mcmc_weights_method = list()
  }

  # Read by make_mcmc in C++.
  recipe$check_factor_index = check_factor_index
  # (BA-2) bernoulli_factory factors (likelihoods known only as coin flips)
  # are used by MCMC's moves alone; other algorithms refuse them
  recipe$ilike_bernoulli_factory_allowed = TRUE
  # (DA1) surrogate factors (outside the target) are read only by the moves'
  # screens (delayed acceptance); other algorithms refuse them for now
  recipe$ilike_surrogates_allowed = TRUE
  # (DA5b) surrogates fitted(lik, variables) are refit along each chain (at
  # iterations 2^k; only during burn-in when there is one): not with parallel
  # chains, which would share one fit
  recipe$ilike_fit_along_chain = TRUE
  # (Q-DA6) a screened move refreshes its estimated surrogates unless
  # refresh = FALSE is given: an estimate that can be 0 otherwise makes the
  # chain target a reweighted posterior
  recipe$ilike_refresh_by_default = TRUE
  if (isTRUE(parallel) && any(vapply(recipe$factor, function(x) is.list(x) && !is.null(x$fitted_surrogate), logical(1))))
    stop("MCMC: a surrogate fitted along the chains (fitted(...)) is not available with parallel = TRUE.", call. = FALSE)
  if ((length(thin) != 1) || !is.numeric(thin) || (thin < 1) || (thin != round(thin)))
    stop("thin must be a positive whole number.")
  recipe$mcmc_thin = as.integer(thin)
  # (IF3, C420) iterations 1..burn_in are run but not stored
  if ((length(burn_in) != 1) || !is.numeric(burn_in) || (burn_in < 0) || (burn_in != round(burn_in)))
    stop("burn_in must be a whole number, 0 or more.")
  recipe$mcmc_burn_in = as.integer(burn_in)
  on.exit(write_mcmc_settings(results_directory, burn_in, thin), add = TRUE)

  # (dev/plan.md 3.22 U6, C314) the padded variables recorded in the results
  on.exit(write_padded_variables(recipe, results_directory), add = TRUE)
  on.exit(write_reparameterisation(recipe, results_directory), add = TRUE)

  # (write_algorithm() stops here, and describes the run from these)
  prepared_run("MCMC", algorithm = algorithm, settings = prepared$settings, recipe = recipe, constants = constants, algorithm_parameters = list(),
               fixed = list(), initial_values = initial_values, termination = mcmc_termination_method,
               weights = mcmc_weights_method, number_of_chains = number_of_chains, seed = if (seed_given) seed else NULL)

  do_mcmc(recipe,
          constants,
          proposal_constants(recipe, constants),
          initial_values,
          mcmc_termination_method,
          mcmc_weights_method,
          number_of_chains,
          parallel,
          grain_size,
          results_directory,
          seed)

  if (check_chains)
  {
    # (written on exit too: the loader reads them)
    write_mcmc_settings(results_directory, burn_in, thin)
    write_padded_variables(recipe, results_directory)
    write_reparameterisation(recipe, results_directory)
    return(invisible(check_mcmc_chains(file.path(results_path, results_name))))
  }
  invisible(NULL)
}
