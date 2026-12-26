#' Mean-field dynamical system ensemble Kalman inversion (MFDS)
#'
#' The derivative-free method of Huang, Huang, Reich and Stuart (2022,
#' "Efficient derivative-free Bayesian inference for large-scale inverse
#' problems"). The posterior is the fixed point of a filtering problem: at each
#' iteration the ensemble is inflated about its mean (the prediction) and then
#' updated by an ensemble Kalman step with the augmented observation (the data
#' and the prior mean, observed through the simulated data and the parameters),
#' with the noise of both scaled by 1/delta_t. For linear-Gaussian problems the
#' ensemble's mean and covariance converge to the posterior's.
#'
#' It is for a restricted range of models: when the data's mean is far from
#' linear in the parameters over the prior, the ensemble can settle far from
#' the posterior, usually too wide, with no sign of it. Use \code{correct = TRUE}
#' to check and correct it. (For hierarchical models MFDS only places points,
#' and the answer does not rest on its approximation.)
#'
#' The model needs a Gaussian prior on every parameter, given by built-in prior
#' blocks (prior,ilike::norm or prior,ilike::mvnorm), and the likelihood as a
#' simulator: a simulate_data_model block (which includes the observation
#' noise), a data_variable block and optionally a summary_statistics block. An
#' enk_shifter block chooses the update: ilike::stochastic (perturbed
#' observations) or ilike::adjustment (ensemble adjustment); see noise for the
#' default. There
#' is no estimate of the evidence; read the ensembles with load_enk_output (one
#' target per iteration).
#'
#' @param recipe A recipe from compile, or the file name(s) of an ilike file.
#' @param results_name The name of the folder for the results (in results_path).
#' @param results_path (optional) The folder in which results_name is made.
#' @param number_of_ensemble_members The number of ensemble members.
#' @param number_of_iterations (optional) The number of iterations. With \code{tolerance}, the most iterations (default 1000). With neither, MFDS stops as with \code{tolerance = 0.01}, where that is possible.
#' @param delta_t (optional) The step, between 0 and 1 (default 0.5, as in the paper).
#' @param noise (optional) Where the covariance of the data's noise comes from. "known": from the model, which needs every data distribution to be Gaussian (norm or mvnorm statements, linear_gaussian, nonlinear_gaussian) with a covariance that depends on no parameter; the ensemble is then moved through the data's mean, without simulated noise, and more members than parameters are enough. "estimated": from the ensemble, by a regression of the simulated data on the parameters, which works for any simulator but needs many more members than parameters and data values together (with too few the posterior is too narrow; a note says so). With an ABC likelihood whose kernel is Gaussian (\code{sbi(gaussian_abc(...), ...)}) the kernel's variance, from its tolerance and scale, is part of the noise: "auto" adds it to the simulator's noise, which is estimated; "known" takes it as all of the noise, for a simulator with no randomness; "estimated" ignores the kernel. The tolerance of the other ABC kernels is not used. "auto" (the default): known where the model allows it, estimated elsewhere. When the noise is known and no shifter is set, the adjustment update is used; when it is estimated, the stochastic one. (Before version 0.0.249.0 the noise was always estimated, and the stochastic update was always the default; before version 0.0.269.0 the kernel of gaussian_abc was ignored.)
#' @param iterations_to_store (optional) The number of iterations kept in memory while running (at least 2).
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param external_packages (optional) Packages used by R functions in the recipe.
#' @param julia_bin_dir (optional) The folder of the Julia executable.
#' @param julia_required_libraries (optional) Julia packages used by the recipe.
#' @param verify_cpp_function_types (optional) Check the types of C++ functions in the recipe.
#' @param keep_temporary_recipe_code (optional) Keep the generated C++ code.
#' @param seed (optional) The seed of the random number generator.
#' @param algorithm (optional) For a recipe in the ilike language: the name of the algorithm section to run (needed when the recipe has several). The section may also hold lines and run-time settings of other algorithms, which this one passes over; a setting that no algorithm has (a misspelt name) stops with a message.
#' @param parallel (optional) TRUE: the members' own work (simulating each member's data and its perturbation) runs in parallel threads, in chunks of grain_size members. The results are those of parallel = FALSE with the same seed and grain_size. Needs a model written in C++ (or with ilike:: built-in functions).
#' @param grain_size (optional) The number of members whose own work is done together, as one chunk (default 64; before version 0.0.237.1 it was 100000, so that all members were one chunk). Each chunk has its own random-number stream, determined by the seed and the chunk's position, so results depend on the seed and on grain_size when there are more members than grain_size (and not on whether the run is parallel).
#' @param correct (optional) TRUE: importance sampling from a proposal fitted to the final ensemble (\code{\link{fit_proposal}}), which removes MFDS's approximation: the points, weighted by the posterior over the proposal, are written to the folder "corrected" inside the results (load them with \code{load_smc_output}), and the log evidence is the attribute \code{importance_log_evidence} of the value returned, and the effective sample size of the draws the attribute \code{effective_draws}, with a warning when it is small. Default FALSE, as for \code{\link{Laplace}}. Needs a likelihood that can be evaluated or estimated (not a simulator alone).
#' @param draws (optional) With correct = TRUE, the number of importance points (default 10000).
#' @param df (optional) With correct = TRUE, the degrees of freedom of the proposal's t (default 5; Inf: a Gaussian).
#' @param prior_weight (optional) With correct = TRUE, the proportion of the prior in the proposal (default 0.1), which covers parts of the posterior that the ensemble missed.
#' @param tolerance (optional) Stop when the ensemble has settled: when its mean and covariance are within about this many posterior standard deviations of where they are going, judged from their change in one iteration divided by delta_t (which is about the fraction of the remaining distance that an iteration covers), twice in a row. Only for an ensemble that settles: known noise and the adjustment update. A settled ensemble is not necessarily right: MFDS can settle on one of two modes, or on a wide answer when delta_t is large (see correct).
#' @param working_prior (optional) For a hierarchical model: the wide prior each group's parameters have while the ensemble is fitted, as a named list of \code{c(mean, sd)}, e.g. \code{list(theta = c(0, 5))} (on the log scale for a positive parameter). It must cover the posterior, and is not part of the answer. Default: the mean and covariance of draws of the file's own prior.
#' @param number_of_chains (optional) For a hierarchical model: the number of MCMC chains for the hyperparameters (default 4).
#' @param initial_values (optional) For a hierarchical model: starting values of the hyperparameters, as for \code{\link{MCMC}}. Needed when their prior is improper, and then with a value of every parameter, the groups' too (which only give their sizes).
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return Invisibly, the folder holding the results; with correct = TRUE, with the attribute importance_log_evidence. For a hierarchical model, with the attributes effective_points (how many points represent each group), evaluations (of the data's mean) and rhat (whether the hyperparameters' chains agree: near 1 if so, from the second half of each chain; a warning is given above 1.05).
#' @export
MFDS = function(recipe,
                results_name,
                results_path = getwd(),
                number_of_ensemble_members,
                number_of_iterations = NULL,
                delta_t = 0.5,
                iterations_to_store = 2,
                constants = list(),
                external_packages = c(),
                julia_bin_dir = "",
                julia_required_libraries = c(),
                verify_cpp_function_types = FALSE,
                keep_temporary_recipe_code = FALSE,
                seed = NULL,
                algorithm = NULL,
                parallel = FALSE,
                grain_size = 64,
                noise = "auto",
                correct = FALSE,
                draws = 10000,
                df = 5,
                prior_weight = 0.1,
                tolerance = NULL,
                working_prior = list(),
                number_of_chains = 4,
                initial_values = NULL,
                model_parameter_list)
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
    stop('"recipe" must be a compiled ilike recipe, or the file name(s) of ilike files.')

  # a recipe in the ilike language: the algorithm to run, and the constants
  # with the file's defaults (dev/ilike-language.md)
  original = recipe
  prepared = prepare_recipe(recipe, algorithm, constants, transform_allowed = TRUE)
  recipe = prepared$recipe
  constants = prepared$constants
  apply_algorithm_settings(prepared$settings, names(match.call())[-1], environment(), names(formals(sys.function())))
  draws_given = !missing(draws) || !is.null(prepared$settings$draws)

  if (missing(results_name) || (results_name == ""))
    stop("MFDS: results_name is needed (the ensembles are the output).")
  if (!is.numeric(delta_t) || (length(delta_t) != 1) || (delta_t <= 0) || (delta_t >= 1))
    stop("MFDS: delta_t must be a number between 0 and 1.")
  if (!is.character(noise) || (length(noise) != 1) || !(noise %in% c("auto", "known", "estimated")))
    stop("MFDS: noise must be auto, known or estimated.")
  # (MS, dev/algorithms/kalman.md) the stopping rule: with a tolerance, or
  # when no number of iterations is given
  tolerance_given = !is.null(tolerance)
  if (tolerance_given && (!is.numeric(tolerance) || (length(tolerance) != 1) || !is.finite(tolerance) || (tolerance <= 0)))
    stop("MFDS: tolerance must be a positive number.")
  if (!tolerance_given)
    tolerance = if (is.null(number_of_iterations)) 0.01 else 0
  if (is.null(number_of_iterations))
    number_of_iterations = 1000
  if (!is.numeric(number_of_iterations) || (number_of_iterations < 1) ||
      (number_of_iterations != round(number_of_iterations)))
    stop("MFDS: number_of_iterations must be a positive whole number.")
  if (!is.numeric(number_of_ensemble_members) || (number_of_ensemble_members < 2) ||
      (number_of_ensemble_members != round(number_of_ensemble_members)))
    stop("MFDS: number_of_ensemble_members must be a whole number of at least 2.")
  if (!is.numeric(grain_size) || (length(grain_size) != 1) || (grain_size < 1) || (grain_size != round(grain_size)))
    stop("MFDS: grain_size must be a positive whole number.")
  # (MH, dev/algorithms/kalman.md) a hierarchical model: another method
  if (mfds_is_hierarchical(recipe))
  {
    if (!is.null(recipe$mfds_transform))
      stop("MFDS: transform = cpp::f is not available for a hierarchical model.")
    if (isTRUE(correct))
      stop("MFDS: correct = TRUE is not needed for a hierarchical model: its answer does not rest on MFDS's approximation, which only places the points.")
    if (!is.numeric(draws) || (length(draws) != 1) || (draws < 10) || (draws != round(draws)))
      stop("MFDS: draws must be a whole number of at least 10.")
    if (!is.numeric(df) || (length(df) != 1) || is.na(df) || (df <= 0) || !is.numeric(prior_weight) || (length(prior_weight) != 1) || is.na(prior_weight) ||
        (prior_weight < 0) || (prior_weight >= 1))
      stop("MFDS: df is a positive number, and prior_weight a proportion from 0 to less than 1.")
    # (write_algorithm() stops here: nothing may be run or written before this)
    prepared_run("MFDS", algorithm = algorithm, settings = prepared$settings, recipe = recipe, constants = constants, algorithm_parameters = list(),
                 number_of_particles = number_of_ensemble_members, hierarchical = TRUE, original = original, number_of_iterations = number_of_iterations,
                 delta_t = delta_t, tolerance = tolerance, tolerance_given = tolerance_given, noise = noise, draws = if (draws_given) draws else 1000,
                 draws_given = draws_given, df = df, prior_weight = prior_weight, working_prior = working_prior, number_of_chains = number_of_chains,
                 initial_values = initial_values, shifter = get_method(recipe, "enk_shifter"), seed = seed)
    if (is.null(seed))
      seed = ilike_rdtsc()
    set.seed(r_seed(seed))
    return(mfds_hierarchical(original, algorithm, recipe, constants, results_name, results_path, number_of_ensemble_members, number_of_iterations,
                             delta_t, tolerance, tolerance_given, noise, if (draws_given) draws else 1000, df, prior_weight, working_prior, number_of_chains,
                             initial_values, parallel, seed))
  }
  if (length(working_prior) > 0)
    stop("MFDS: working_prior is for hierarchical models, and this model's prior has fixed arguments.")
  # (MP, dev/algorithms/kalman.md) transform = cpp::f gives the file's prior
  # another meaning than elsewhere, so no other algorithm can correct the run
  own_transform = !is.null(recipe$mfds_transform)
  if (isTRUE(correct))
  {
    if (own_transform)
      stop("MFDS: correct = TRUE is not available with transform = cpp::f, with which the file's prior is that of the Gaussian before ",
           "the transformation: write the transformation as a deterministic node (u ~ norm(0, 1), theta <- exp(u)) instead.")
    if (!identical(recipe$language, "ilike"))
      stop("MFDS: correct = TRUE needs a recipe in the ilike language.")
    if (!is.numeric(draws) || (length(draws) != 1) || (draws < 1) || (draws != round(draws)))
      stop("MFDS: draws must be a positive whole number.")
  }
  # parallel = TRUE: refuse models that call R; pass the number of threads
  recipe = prepare_parallel(recipe, parallel)

  prepared_run("MFDS", algorithm = algorithm, settings = prepared$settings, recipe = recipe, constants = constants, algorithm_parameters = list(),
               fixed = list(), number_of_particles = number_of_ensemble_members, number_of_iterations = number_of_iterations,
               delta_t = delta_t, noise = noise, tolerance = tolerance, tolerance_given = tolerance_given, correct = isTRUE(correct), draws = draws, df = df,
               prior_weight = prior_weight,
               shifter = get_method(recipe, "enk_shifter"), seed = seed)

  results_directory = make_results_directory(results_name, results_path)

  if (is.null(seed))
    seed = ilike_rdtsc()
  set.seed(r_seed(seed))

  do_enkmfds(recipe,
             constants,
             number_of_ensemble_members,
             number_of_iterations,
             delta_t,
             max(2, iterations_to_store),
             results_directory,
             seed,
             isTRUE(parallel),
             grain_size,
             noise,
             tolerance,
             tolerance_given)

  folder = file.path(results_path, results_name)
  if (own_transform)
    file.create(file.path(folder, own_transform_file))
  if (!isTRUE(correct))
    return(invisible(folder))

  # the model alone, with the fitted proposal; its random numbers after MFDS's
  original$algorithms = list()
  evidence = tryCatch(IS(original, results_name = "corrected", results_path = folder, number_of_importance_points = draws,
                         proposal = fit_proposal(folder, df = df, prior_weight = prior_weight), constants = constants,
                         parallel = parallel, seed = seed + (number_of_iterations + 2)*(number_of_ensemble_members + 1), progress = FALSE),
                      error = function(e) stop("MFDS: the ensembles are in ", folder, ", but correct = TRUE failed: ", conditionMessage(e), call. = FALSE))
  # (MA) the correction is only as good as its weights
  points = load_smc_output(file.path(folder, "corrected"))
  rows = (points$ParameterName == points$ParameterName[1]) & (points$Dimension == points$Dimension[1])
  weight = exp(points$LogWeight[rows] - max(points$LogWeight[rows]))
  effective = sum(weight)^2/sum(weight^2)
  if (!is.finite(effective) || (effective < max(min(50, draws/2), 0.01*draws)))
    warning("MFDS: the correction rests on few of its ", draws, " draws (their effective sample size is ", signif(effective, 2), "), so it is not reliable: ",
            "MFDS's fit is far from the posterior. Repeating importance sampling, each time with a proposal fitted to the last run, often helps: ",
            "IS(..., proposal = fit_proposal(\"", file.path(folder, "corrected"), "\")), a few times.", call. = FALSE)
  invisible(structure(folder, importance_log_evidence = evidence, effective_draws = effective))
}
